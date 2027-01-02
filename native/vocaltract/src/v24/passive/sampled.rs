/*
    VocalWind's network stepped a sample at a time (research/VOCALWIND_REDUCTION_PLAN.md, designs 1, 2, 3, 5 and 6): the
    reduction's step. It is taken on what the reference's own laying lays (src/v24/passive.rs: `lay_tract`,
    `lay_joins`, `lay_glottis`), by the reference's own laws of its jets, its strikes, its walls and its folds, so that
    the two differ in how they step and in nothing else.
      With its coefficients held over a step h the network is linear, E dx/dt = A x + g, and the two-stage Gauss
    method, whose stability function is the (2,2) Pade approximant of the exponential, steps it by one solve at one
    complex frequency:
        w  = (s E - A)^-1 (E x + g / s),   s = (3 + i sqrt 3) / h
        x+ = x - (2/h) Re[(6 - 6 sqrt 3 i) w],   the stages' mean  -(2/h) Re[(-2 sqrt 3 i) w]     (`Reading`)
    It is of order four and stable whatever the step: no shortest element limits it. It conserves every quadratic
    invariant, so what the network stores changes by what its sources give at the stages' mean and what its
    resistances take at its stages, to rounding (the account).
      With the glottis's edge out the network is two trees, rooted at the glottis's two nodes: the trachea's, and the
    pharynx's with the mouth, the nose, its sinuses and the fossa. An element's own middle node is condensed into an
    answer between its end nodes, and each farther node into the nearer, from the leaves to the roots (tree.rs,
    `Tree::gather`). A root is then left with one admittance and one flow (`Nodes`), which the glottis's edge meets as
    one more flow of the network (`Nodes::meet`): its inertance at the pole, what the folds displace and what its
    passage loses held through the step. That is all the folds' exchange asks of the air (Masses::step_exchange). The
    flow it finds and the air the folds displace are then put into the roots and every answer completed from the roots
    to the leaves (`Tree::complete`).
      A jet's loss is a resistance, the flow its element has as the step begins times its coefficient, never negative,
    so passive; a strike's push is the reference's at the step's start (`Strike::terms`), and what it takes of the
    turbulence is what the element's stages took. */
use super::frequency::{pole, Complex, Network, Response, Stepping};
use super::*;
pub(crate) use arithmetic::{fused, viscous_side_by_side};
use led::Led;
use tree::Tree;
use musebots_registry::arithmetic::{FOUR, PAIR, TRIPLE, TWO};

mod arithmetic;
mod led;
mod tree;
mod contact;

const SQRT_3: f64 = 1.732_050_807_568_877_2;
/// The approximant's pole, and its size squared: 1 + z/2 + z^2/12 over 1 - z/2 + z^2/12.
const POLE: Complex = Complex::new(3.0, SQRT_3);
const POLE_SQUARED: f64 = 12.0;

/*
    An element's flows are taken as their mean m and half their difference d, which its two flow nodes hold apart:
    m is driven by its ends' pressures' difference, and d by its middle node's against its ends' (`D`). What d's drive
    has of the middle node's pressure, squared, over its two flows (MIDDLE); half of it, which its middle node has of
    each end's (ACROSS); and a quarter, which each end has of itself (SHUNT). */
const MIDDLE: f64 = D[0][1] * D[0][1] + D[1][1] * D[1][1];
const ACROSS: f64 = MIDDLE / 2.0;
const SHUNT: f64 = MIDDLE / 4.0;

/**
    How a step is read from an answer at the pole: what a value gains over the step (`gained`), its mean over the
    step's two stages (`mean`), and its mean square over them (`square`), half their difference being what it gains
    over the root of the pole's size squared. */
#[derive(Clone, Copy, Debug)]
pub(super) struct Reading {
    gains: [f64; PAIR],
    mean: f64,
}

impl Reading {
    fn of(h: f64) -> Reading {
        Reading { gains: [-POLE_SQUARED / h, -POLE_SQUARED * SQRT_3 / h], mean: -POLE_SQUARED / (SQRT_3 * h) }
    }

    #[inline(always)]
    fn gained(self, w: Complex) -> f64 {
        self.gains[0] * w.re + self.gains[1] * w.im
    }

    #[inline(always)]
    pub(super) fn mean(self, w: Complex) -> f64 {
        self.mean * w.im
    }

    /// Mean pressure work per second over both stages.
    pub(super) fn power(self, p: Complex, flow: Complex) -> f64 {
        self.mean(p) * self.mean(flow) + self.gained(p) * self.gained(flow) / POLE_SQUARED
    }

    /// One over the step.
    fn over_step(self) -> f64 {
        -self.gains[0] / POLE_SQUARED
    }

    /// Its square about its mean, in the mean over the step's stages.
    #[inline(always)]
    fn apart(self, w: Complex) -> f64 {
        let gained = self.gained(w);
        gained * gained / POLE_SQUARED
    }

    #[inline(always)]
    pub(super) fn square(self, w: Complex) -> f64 {
        let mean = self.mean(w);
        mean * mean + self.apart(w)
    }
}

/**
    The glottis's two nodes, below it and above, as the network leaves them without its edge: the pole (`s`) and one
    over it, how a step is read; each node's answer to a flow (`z`) and its pressure's with none (`free`). */
#[derive(Clone, Copy, Debug)]
pub struct Nodes {
    s: Complex,
    over: Complex,
    read: Reading,
    z: [Complex; PAIR],
    free: [Complex; PAIR],
}

/**
    The glottis's edge met by the network, by its mean flow y over the step: its passage's drop is `drive` less `inertia`
    times y, the pressures about it `under` and `by` times y (dPa). Its flow's answer with no drop (`freely`), what a
    drop takes of it (`slowed`) and the drop that stops it (`stopped`, its mean's). */
#[derive(Clone, Copy, Debug)]
pub struct Meeting {
    pub inertia: f64,
    pub drive: f64,
    under: [f64; PAIR],
    by: [f64; PAIR],
    freely: Complex,
    slowed: Complex,
    read: Reading,
}

impl Nodes {
    /**
        The edge met: 1 over its inertance (`light`), what of its passage resists its flow at every instant and not by
        its mean (`resists`, dPa s/cm^3), its momentum as the step begins, the air the folds' move takes from each node (`sunk`, cm^3: half of it over this step, half over the next), and what more of it goes from the
        node below to the one above with their pressures, where the folds yield to them (`passed`: what of it is
        known, then by each pressure). */
    /*
        w (s / light + resists + z0 + z1) = momentum + p0 - p1 - (z0 sunk0 - z1 sunk1) / 2 h s - drop / s, and what follows for
        the two pressures' means; the drop then put in terms of the mean flow, and last what is passed. */
    pub fn meet(&self, light: f64, resists: f64, momentum: f64, sunk: [f64; PAIR], passed: [f64; TRIPLE]) -> Meeting {
        let ([z0, z1], [p0, p1], read) = (self.z, self.free, self.read);
        let answers = (self.s * (1.0 / light) + Complex::new(resists, 0.0) + z0 + z1).recip();
        let slowed = answers * self.over;
        let per = HALF * read.over_step();
        let drawn = sunk.map(|sunk| per * sunk);
        let by_drawn = [slowed * z0, slowed * z1];
        let freely = answers * (p0 - p1 + Complex::new(momentum, 0.0)) - by_drawn[0] * drawn[0] + by_drawn[1] * drawn[1];
        let own = [self.over * z0, self.over * z1];
        let at = [read.mean(p0 - z0 * freely - own[0] * drawn[0]), read.mean(p1 + z1 * freely - own[1] * drawn[1])];
        let inertia = 1.0 / read.mean(slowed);
        let share = by_drawn.map(|by| read.mean(by) * inertia);
        let stops = read.mean(freely);
        let (under, by) = ([at[0] + share[0] * stops, at[1] - share[1] * stops], [-share[0], share[1]]);
        if passed == [0.0; TRIPLE] {
            return Meeting { inertia, drive: inertia * stops, under, by, freely, slowed, read };
        }
        let mutual = read.mean(by_drawn[0] * z1);
        let moves = by_drawn[0] + by_drawn[1];
        let speeds = read.mean(moves);
        let gives = [read.mean(own[0] - by_drawn[0] * z0) - mutual + share[0] * speeds, mutual - read.mean(own[1] - by_drawn[1] * z1) - share[1] * speeds].map(|x| per * x);
        let kept = 1.0 / (1.0 - passed[1] * gives[0] - passed[2] * gives[1]);
        let goes = [kept * (passed[0] + passed[1] * under[0] + passed[2] * under[1]), kept * (passed[1] * by[0] + passed[2] * by[1])];
        let quickened = per * speeds * inertia;
        Meeting {
            inertia: inertia - quickened * goes[1],
            drive: inertia * stops + quickened * goes[0],
            under: std::array::from_fn(|i| under[i] + gives[i] * goes[0]),
            by: std::array::from_fn(|i| by[i] + gives[i] * goes[1]),
            freely,
            slowed,
            read,
        }
    }
}

impl Meeting {
    /// The two nodes' mean pressures over the step with the edge's mean flow `y`.
    pub fn pressures(&self, y: f64) -> [f64; PAIR] {
        std::array::from_fn(|i| self.under[i] + self.by[i] * y)
    }

    /// The edge's flow's answer, its mean `y` (nothing passed).
    fn flow(&self, y: f64) -> Complex {
        self.freely - self.slowed * (self.drive - self.inertia * y)
    }

    /// What the edge's flow gains over the step, its mean `y` (nothing passed).
    pub fn gained(&self, y: f64) -> f64 {
        self.read.gained(self.flow(y))
    }
}

/**
    What a step a sample long keeps beside the model's own arrays.

    `h`, `over`, `read`: The step, one over the pole's frequency, and how a step is read.

    `tree`: The network without the glottis's edge, and what its flows hold. `nodes`: the glottis's two nodes as the
    step's edge meets them.

    `led`: What the tract's last laying did, led over the steps it stands for; `moved`, the air each node's walls
    displace over the step (cm^3), and `taken` those whose walls give way as it begins, whose motion the step is without
    (`yield_walls`); and `sunk` what the folds' last move displaced from
    the glottis's two nodes: half of it over the step it was made in and half over the next, as its pressures push
    the folds (Masses::step_exchange).

    `before`, `decayed`: What the model stored before the step was laid, and what of its jets' turbulence decayed as it
    began (the account's). */
#[derive(Clone, Debug)]
pub(super) struct Sampling {
    h: f64,
    over: Complex,
    read: Reading,
    tree: Tree,
    nodes: Option<Nodes>,
    led: Led,
    moved: Vec<f64>,
    taken: Vec<(usize, f64)>,
    sunk: [f64; PAIR],
    before: f64,
    decayed: f64,
}

impl Sampling {
    /** The two airway roots with the ordinary history. A constraint
    retry changes the contact pressure alone. No reservoir, noise,
    muscle or wall state advances here. */
    fn air_nodes(&mut self, model: &PassiveModel, pressure: &[f64]) -> Nodes {
        let (below, above) = (model.trachea_top, model.pharynx_bottom);
        let child = Bracket::begin();
        self.tree.hold(model, &self.moved);
        if !pressure.is_empty() { self.tree.contact_pressure(pressure); }
        child.end(Piece::History, 0);
        self.tree.of[above] += self.over * model.injected;
        let child = Bracket::begin();
        self.tree.gather(model, model.lungs);
        child.end(Piece::Gather, 0);
        for (node, sunk) in [below, above].into_iter().zip(self.sunk) {
            self.tree.of[node] -= self.over * (HALF * sunk / self.h);
        }
        let [[z0, free0], [z1, free1]] = [below, above].map(|node| self.tree.root(node));
        Nodes { s: POLE * (1.0 / self.h), over: self.over, read: self.read, z: [z0, z1], free: [free0, free1] }
    }

    fn at_root(&self, nodes: Nodes, side: usize, drawn: Complex, sunk: f64) -> Complex {
        nodes.free[side] - nodes.z[side] * (drawn + self.over * (HALF * sunk / self.h))
    }

    /// The network of `model`, to be stepped by its own step.
    fn of(model: &PassiveModel) -> Sampling {
        let (h, read) = (model.time_step, Reading::of(model.time_step));
        let whole = 0..model.elements.len();
        Sampling { h, over: POLE.recip() * h, read, tree: Tree::of(model, h, POLE * (1.0 / h), read, &[whole], &[model.trachea_top, model.pharynx_bottom]), nodes: None, led: Led::of(model), moved: vec![0.0; model.walls.acoustic], taken: Vec::with_capacity(model.pressed.len()), sunk: [0.0; PAIR], before: 0.0, decayed: 0.0 }
    }

    /// Its motion at rest.
    pub(super) fn rest(&mut self, model: &PassiveModel) {
        self.tree.rest();
        (self.led, self.nodes, self.sunk) = (Led::of(model), None, [0.0; PAIR]);
        self.moved.fill(0.0);
        self.taken.clear();
    }
}

impl Network {
    /**
        Its response at `s` as stepped `h` seconds at a time by this module's step, exactly, for a flow held through
        each step and the answers as each step leaves them. The step's z-transform is h C (z D(hJ) - N(hJ))^-1 B, N
        over D the approximant and z = e^(s h); and z D(x) - N(x) = (z - 1)/12 (x^2 - 6 sigma x + 12) with sigma =
        (z + 1)/(z - 1), so with that quadratic's roots x_a and x_b it is the continuous response H at two
        frequencies:
            12 (H(x_b / h) - H(x_a / h)) / ((z - 1) (x_a - x_b)).
        Its poles are the continuous response's, each lambda at z = R(h lambda). The roots' product is 12, the
        approximant's poles' own: the nearer root, which is s h where the step is short, is taken from the farther,
        never as a difference of large numbers. */
    pub fn response_sampled(&self, s: Complex, h: f64) -> Response {
        let z = (s * h).exp();
        let sigma = (z + Complex::ONE) / (z - Complex::ONE) * POLE.re;
        let last = POLE.re * POLE.re + POLE.im * POLE.im;
        let root = (sigma * sigma - Complex::new(last, 0.0)).sqrt();
        let far = if (sigma + root).abs() >= (sigma - root).abs() { sigma + root } else { sigma - root };
        let near = far.recip() * last;
        let [a, b] = [far, near].map(|x| self.response(x * (1.0 / h), Stepping::Continuous));
        let weight = ((z - Complex::ONE) * (far - near)).recip() * last;
        Response { mouth: (b.mouth - a.mouth) * weight, nostrils: (b.nostrils - a.nostrils) * weight, inlet: (b.inlet - a.inlet) * weight }
    }

    /// A resonance of the lips' transfer as stepped `h` seconds at a time, near `guess` (`resonance`'s, of `response_sampled`).
    pub fn resonance_sampled(&self, guess: Complex, h: f64) -> Option<Complex> {
        pole(|s| self.response_sampled(s, h).mouth.recip(), guess)
    }
}

impl PassiveModel {
    /// Stepped a sample at a time from here on (this module's step), or by its leapfrog; its motion at rest.
    pub fn set_sampled(&mut self, on: bool) {
        self.sampling = on.then(|| Box::new(Sampling::of(self)));
        self.yields = if on { vec![0.0; self.pressed.len()] } else { Vec::new() };
        self.stands_within = if on { LINED_SHARE } else { 0.0 };
        self.lined.fill([f64::NAN; TRIPLE]);
        self.relined.fill(true);
        self.laid.fill([u64::MAX; LAID_KEYS]);
        self.vol_laid.fill(u64::MAX);
        self.wall_laid.fill(u64::MAX);
        self.reset_motion();
    }

    /// Whether it is stepped a sample at a time.
    pub fn is_sampled(&self) -> bool {
        self.sampling.is_some()
    }

    /// What it stores (erg), its values all of one time: the tree's (`Tree::stored`), the glottis's edge's, its jets' turbulence, its walls' at their limit and the air cut off's.
    fn stores_now(&mut self, tree: &mut Tree) -> f64 {
        let mut twice = self.pi[self.glottis_edge] * self.pi[self.glottis_edge] / self.mu[self.glottis_edge];
        tree.stored(self, |x, by| twice += *x * *x * by);
        for v in &self.slits {
            let shear = v.shear(self);
            twice += shear.stiffness * shear.displacement.powi(2);
            for m in v.margins {
                if let Some(c) = v.normal(self, m) {
                    twice += c.stiffness * m.compressed.powi(2);
                }
            }
        }
        HALF * twice + self.stores.iter().sum::<f64>() + self.walls_hold() + self.cut_holds()
    }

    /**
        The walls that give way over a step as long as this one's (`hold_wall`'s law): a moving node's air as the step
        begins -- its own, what its wall has given way to before and what its wall is to press in over the step
        (`moved`, a volume that grows taking it out) -- shared between the node and its wall where the two hold the least
        energy: its own up to its wall's pressure, the rest its wall's, at that pressure. A wall comes back the same way, as
        fast as the air can leave. So neither ever makes energy: what the two hold rises by no more than the wall's pressure
        times what it moved, however long the step and whatever the flows did in the last one. Where the air is within the limit and the
        wall stands, its motion is the step's own, as any other's. -> the nodes whose motion is so taken, into `taken`, each with it. */
    fn yield_walls(&mut self, moved: &mut [f64], taken: &mut Vec<(usize, f64)>) {
        for (&n, yields) in self.pressed.iter().zip(&mut self.yields) {
            let (most, air) = (self.press[n] * self.mp[n], self.q[n] - moved[n]);
            let least = -WALL_PULL_OF_PRESS * most;
            if *yields == 0.0 && air <= most && air >= least {
                continue;
            }
            let whole = air + *yields;
            self.q[n] = whole.max(least).min(most);
            *yields = whole - self.q[n];
            taken.push((n, std::mem::take(&mut moved[n])));
        }
    }

    /**
        A sample's step begun: the tract laid and its jets' and strikes' terms, as the reference lays them, and the
        network gathered to the glottis's two nodes. -> what the folds' step, or the glottis's edge's, needs of the air
        (`GlottisAir`, its `nodes`). */
    // (the noise stepped from the last step's flows and the glottis as last laid, as `begin_exchange` has it)
    pub(super) fn begin_sampled(&mut self, k: &TubeCoefficients) -> GlottisAir {
        let mut step = self.sampling.take().expect("a model stepped a sample at a time");
        step.before = if self.account.is_some() && self.started { self.stores_now(&mut step.tree) } else { 0.0 };
        if let Some(probe) = self.probe.as_mut() {
            self.injected = probe.next(self.time_step);
        }
        let counted = Bracket::begin();
        if k.stands > 0 {
            step.led.stand(self, k.stands);
            self.lay_tract(k);
            self.lay_widenings(k);
        }
        counted.end(Piece::LayTract, 0);
        let counted = Bracket::begin();
        let child = Bracket::begin();
        if k.stands > 0 {
            step.tree.lay(self);
            step.led.lay(self, &mut step.tree, k.stands, &mut step.moved);
            step.led.face(facing(k), self.started);
        }
        child.end(Piece::Coefficients, 0);
        let child = Bracket::begin();
        step.led.go_on(self, &mut step.tree, &mut step.moved, k.stands > 0);
        self.yield_walls(&mut step.moved, &mut step.taken);
        child.end(Piece::Motion, 0);
        counted.end(Piece::Answers, 0);
        let counted = Bracket::begin();
        let mut spent = 0.;
        if let Some(inward) = self.respiration.as_mut().and_then(|r| r.turn(self.lungs, self.noise.inhaling)) {
            self.noise.turn_breath(inward);
            for held in &mut self.stores[GLOTTIS_STORES..] {
                spent += std::mem::take(held);
            }
        }
        self.noise.step_noise(k);
        counted.end(Piece::Noise, 0);
        let counted = Bracket::begin();
        let [beside, ends] = step.led.facing();
        self.lay_joins(k, ends);
        counted.end(Piece::LayRest, 0);
        let counted = Bracket::begin();
        step.decayed = spent + self.lay_jets(k);
        let g = self.glottis_edge;
        let nodes = step.air_nodes(self, &[]);
        counted.end(Piece::Gathered, 0);
        let air = GlottisAir {
            own: [1.0; PAIR],
            now: nodes.free.map(|p| step.read.mean(p)),
            nodes: Some(nodes),
            momentum: self.pi[g],
            laid: 1.0 / self.mu[g],
            beside,
            recovered: [TRACT_RECOVERY_COEFF, GLOTTIS_RECOVERY_COEFF],
            struck: on_an_edge(self.glottis_strike, step.h),
            ..GlottisAir::default()
        };
        step.nodes = Some(nodes);
        self.sampling = Some(step);
        air
    }

    /**
        A sample's step ended: the glottis's edge laid from its sections as set and met there (`Nodes::meet`), its mean
        flow as the folds' step found it (`exchange_edge`) or, where they take none, found here, its jet's loss whole;
        that flow and the air the folds displaced put into the two nodes, and the network's answers completed and
        read. */
    /*
        (the account's stores as the step begins are read with the edge as now laid: its momentum held)

        (a jet's turbulence is fed what its loss took: `store_fed`, on this step's stages) */
    pub(super) fn end_sampled(&mut self, k: &TubeCoefficients) -> Radiated {
        let mut step = self.sampling.take().expect("a sample's step begun");
        let counted = Bracket::begin();
        let (h, monitor, g) = (step.h, self.account.is_some(), self.glottis_edge);
        let nodes = [self.trachea_top, self.pharynx_bottom];
        self.lay_glottis(step.led.facing()[0]);
        let stored = if monitor { self.stores_now(&mut step.tree) } else { 0.0 };
        let volume = self.glottis.0[0] * self.glottis.1[0] + self.glottis.0[1] * self.glottis.1[1];
        let displaced = if self.started && self.folds_displace { HALF * (volume - self.glottis_volume) } else { 0.0 };
        self.glottis_volume = volume;
        let drawn = self.exchange_sunk.take().unwrap_or([displaced; PAIR]);
        let sunk = drawn.map(|sunk| HALF * sunk);
        let met = step.nodes.expect("the glottis's two nodes");
        let folds = self.exchange_edge.take();
        let resists = if folds.is_some() { 0.0 } else { self.r[g] };
        let passage = |m: &Self, at: Nodes| {
            let meeting = at.meet(1.0 / m.mu[g], resists, m.pi[g], drawn, [0.0; TRIPLE]);
            let edge = folds.unwrap_or_else(|| {
                let [struck, pushes] = on_an_edge(m.glottis_strike, h);
                let (inertia, drive) = (meeting.inertia + struck, meeting.drive - pushes);
                let c = if drive >= 0.0 { m.cpos[g] } else { m.cneg[g] };
                let centred = TWO * drive / (inertia + (inertia * inertia + FOUR * c * drive.abs()).sqrt());
                let jet = h * c * centred.abs() * centred * centred;
                GlottisStep { centred, momentum: 0.0, lost: jet, jet }
            });
            (edge, meeting.flow(edge.centred))
        };
        let first = passage(self, met);
        let (edge, flow) = if folds.is_none() && !self.slits.is_empty() {
            let root = step.at_root(met, 1, -first.1, drawn[1]);
            self.contact_step(&mut step, first, root, |step, model, at| {
                let next = passage(model, at);
                (next, step.at_root(at, 1, -next.1, drawn[1]))
            })
        } else { first };
        let met = step.nodes.take().unwrap();
        let last = std::mem::replace(&mut step.sunk, drawn);
        for (i, drawn) in [flow, -flow].into_iter().enumerate() {
            step.tree.p[nodes[i]] = step.at_root(met, i, drawn, step.sunk[i]);
            self.pt[nodes[i]] = step.read.mean(step.tree.p[nodes[i]]);
        }
        let old = self.pi[g];
        (self.um[g], self.u[g]) = (edge.centred, self.pi[g] / self.mu[g] + step.read.gained(flow));
        self.pi[g] = self.mu[g] * self.u[g];
        self.glottis_jet = edge.jet;
        let child = Bracket::begin();
        step.tree.complete(self);
        child.end(Piece::Complete, 0);
        let mut taken = if monitor { step.tree.taken(self, &step.moved, self.lungs) } else { Taken::default() };
        if let Some(lung) = &mut self.respiration {
            let flow = step.tree.tracheal_flow(self.first_element[tube::FIRST_TRACHEA_SECTION]);
            let p = step.tree.p[LUNGS];
            taken.lungs = lung.advance(h, self.lungs, step.read, step.tree.over, flow, p);
        }
        step.taken.drain(..).for_each(|(n, moved)| step.moved[n] = moved);
        let child = Bracket::begin();
        step.tree.advance(self);
        for i in 0..self.slits.len() {
            if self.trace.3.is_some() && matches!(self.trace.0, Some(Sink::Breath(_))) {
                let loads = step.tree.slit_loads(self, i);
                self.slits[i].loads.push(loads);
            }
            let (muscle, heat) = step.tree.advance_cover(self, i);
            let (work, loss) = self.finish_slit(i, step.tree.shear_loss(i));
            taken.pressed += work + muscle;
            taken.lost += loss + heat;
        }
        let actuator = self.step_implant();
        child.end(Piece::Advance, 0);
        let skin = if self.noise.options.radiation_from_skin { step.tree.sent(self) } else { 0.0 };
        nodes.iter().for_each(|&node| self.p[node] = self.q[node] / self.mp[node]);
        if monitor {
            taken.lost += edge.lost + h * resists * step.read.square(flow);
            taken.pressed -= (0..PAIR).map(|i| self.pt[nodes[i]] * (sunk[i] + HALF * last[i])).sum::<f64>();
        }
        let struck = self.jets_struck(&self.jet_terms, |_| true, |el| step.tree.flowed(el));
        let mut fed = [0.0; STORES];
        for (s, fed) in fed[..GLOTTIS_STORES].iter_mut().enumerate() {
            let (el, forward, c) = if s >= END_STORES { (self.radiating[s - END_STORES].0, true, self.end_c[s - END_STORES]) } else { self.stir_lost[s] };
            if c != 0.0 && forward == (step.tree.lagged[el] >= 0.0) {
                *fed = h * c * step.tree.drew(el);
            }
        }
        let jets_before = if monitor { self.stores.iter().sum::<f64>() } else { 0. };
        let supplied = self.jets_settle(&struck, &mut fed, self.glottis_jet);
        taken.lost -= supplied;
        if monitor {
            let after = self.stores_now(&mut step.tree);
            let started = self.started;
            let decayed = if started { step.decayed } else { 0.0 };
            let (held, cut, recounted) = (self.walls_hold(), self.cut_holds(), std::mem::take(&mut self.recounted));
            let a = self.account.as_mut().expect("an account kept");
            let residual = after - stored + taken.lost - taken.lungs - taken.pressed - actuator;
            if !started { a.initial_air = stored; }
            a.air_residual += residual;
            let across = step.tree.p[nodes[0]] - step.tree.p[nodes[1]];
            let delivered = h * step.read.power(across, flow);
            let [drag, push] = on_an_edge(self.glottis_strike, h);
            let taken_by_jet = h * edge.centred * (push + drag * edge.centred);
            let change = HALF * (self.pi[g] - old) * (self.pi[g] + old) / self.mu[g];
            let at_edge = change + edge.lost + taken_by_jet + h * resists * step.read.square(flow) - delivered;
            let drawn = self.struck_list.iter().map(|&el| {
                let [mean, apart] = step.tree.flowed(el);
                let [drag, push] = self.strike[el];
                h * (TWO * drag * (mean * mean + apart) + push * mean)
            }).sum::<f64>();
            let at_jets = self.stores.iter().sum::<f64>() - jets_before - supplied - drawn - taken_by_jet;
            a.jets_residual += at_jets;
            a.worst_jets = a.worst_jets.max(at_jets.abs());
            a.edge_residual += at_edge;
            a.worst_edge = a.worst_edge.max(at_edge.abs());
            a.energy = after;
            a.losses += taken.lost + decayed;
            a.lungs += taken.lungs;
            a.actuator += actuator;
            a.volumes += taken.pressed;
            a.geometry += if started { stored - step.before + step.decayed } else { 0.0 };
            a.recounted += recounted;
            a.peak = a.peak.max(after.abs());
            a.worst_residual = a.worst_residual.max(residual.abs());
            (a.held, a.held_most) = (held, a.held_most.max(held));
            (a.cut, a.cut_most) = (cut, a.cut_most.max(cut));
        }
        self.sampling = Some(step);
        self.started = true;
        counted.end(Piece::Scattered, 0);
        self.pass_on(k, skin)
    }
}

/// What a sample's step took and was given (erg): its resistances', the lungs', and what the walls' and the folds' motion pressed into the air.
#[derive(Clone, Copy, Debug, Default)]
struct Taken {
    lost: f64,
    lungs: f64,
    pressed: f64,
}

#[cfg(test)]
mod tests {
    use super::super::frequency::tests::{still_tube, OPEN_GLOTTIS_CM2};
    use super::super::tests::{thrown, Pressed};
    use super::*;
    use crate::gestural::Gesture;
    use crate::rng::Mt19937;
    use crate::v24::gestural::{Curves, GesturalScore, CURVE_SAMPLING_RATE, F0, GLOTTAL_SHAPE, LIP, LUNG_PRESSURE, VOWEL};
    use crate::v24::glottis::PRESSURE;
    use crate::v24::tract::VocalTract;
    use crate::v24::voice::Voice;

    /// The model `still_tube` lays, stepped `steps` times a 48 kHz sample by this module's step.
    fn sampled(law: &str, area: f64, steps: usize) -> (PassiveModel, TubeCoefficients, f64) {
        let (mut model, k, _) = still_tube(law, "implicit", area);
        let h = 1.0 / (AUDIO_SAMPLING_RATE_HZ as f64 * steps as f64);
        model.set_rate(1.0 / h);
        model.set_sampled(true);
        (model, k, h)
    }

    /** Pressure between the two compartments can move air in the
    chest without spending the corresponding volume at the mouth.
    Count all muscle work through an opposing effort and recovery,
    including elastic energy carried across a phrase boundary. */
    #[test]
    fn opposed_chest_efforts_conserve_work_and_carry_posture() {
        let (mut air, k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        air.respiratory_system(r#"{"thorax":true}"#).unwrap();
        air.account = Some(Box::default());
        air.set_pressure_source(0., tube::FIRST_TRACHEA_SECTION as i32);
        for (n, drives) in [[0.; TRIPLE], [2000., 6000., 4000.], [0., 0., 5000.], [0.; TRIPLE]].into_iter().enumerate() {
            air.chest_effort(0., drives);
            for _ in 0..512 { air.proceed_time_step_with(&k); }
            let r = air.respiration().unwrap();
            let a = air.account.as_deref().unwrap();
            println!("{}", r.report());
            assert_eq!(a.lungs, r.tracheal_erg);
            assert!(a.residual().abs() < 1e-8 * a.peak.max(1.));
            assert!(r.residual().abs() < 1e-8 * r.muscle_erg.abs().max(1.));
            assert!(r.peak_error_erg < 1e-7 && r.resistance_erg >= 0.);
            let (x, shift) = r.posture();
            if n == 0 {
                assert_eq!(x.abs() + shift.abs() + r.muscle_erg.abs() + a.peak, 0.);
            } else if n == 1 {
                let [rib, abdomen, diaphragm] = r.chest_work().unwrap();
                assert!(x < 0. && shift < 0. && r.opposed_s() > 0.);
                assert!(rib > 0. && abdomen > 0. && diaphragm < 0.);
                assert!((rib + abdomen + diaphragm - r.muscle_erg).abs() < 1e-7);
            } else if n == 2 {
                assert!(r.inspired_cm3 > 0.);
            }
        }
        let r = air.respiration().unwrap();
        let posture = r.posture();
        let stored = r.initial_erg + r.muscle_erg - r.tracheal_erg - r.resistance_erg - r.integration_loss_erg;
        assert_ne!(posture.1, 0.);
        air.continue_breath(posture);
        air.reset_motion();
        let next = air.respiration().unwrap();
        assert_eq!(next.posture(), posture);
        assert!((next.initial_erg - stored).abs() < 1e-7);
        assert_eq!(next.muscle_erg + next.resistance_erg, 0.);
    }

    /** A voice's lungs have the pressure it asks however empty they are. The breath it begins on is held until it sounds, and once it
    has sounded and asks nothing they fill again by their own recoil; all of it paid for by its muscles. */
    #[test]
    fn a_voices_pressure_stands_as_its_lungs_empty() {
        const ASKED_DPA: f64 = 8000.;
        const STEPS: usize = 512;
        let (body, k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        let run = |above: f64, asked: f64| {
            let mut air = body.clone();
            air.account = Some(Box::default());
            air.respiratory_system(&format!(r#"{{"thorax":true,"above_rest_cm3":{above}}}"#)).unwrap();
            air.set_pressure_source(0., tube::FIRST_TRACHEA_SECTION as i32);
            for _ in 0..STEPS {
                assert_eq!(air.chest_effort(0., [asked, asked, 0.]), asked);
                air.proceed_time_step_with(&k);
            }
            let r = air.respiration().unwrap().clone();
            assert!(r.residual().abs() < 1e-8 * r.initial_erg.max(r.muscle_erg.abs()).max(1.));
            r
        };
        let full = run(0., ASKED_DPA).expired_cm3;
        for above in [900., -1000.] {
            let held = run(above, ASKED_DPA);
            assert!((held.expired_cm3 / full - 1.).abs() < 0.02, "{} cm3 for {full} at {above}", held.expired_cm3);
            assert!((held.muscle_erg > run(0., ASKED_DPA).muscle_erg) == (above < 0.));
        }
        let quiet = |air: &mut PassiveModel| {
            for _ in 0..STEPS {
                air.chest_effort(0., [0.; TRIPLE]);
                air.proceed_time_step_with(&k);
            }
            air.respiration().unwrap().clone()
        };
        let mut air = body.clone();
        air.respiratory_system("thorax").unwrap();
        air.set_pressure_source(0., tube::FIRST_TRACHEA_SECTION as i32);
        let full = air.respiration().unwrap().above_rest_cm3;
        let held = quiet(&mut air);
        assert!(full > 0. && (held.above_rest_cm3 - full).abs() < 1e-3 * full, "{full} cm3, then {}", held.above_rest_cm3);
        air.continue_breath((-1000., 0.));
        let let_go = quiet(&mut air);
        assert_eq!(let_go.muscle_erg, 0.);
        assert!(let_go.inspired_cm3 > 0. && let_go.above_rest_cm3 > -1000., "in {} out {} cm3", let_go.inspired_cm3, let_go.expired_cm3);
    }

    /** An unbalanced fold step must survive in the total. In a
    motionless, unpressurised tube it cannot be attributed to work
    by the changing tract. A later error of opposite sign may cancel
    in the net sum but must remain visible in the positive sum. */
    #[test]
    fn a_fold_error_cannot_be_charged_to_the_tract() {
        let (mut body, k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        body.account = Some(Box::default());
        let mut folds = 0.;
        for err in [1., -1.] {
            folds += err;
            body.begin_exchange(&k);
            body.end_exchange(&k, [0.; PAIR], GlottisStep::default(), [folds, 0., 0., 0., err, err, 0., 0.]);
            let a = body.account.as_deref().unwrap();
            assert_eq!(a.tract, 0.);
            assert_eq!(a.exchanged, 0.);
            assert_eq!(a.positive_folds_residual, 1.);
            assert_eq!(a.folds_residual, folds);
            assert_eq!(a.residual(), folds);
        }
    }

    /** At the published reference thickness, check the assembled
    poles against the two identical lumped masses on each side.
    Only the centre basis carries the moving tissue. */
    #[test]
    fn ventricular_icmc_mass_and_damping_agree_with_the_area_and_modes() {
        use crate::technique::{Gestures, Inlet};
        let reference = (50000.0_f64 / 0.11).sqrt() / (TWO * PI);
        let args = [format!("technique=ventricular:{reference}:1"), "ventricular-model=icmc2002".into()];
        let inlet = Gestures::read(&args).unwrap().inlet().unwrap();
        let mut tube = tube::Tube::new();
        for s in &mut tube.section[Inlet::FIRST..Inlet::FIRST + PAIR] {
            s.area_cm2 = 1.;
            s.length_cm = 0.22;
        }
        inlet.lay(&mut tube);
        for q in [1., HALF] {
            let (mut air, mut k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
            for i in Inlet::FIRST..Inlet::FIRST + PAIR {
                let s = &tube.section[i];
                assert!((s.area_cm2 - 0.04).abs() < 1e-12);
                k.area[i] = s.area_cm2;
                k.length[i] = s.length_cm;
            }
            air.lay_slit(inlet.hz.unwrap() * q, inlet.depth, inlet.model, None, None);
            air.proceed_time_step_with(&k);
            let [local, coupled] = air.ventricular_modes().unwrap();
            let m = air.slits.first().unwrap().margins[0];
            let damping = HALF * air.r[m.edge] * (air.mp[m.spring] / air.mu[m.edge]).sqrt();
            let area = TWO * 1.3 * 0.22 * HALF * GL_W[1];
            let mass = air.mu[m.edge] * area * area;
            let one = (GL_W[1] * HALF) * 0.11 / q;
            let high = (local[0].powi(2) + TWO * 80000. * q.sqrt() / (one * (TWO * PI).powi(2))).sqrt();
            println!("paired mass {mass:.5} g, damping {damping:.4}, local {local:.4?} Hz, coupled {coupled:.4?} Hz");
            assert!((mass - TWO * one).abs() < 1e-12 && (damping - 0.4).abs() < 1e-12);
            for f in [local[0], local[1], coupled[0]] { assert!((f - q * reference).abs() < 1e-9); }
            assert!((coupled[1] - high).abs() < 1e-9);
        }
        let bad = ["technique=kargyraa:1".into(), "ventricular-model=unknown".into()];
        assert!(Gestures::read(&bad).is_err());
    }

    /** Start both ventricular walls a small distance apart and
    moving inward. Nothing drives the duct after that instant. */
    #[test]
    fn ventricular_collision_in_still_air_spends_only_stored_energy() {
        closing("technique=ventricular:120:1", 1);
    }

    #[test]
    fn two_slits_cannot_supply_work_in_still_air() {
        closing("technique=aryepiglottic:75:1,ventricular:120:1", 1);
    }

    /** The nominal collision after 5 µs occurs within one base
    step. Compare time steps that also resolve the approach. */
    #[test]
    fn yielding_surfaces_stop_in_still_air_without_new_work() {
        let how = "technique=aryepiglottic:75:1,ventricular:120:1 aryepiglottic-cover=0.03 ventricular-cover=0.04:10:25";
        let runs = [1, 8, 16].map(|steps| closing(how, steps));
        for (a, b) in runs[1].iter().zip(&runs[2]) {
            for i in 0..PAIR {
                assert!((b.impulse_dpa_s[i] / a.impulse_dpa_s[i] - 1.).abs() < 0.01);
                assert!((b.peak_dpa[i] / a.peak_dpa[i] - 1.).abs() < 0.15);
                assert!(b.steps[i] > a.steps[i]);
            }
        }
    }

    fn closing(technique: &str, steps: usize) -> Vec<VentricularContact> {
        use crate::technique::Gestures;
        let (mut air, mut k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, steps);
        air.account = Some(Box::default());
        let controls = Gestures::read(&technique.split_whitespace().map(String::from).collect::<Vec<_>>()).unwrap();
        for i in controls.inlets().into_iter().flatten() {
            let site = i.model.site();
            assert!(air.supports_slit(site));
            air.lay_slit(i.hz.unwrap(), i.depth, i.model, controls.layer(i), controls.covers[site as usize]);
            k.area[site.first()..site.first() + PAIR].fill(0.04);
        }
        air.proceed_time_step_with(&k);
        for i in 0..air.slits.len() {
            let margins = air.slits[i].margins;
            for m in margins {
                air.q[m.spring] = (0.0001 - air.laid_a[m.element]) * m.length(&air);
                air.pi[m.edge] = -20. * m.length(&air) * air.mu[m.edge];
            }
            air.slits[i].stop.previous = Some(margins.map(|m| m.volume(&air, air.q[m.spring])));
        }
        let mut step = air.sampling.take().unwrap();
        let initial = air.stores_now(&mut step.tree);
        air.sampling = Some(step);
        let mut last = initial;
        for _ in 0..64 * steps {
            air.proceed_time_step_with(&k);
            let now = air.account.as_ref().unwrap().energy;
            for s in &air.slits {
                let gap = s.margins.map(|m| m.volume(&air, air.q[m.spring]));
                assert!(gap.iter().all(|&v| v >= 0.), "{:?} gap {gap:?}", s.site);
            }
            assert!(now <= last + 1e-10 * initial, "energy {now} after {last}");
            last = now;
        }
        let a = air.account.as_ref().unwrap();
        let residual = a.energy + a.losses - initial;
        for s in &air.slits {
            let c = air.slit_contact(s.site).unwrap();
            println!("{:?} collision x{steps} steps {:?} pressure {:.3?} dPa impulse {:.5?} dPa s, loss {:.5e}, total {initial:.6e} to {last:.6e} erg, residual {residual:.4e} erg", s.site, c.steps, c.peak_dpa, c.impulse_dpa_s, c.loss);
            if let Some(d) = air.slit_cover(s.site) {
                println!("{:?} min {:.6?} max {:.6?} heat {:.6?} erg, during contact {:.6?} erg", s.site, d.strain_min, d.strain_max, d.heat, d.in_contact);
                for side in 0..PAIR {
                    assert!(d.strain_max[side] > 0. && d.strain_max[side] < 1.);
                    assert!(d.in_contact[side] > 0. && d.heat[side] >= d.in_contact[side]);
                    assert!(c.steps[side] > 1);
                }
            }
            assert!(c.steps.iter().all(|&n| n > 0) && c.loss > 0. && c.unresolved == 0);
            assert_eq!(s.stop.pressure, [0.; PAIR]);
            assert_eq!([a.lungs, a.volumes, c.work], [0.; TRIPLE]);
        }
        assert!(a.geometry.abs() < EIGHT * f64::EPSILON * initial);
        assert!(residual.abs() < 1e-9 * initial && a.worst_residual < 1e-9 * initial);
        air.slits.into_iter().map(|s| s.stop.report).collect()
    }

    /** A common displacement leaves the link idle. A relative one
    stores the initial wave's energy alongside the two local springs.
    The link must give it back without adding work to the duct. */
    #[test]
    fn ventricular_shear_preserves_work_through_the_two_margins() {
        let (mut air, k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        air.account = Some(Box::default());
        air.lay_slit(120., 1., crate::technique::FoldModel::Ventricular(Default::default()), None, None);
        air.proceed_time_step_with(&k);
        let v = air.slits.first().unwrap();
        let springs = v.margins.map(|m| m.spring);
        let r = v.shear(&air).r;
        let excursion = 0.002;
        air.q[springs[0]] = excursion / r[0];
        air.q[springs[1]] = -excursion / r[1];
        assert!(v.shear(&air).displacement.abs() < 1e-15);
        air.q[springs[1]] = 0.;
        let link = v.shear(&air);
        let initial_link = HALF * link.stiffness * link.displacement.powi(2);
        assert!(initial_link > 0.);
        let mut step = air.sampling.take().unwrap();
        let initial = air.stores_now(&mut step.tree);
        air.sampling = Some(step);
        let mut peak = 0.0_f64;
        let mut last = initial;
        for _ in 0..512 {
            air.proceed_time_step_with(&k);
            let a = air.account.as_ref().unwrap();
            peak = peak.max((air.q[springs[1]] * r[1]).abs());
            assert!(a.energy <= last + 1e-10 * initial, "energy {} after {last}", a.energy);
            last = a.energy;
        }
        let a = air.account.as_ref().unwrap();
        let residual = a.energy + a.losses - initial - a.lungs - a.geometry - a.volumes;
        println!("shear energy {initial_link:.5e} total {initial:.6e} to {last:.6e} erg upper excursion {peak:.6e} cm residual {residual:.4e} erg");
        assert!(a.lungs == 0. && peak > 0.);
        assert!(residual.abs() < 1e-9 * initial);
        assert!(a.worst_residual < 1e-9 * initial);
    }

    /** The same volumes at fixed geometry. Double the free
    frequency of one margin while halving the other, then undo
    both commands at the new displacements. */
    #[test]
    fn local_stiffness_work_is_already_paid_for_at_unchanged_shape() {
        use crate::technique::Gestures;
        let set = Gestures::read(&["technique=ventricular:100:1".into()]).unwrap();
        let (mut air, k, _, initial) = relative_motion(set, 0.01);
        let site = FoldSite::Ventricular;
        let margins = air.slits[0].margins;
        let base = margins.map(|m| [air.mu[m.edge], air.r[m.edge]]);
        let mut total = [0_f64; PAIR];
        for hz in [[200_f64, 50.], [100., 100.]] {
            let ratio = hz.map(|f| (f / 100.).powi(2));
            for (i, m) in margins.iter().enumerate() {
                let work = HALF * air.q[m.spring].powi(2) * (ratio[i] / air.slits[0].margins[i].stiffness_ratio - 1.) / air.mp[m.spring];
                total[usize::from(work < 0.)] += work;
            }
            air.inlet_springs(&ratio.map(f64::ln));
            air.proceed_time_step_with(&k);
            assert_eq!(base, margins.map(|m| [air.mu[m.edge], air.r[m.edge]]));
            let [local, modes] = air.slit_modes(site).unwrap();
            let work = air.slit_spring_work(site).unwrap();
            let a = air.account.as_ref().unwrap();
            let net = work[0] + work[1];
            let residual = a.energy + a.losses - initial - net;
            println!("spring local {local:.4?} coupled {modes:.4?} Hz cumulative work {work:.8?} erg geometry {:.8} residual {residual:.4e}", a.geometry);
            for i in 0..PAIR {
                assert!((local[i] - hz[i]).abs() < 1e-9);
                assert!((work[i] - total[i]).abs() < 1e-10 * initial);
            }
            assert!(work[0] > 0. && work[1] < 0.);
            assert_eq!([a.lungs, a.volumes], [0.; PAIR]);
            assert!((a.geometry - net).abs() < 1e-10 * initial && residual.abs() < 1e-9 * initial);
        }
    }

    /** A fully participating ventricular surface has its own tissue,
    including its stiffness. The background wall alone should respond
    to a change in the compliance of the surrounding neck. */
    #[test]
    fn ventricular_modes_belong_to_the_engaged_tissue() {
        use crate::technique::Inlet;
        let hz = 120.;
        let (mut air, mut k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        air.lay_slit(hz, 1., crate::technique::FoldModel::Ventricular(Default::default()), None, None);
        let mut check = Vec::new();
        for gives in [[0., 0.], [-0.75, 3.], [3., -0.75]] {
            k.gives_more[Inlet::FIRST..Inlet::FIRST + PAIR].copy_from_slice(&gives);
            air.proceed_time_step_with(&k);
            let [local, coupled] = air.ventricular_modes().unwrap();
            println!("ventricular requested {hz} Hz, extra give {gives:?}, local {local:.4?}, coupled {coupled:.4?} Hz");
            check.push([local, coupled]);
        }
        for [local, coupled] in check {
            for f in [local[0], local[1], coupled[0]] { assert!((f - hz).abs() < 1e-9); }
            assert!(coupled[1] > hz);
        }
        let rigidity = |depth| {
            let (mut air, mut k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
            k.gives_more[Inlet::FIRST..Inlet::FIRST + PAIR].copy_from_slice(&[-0.75, 3.]);
            air.lay_slit(hz, depth, crate::technique::FoldModel::Ventricular(Default::default()), None, None);
            air.proceed_time_step_with(&k);
            air.slits.first().unwrap().margins.map(|m| 1. / air.mp[m.spring])
        };
        let [bare, mixed, full] = [0., HALF, 1.].map(rigidity);
        for i in 0..PAIR {
            assert!((mixed[i] - HALF * (bare[i] + full[i])).abs() < 1e-12 * mixed[i]);
        }
    }

    /** Changing only compliance must leave an idle airway at rest.
    With an initial wave and the supply removed, stiffening can absorb
    energy. The wave must not grow on relaxing or stiffening. */
    #[test]
    fn independent_tissue_loads_are_passive() {
        use crate::v24::tissue::{self, Tissue};
        let (body, mut k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        let region = tube::FIRST_MOUTH_SECTION..=tube::LAST_MOUTH_SECTION;
        let mixed = Tissue { tongue: 0.5, bone: 0. };
        for drive in [0., 5000.] {
            let mut air = body.clone();
            air.account = Some(Box::default());
            k.gives_more[region.clone()].fill(tissue::gives_more(mixed, false, 0.));
            air.set_pressure_source(drive, tube::FIRST_TRACHEA_SECTION as i32);
            for _ in 0..256 { air.proceed_time_step_with(&k); }
            air.set_pressure_source(0., tube::FIRST_TRACHEA_SECTION as i32);
            let was = air.account.as_ref().unwrap().energy;
            let mut last = was;
            for [tongue, cheek] in [[0., 1.], [1., 1.], [1., 0.], [0., 0.]] {
                k.gives_more[region.clone()].fill(tissue::separate(mixed, false, tongue, cheek));
                for _ in 0..64 {
                    air.proceed_time_step_with(&k);
                    let a = air.account.as_ref().unwrap();
                    assert!(a.energy <= last + 1e-9 * was);
                    last = a.energy;
                }
            }
            let a = air.account.as_ref().unwrap();
            let error = a.energy - a.initial_air + a.losses - a.volumes - a.geometry - a.lungs;
            println!("drive {drive} dPa work {:.5e} energy {was:.5e} to {last:.5e} change from geometry {:.5e} residual {error:.4e}", a.lungs, a.geometry);
            assert!(error.abs() < 1e-8 * was.max(1.));
            assert!(a.geometry <= 0.);
            if drive == 0. { assert_eq!(a.peak, 0.); } else { assert!(last < was); }
        }
    }

    /** With no motor effort the two directions have to be paid for by
    recoil alone. A chamber at rest has no source of energy. */
    #[test]
    fn passive_respiration_accounts_for_the_air_in_both_directions() {
        let (mut body, k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        body.account = Some(Box::default());
        assert!(body.respiratory_system(r#"{"compliance_cm3_per_dpa":0}"#).is_err());
        assert!(body.respiratory_system(r#"{"above_rest_cm3":-1500}"#).is_err());
        for start in [0., 450., -450.] {
            let mut air = body.clone();
            air.respiratory_system(&format!(r#"{{"above_rest_cm3":{start}}}"#)).unwrap();
            air.set_pressure_source(0., tube::FIRST_TRACHEA_SECTION as i32);
            for _ in 0..512 { air.proceed_time_step_with(&k); }
            let r = air.respiration().unwrap();
            let a = air.account.as_deref().unwrap();
            println!("{}\nnetwork {:.3e} peak {:.3e} work {:.3e}", r.report(), a.residual(), a.peak, a.lungs);
            assert_eq!(r.muscle_erg, 0.);
            assert_eq!(a.lungs, r.tracheal_erg);
            assert!(r.residual().abs() < 1e-9 * r.initial_erg.max(1.));
            assert!(a.residual().abs() < 1e-8 * a.lungs.abs().max(1.));
            assert!(r.peak_error_erg < 1e-7);
            if start == 0. {
                assert_eq!(a.peak + r.expired_cm3 + r.inspired_cm3, 0.);
                continue;
            }
            assert!((start - r.above_rest_cm3) * start > 0.);
            assert!(r.integration_loss_erg >= 0. && r.integration_loss_erg < 0.001 * r.resistance_erg);
            assert!(r.tracheal_erg > 0. && r.tracheal_erg < r.initial_erg);
            let (held, left) = (r.above_rest_cm3, r.initial_erg - r.tracheal_erg - r.resistance_erg - r.integration_loss_erg);
            air.continue_breath((held, 0.));
            air.reset_motion();
            let next = air.respiration().unwrap();
            assert_eq!(next.above_rest_cm3, held);
            assert_eq!(next.expired_cm3 + next.inspired_cm3 + next.muscle_erg, 0.);
            assert!((next.initial_erg - left).abs() < 1e-7);
        }
    }

    /// The serial flows are every branch's own, and the small record keeps exactly the fitter's two signals.
    #[test]
    fn paired_currents_and_pulses_match_the_full_record() {
        let (mut full, k, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        full.set_pressure_source(1e-6, tube::FIRST_TRACHEA_SECTION as i32);
        let mut short = full.clone();
        full.trace = Trace::breath();
        short.trace = Trace::pulses();
        for i in 0..256 {
            for model in [&mut full, &mut short] {
                model.set_folds_contact(i as f64 / 256.0);
                model.proceed_time_step_with(&k);
            }
            for (n, flow) in full.flows.iter().enumerate() {
                assert_eq!(flow.to_bits(), full.current(n).to_bits(), "branch {n} at {i}");
            }
        }
        full.trace.behind(7);
        short.trace.behind(7);
        assert!(short.trace.take_breath().is_empty());
        assert!(full.trace.take_pulses().is_none());
        let kept = full.trace.take_breath();
        let (flow, contact) = short.trace.take_pulses().unwrap();
        assert_eq!(flow.len(), kept.len());
        assert_eq!(contact.len(), kept.len());
        assert!(flow.iter().any(|x| *x != 0.0));
        for (i, sample) in kept.iter().enumerate() {
            assert_eq!(flow[i].to_bits(), sample.flow.to_bits());
            assert_eq!(contact[i].to_bits(), sample.contact.to_bits());
        }
        assert!(!full.trace.is_on() && !short.trace.is_on());
    }

    /**
        Walls thrown about at random stay in the account a sample at a time too, by the reference's own test and
        judgement (`thrown`), each tube laid for one step, for four and for sixteen: a wall at its strength's limit
        never gives more than it was given (`yield_walls`), whatever the air did between two layings. */
    #[test]
    fn walls_thrown_about_at_random_stay_in_its_account_too() {
        for (seed, lungs) in [(1, 0.0), (2, 24_000.0), (3, 8_000.0), (4, 0.0)] {
            for every in [1, 4, 16] {
                thrown(Pressed::new(lungs, true).sampled(every), seed, lungs);
            }
        }
    }

    /**
        A step a sample long is the network's own: the still tube of the network's tests stepped from rest with a flow
        put into the pharynx's first node for its first step alone, at one step a 48 kHz
        sample and at two, with each law of the ducts' losses. The lips' and the nostrils' flows' and that node's
        pressure's z-transforms, taken where they are damped enough that their sums have ended, against
        `Network::response_sampled`, which is the continuous response at two frequencies. */
    #[test]
    fn a_step_a_sample_long_is_the_networks_own() {
        for law in ["fitted", "zk", "2.4"] {
            for steps in [1, 2] {
                match_network(law, steps, sampled(law, MIN_AREA_CM2, steps));
            }
        }
    }

    /** The independent frequency solver and a pulse through the
    coupled time step must see the same shear, including for
    unequal exposed lengths. */
    #[test]
    fn ventricular_shear_matches_the_still_response() {
        let (mut model, mut k, h) = sampled("fitted", MIN_AREA_CM2, 1);
        model.lay_slit(180., 1., crate::technique::FoldModel::Ventricular(Default::default()), None, None);
        let first = crate::technique::Inlet::FIRST;
        k.length[first] *= 0.8;
        k.area[first..first + PAIR].copy_from_slice(&[0.10, 0.06]);
        model.lay_tract(&k);
        let slit = model.slits.first().unwrap();
        let e = slit.margins[0].element;
        let plate = |a| slit.parallel_plates(model.laid_j[e], a);
        let ratio = plate(0.01) / plate(0.02);
        assert!((ratio - 8.).abs() < 1e-12);
        let r = |a| slit.resistance(&model, e, a, model.r[FLOWS * e]);
        let values = [0., 0.01, 0.02, 0.05, 0.1, 0.2, 0.3].map(r);
        println!("closing plate ratio {ratio:.6}, steady resistance through opening {values:.7?}");
        assert_eq!(r(0.), r(MIN_AREA_CM2));
        assert!(values.windows(PAIR).all(|w| w[0].is_finite() && w[0] > w[1] && w[1] > 0.));
        assert!((r(0.1) / r(0.2) - TWO.powf(DC_EXPONENT)).abs() < 1e-10);
        match_network("ventricular", 1, (model, k, h));
    }

    /** The two tissue laws differ and the two independent shear
    links affect both the sampled march and the still network. */
    #[test]
    fn slits_share_air_and_reproduce_the_still_network() {
        use crate::technique::Gestures;
        let commands = ["technique=ventricular:80:1,aryepiglottic:100:1".into(), "ventricular-shear=80:0.5".into()];
        coupled_response(Gestures::read(&commands).unwrap());
    }

    #[test]
    fn normal_deformation_matches_the_still_network() {
        use crate::technique::Gestures;
        let specs = ["technique=aryepiglottic:100:1,ventricular:80:1", "ventricular-shear=80:0.5", "ventricular-cover=0.04", "aryepiglottic-cover=0.03:12:40"];
        coupled_response(Gestures::read(&specs.map(String::from)).unwrap());
    }

    fn coupled_response(controls: crate::technique::Gestures) {
        let (mut air, mut k, h) = sampled("fitted", MIN_AREA_CM2, 1);
        for i in controls.inlets().into_iter().rev().flatten() {
            let site = i.model.site();
            air.lay_slit(i.hz.unwrap(), i.depth, i.model, controls.layer(i), controls.covers[site as usize]);
            k.length[site.first()] *= 0.8;
        }
        let [a, b] = FoldSite::BOTH;
        assert_eq!([air.slits[0].site, air.slits[1].site], [a, b]);
        k.area[a.first()..b.first() + PAIR].copy_from_slice(&[0.10, 0.06, 0.13, 0.15]);
        air.lay_tract(&k);
        let r = air.slit_shear(b).unwrap();
        println!("upper G {:.4} dyn/cm² viscosity {:.5} dyn s/cm²", r.modulus, r.viscosity);
        assert!((r.modulus - 56199.07).abs() < 0.01 && (r.viscosity - 71.7185).abs() < 0.0001);
        for (site, hz) in [(a, 80.), (b, 100.)] {
            let [local, modes] = air.slit_modes(site).unwrap();
            println!("{site:?} local {local:.3?} linked {modes:.3?} Hz");
            assert!(local.iter().all(|&f| (f - hz).abs() < 1e-10));
            assert!((modes[0] - hz).abs() < 1e-10 && modes[1] > hz);
        }
        match_network("two slits", 1, (air, k, h));
    }

    fn relative_motion(controls: crate::technique::Gestures, strain: f64) -> (PassiveModel, TubeCoefficients, f64, f64) {
        use crate::technique::Inlet;
        let (mut air, mut k, h) = sampled("fitted", MIN_AREA_CM2, 1);
        k.length[Inlet::FIRST] *= 0.8;
        k.area[Inlet::FIRST..Inlet::FIRST + PAIR].copy_from_slice(&[0.10, 0.06]);
        air.account = Some(Box::default());
        air.lay_slit(100., 1., controls.inlet().unwrap().model, controls.ventricular_shear, None);
        air.proceed_time_step_with(&k);
        let v = air.slits.first().unwrap();
        let link = v.shear(&air);
        let [a, b] = v.margins;
        air.q[a.spring] = HALF * strain * link.distance / link.r[0];
        air.q[b.spring] = HALF * strain * link.distance / link.r[1];
        let mut step = air.sampling.take().unwrap();
        let initial = air.stores_now(&mut step.tree);
        air.sampling = Some(step);
        (air, k, h, initial)
    }

    /** At rest after a large excursion, neither the loss nor its
    source can be spent again. Only the material history remains. */
    #[test]
    fn ventricular_peak_softening_never_returns_the_released_work() {
        use crate::technique::Gestures;
        let make = |f: &str, limit: &str| Gestures::read(&["technique=ventricular:100:1".into(),
            format!("ventricular-shear=100:{f}"), format!("ventricular-shear-limit={limit}")]);
        for bad in ["0", "inf", "-1", "NaN"] { assert!(make("1", bad).is_err()); }
        assert!(make("0", "0.04").is_err());
        let controls = make("0.5", "0.04").unwrap();
        let (mut air, k, _, initial) = relative_motion(controls.clone(), 0.12);
        let mut last = initial;
        for _ in 0..512 {
            air.proceed_time_step_with(&k);
            let e = air.account.as_ref().unwrap().energy;
            assert!(e <= last + 1e-10 * initial);
            last = e;
        }
        let r = air.ventricular_shear().unwrap();
        let a = air.account.as_ref().unwrap();
        let (peak, retained) = (r.largest_strain, r.retained());
        let residual = a.energy + a.losses - initial;
        println!("shear peak {peak:.6} retained {retained:.6}, released {:.5e} of {initial:.5e} erg, residual {residual:.5e}", r.softening_erg);
        assert!(r.softening_erg > 0. && r.softening_erg + r.loss <= a.losses);
        assert!(retained < 1. && (retained * peak - 0.04).abs() < 1e-12);
        assert!(residual.abs() < 1e-9 * initial && a.worst_residual < 1e-9 * initial);
        air.reset_motion();
        let r = air.ventricular_shear().unwrap();
        assert_eq!(r.retained(), retained);
        assert_eq!([r.loss, r.softening_erg, r.peak], [0.; TRIPLE]);
        let (mut next, _, _, _) = relative_motion(controls, 0.);
        assert_eq!(next.ventricular_shear().unwrap().retained(), 1.);
        next.continue_shear(FoldSite::Ventricular, peak);
        next.proceed_time_step_with(&k);
        let r = next.ventricular_shear().unwrap();
        assert_eq!(r.retained(), retained);
        assert_eq!(r.softening_erg, 0.);
        assert_eq!(next.account.as_ref().unwrap().energy, 0.);
    }

    /** Check the material coefficients, heat in free decay, and
    the independently assembled still response at the same posture. */
    #[test]
    fn ventricular_mucosa_shear_dissipates_the_relative_motion() {
        use crate::technique::Gestures;
        let read = |value: &str| Gestures::read(&["technique=ventricular:100:1".into(), format!("ventricular-shear={value}")]);
        for bad in ["4:1", "251:1", "80:1.1", "NaN:0.2", "90"] { assert!(read(bad).is_err()); }
        assert!(Gestures::read(&["ventricular-shear=100:1".into()]).is_err());
        let controls = read("100:0.5").unwrap();
        let (mut air, k, h, initial) = relative_motion(controls, 0.01);
        for _ in 0..512 { air.proceed_time_step_with(&k); }
        let r = air.ventricular_shear().unwrap();
        let a = air.account.as_ref().unwrap();
        let residual = a.energy + a.losses - initial;
        println!("mucosa G {:.4} dyn/cm² viscosity {:.5} dyn s/cm² peak {:.6} heat {:.5e} of {:.5e} erg, residual {residual:.4e}", r.modulus, r.viscosity, r.peak, r.loss, initial);
        assert!((r.modulus - 71202.36).abs() < 0.01 && (r.viscosity - 93.6953).abs() < 0.0001);
        assert!(r.loss > 0. && r.loss < a.losses && r.beyond_s == 0.);
        assert!(residual.abs() < 1e-9 * initial && a.worst_residual < 1e-9 * initial);
        air.account = None;
        match_network("mucosa shear", 1, (air, k, h));
    }

    fn match_network(law: &str, steps: usize, (mut model, k, h): (PassiveModel, TubeCoefficients, f64)) {
        let network = model.network(&k);
        model.reset_motion();
        model.walls_anew();
        let (volume, n) = (1e-12, (0.02 / h).round() as usize);
        let out: Vec<[f64; 3]> = (0..n)
            .map(|step| {
                model.injected = if step == 0 { volume } else { 0.0 };
                let radiated = model.proceed_time_step_with(&k);
                [radiated.mouth / volume, radiated.nostrils / volume, model.section_pressure(tube::UPPER_GLOTTIS_SECTION) / volume]
            })
            .collect();
        let damping = 30.0 / (n as f64 * h);
        let (mut worst, mut largest) = ([0.0f64; 3], [0.0f64; 3]);
        for hz in [300.0, 900.0, 2100.0, 4000.0, 7500.0, 12000.0] {
            let s = Complex::new(damping, 2.0 * PI * hz);
            let back = (-(s * h)).exp();
            let (mut sums, mut power) = ([Complex::ZERO; 3], back);
            for x in &out {
                for j in 0..3 {
                    sums[j] += power * x[j];
                }
                power = power * back;
            }
            let response = network.response_sampled(s, h);
            let solved = [response.mouth, response.nostrils, response.inlet];
            for j in 0..3 {
                worst[j] = worst[j].max((sums[j] - solved[j]).abs());
                largest[j] = largest[j].max(solved[j].abs());
            }
        }
        for (j, what) in ["the lips' flow", "the nostrils' flow", "the pressure"].iter().enumerate() {
            println!("losses={law}, {steps} steps a sample: {what}'s steps {:.1e} of its largest from the continuous response at the step's two frequencies", worst[j] / largest[j]);
            assert!(worst[j] <= 1e-9 * largest[j], "losses={law}, {steps} steps a sample: {what}'s steps {:.2e} from the response, of {:.2e}", worst[j], largest[j]);
        }
    }

    /**
        The lungs' held pressure presses the network as it presses the reference: the still tube with its glottis
        open, the lungs' pressure set from rest (so small that the jets, quadratic in the flow, take no part),
        stepped a sample at a time and by the reference at its own rate; the lips' and the nostrils' flows and the
        mean pressures beside the glottis, each its mean over the last fifth of 50 ms. */
    #[test]
    fn the_lungs_press_it_as_they_press_the_reference() {
        let steady = |mut model: PassiveModel, k: &TubeCoefficients| -> [f64; 4] {
            const SECONDS: f64 = 0.05;
            let n = (SECONDS * model.rate_hz).round() as usize;
            model.set_pressure_source(1e-6, tube::FIRST_TRACHEA_SECTION as i32);
            let mut means = [0.0; 4];
            for step in 0..n {
                let radiated = model.proceed_time_step_with(k);
                if step >= n - n / 5 {
                    let now = [radiated.mouth, radiated.nostrils, model.pt[model.trachea_top], model.pt[model.pharynx_bottom]];
                    means.iter_mut().zip(now).for_each(|(mean, x)| *mean += x / (n / 5) as f64);
                }
            }
            means
        };
        let (reference, k, _) = still_tube("fitted", "implicit", OPEN_GLOTTIS_CM2);
        let (reduced, _, _) = sampled("fitted", OPEN_GLOTTIS_CM2, 1);
        let (theirs, ours) = (steady(reference, &k), steady(reduced, &k));
        for (what, (ours, theirs)) in ["the lips' flow", "the nostrils' flow", "the pressure below", "the pressure above"].iter().zip(ours.iter().zip(theirs)) {
            println!("{what}: {ours:.6e}, the reference's {theirs:.6e}, {:.1e} of it apart", (ours - theirs).abs() / theirs.abs());
            assert!((ours - theirs).abs() <= 1e-3 * theirs.abs(), "{what}: {ours:.6e} against the reference's {theirs:.6e}");
        }
    }

    /// JD2's speaker file and an open vowel of `lasts_s` seconds, its lips shut upon it a while (from, for: s) where asked; nothing where the file is not on this machine.
    fn an_open_vowel(lasts_s: f64, shut: Option<(f64, f64)>) -> Option<(String, GesturalScore)> {
        let voices = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap();
        let file = voices.file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            println!("skipped: JD2's speaker file is not on this machine");
            return None;
        }
        let lasts = |duration_s: f64, s_val: &str, d_val: f64, neutral: bool| Gesture { duration_s, s_val: s_val.into(), d_val, neutral, tau_s: 0.012, ..Gesture::default() };
        let mut score = GesturalScore::new();
        for (tier, gesture) in [(VOWEL, lasts(lasts_s, "a", 0.0, false)), (GLOTTAL_SHAPE, lasts(lasts_s, "modal", 0.0, false)), (F0, lasts(lasts_s, "", 84.0, false)), (LUNG_PRESSURE, lasts(lasts_s, "", 8000.0, false))] {
            score.seq[tier].gestures = vec![gesture];
        }
        if let Some((from, held)) = shut {
            score.seq[LIP].gestures = vec![lasts(from, "", 0.0, true), lasts(held, "ll-labial-closure", 0.0, false), lasts(lasts_s - from - held, "", 0.0, true)];
        }
        Some((file, score))
    }

    /// A score said by a speaker with its energy accounted, on the settings the body's returns were read on and `more`: its sound, and the air's model as it is left.
    fn says(file: &str, score: &GesturalScore, more: &str) -> (Vec<f64>, PassiveModel) {
        says_moved(file, score, more, |_, _| {})
    }

    /// The same, its curves changed before they are sounded.
    fn says_moved(file: &str, score: &GesturalScore, more: &str, change: impl Fn(&VocalTract, &mut Curves)) -> (Vec<f64>, PassiveModel) {
        let fossae = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().fossae(&[("JD2".to_string(), 1.0)]).unwrap().told();
        let args: Vec<String> = format!("mended=1 oversampling=1 workers=1 acoustics=vocalwind tissue=1 fossa={fossae} airways=men masses=exact tension=measured breath=jet account=1 {more}").split(' ').map(str::to_string).collect();
        let voice = Voice::asked(file, &args).unwrap();
        let mut curves = voice.curves(&voice.speaker.tract, score);
        change(&voice.speaker.tract, &mut curves);
        let (sound, synth) = voice.sound(&voice.speaker.tract, score, &curves, Trace::breath());
        (sound, *synth.passive.unwrap())
    }

    /**
        A mouth thrown about with no breath makes no more noise than a click, however wild what is asked of it: JD2's, his folds
        standing as for a vowel and his lungs at rest, each of its nineteen parts sent by chance to a new place in its range every
        60 ms or so, at once or by as much as three ranges a second. Its loudest is under twice his own [a]'s: people's clicks, the
        most a mouth makes of itself, often peak more than twice as high as the vowel after them begins (P. Ladefoged & A. Traill
        1994 on !Xoo, as A. L. Miller & S. Shah 2009 tell it). By the full model and by its reduction, the energy given back to a
        billionth of its greatest a step. No sound of speech is looked at: what this holds is the walls' own law (v24::flesh), so
        that no movement a score, a player or a fit may ever ask cracks. */
    #[test]
    fn a_mouth_thrown_about_makes_no_more_noise_than_a_click() {
        const LASTS_S: f64 = 0.8;
        const EVERY_S: f64 = 0.06;
        const CLICKS_OVER_VOWEL: f64 = 2.0;
        const RANGES_A_SECOND: [f64; 2] = [f64::INFINITY, 3.0];
        let Some((file, score)) = an_open_vowel(LASTS_S, None) else { return };
        let peak = |sound: &[f64]| sound.iter().fold(0.0f64, |most, x| most.max(x.abs()));
        for (step, seeds) in [("sample", 1..=4), ("leapfrog", 5..=5)] {
            let more = format!("section=measured step={step}");
            let vowel = peak(&says(&file, &score, &more).0);
            for (seed, ranges) in seeds.flat_map(|seed| RANGES_A_SECOND.map(|ranges| (seed, ranges))) {
                let wild = |tract: &VocalTract, curves: &mut Curves| {
                    let mut chance = Mt19937::new(seed);
                    for (part, line) in tract.param.iter().zip(&mut curves.tract) {
                        let (range, mut at, mut to) = (part.max - part.min, line[0], line[0]);
                        let most = ranges * range / CURVE_SAMPLING_RATE as f64;
                        for x in line.iter_mut() {
                            if chance.canonical() < 1.0 / (EVERY_S * CURVE_SAMPLING_RATE as f64) {
                                to = part.min + range * chance.canonical();
                            }
                            at += (to - at).clamp(-most, most);
                            *x = at;
                        }
                    }
                    curves.glottis[PRESSURE].fill(0.0);
                };
                let (sound, mut passive) = says_moved(&file, &score, &more, wild);
                let (account, loudest) = (passive.account.take().unwrap(), peak(&sound) / vowel);
                println!("{step}, seed {seed}, {ranges} ranges a second: {:.1} dB of its vowel's peak; the energy to {:.1e} of its peak a step", 20.0 * loudest.log10(), account.worst_residual / account.peak);
                assert!(sound.iter().all(|x| x.is_finite()), "{step}, seed {seed}: not a number");
                assert!(account.worst_residual <= 1e-9 * account.peak, "{step}, seed {seed}: the energy to {:.1e} of its peak a step", account.worst_residual / account.peak);
                assert!(loudest <= CLICKS_OVER_VOWEL, "{step}, seed {seed}, {ranges} ranges a second: {loudest:.2} times its vowel's peak");
            }
        }
    }

    /**
        A voice's breath is in its account: JD2's open vowel for a tenth of a second with its jet's noise, the walls' within
        the glottis (`WITHIN_GLOTTIS`) fed and striking to the last, by either section of the folds and either step. What the
        turbulence gives the air its stores give up, to rounding. */
    #[test]
    fn a_voices_breath_is_in_its_account() {
        let Some((file, score)) = an_open_vowel(0.1, None) else { return };
        for section in ["measured", "block"] {
            for step in ["leapfrog", "sample"] {
                let (_, mut passive) = says(&file, &score, &format!("section={section} step={step}"));
                let (account, held) = (passive.account.take().unwrap(), passive.stores[GLOTTIS_STORES + 1]);
                println!("{section}, {step}: the energy to {:.1e} of its peak a step, the walls' turbulence {held:.1e} erg at the end", account.worst_residual / account.peak);
                assert!(held > 0.0, "{section}, {step}: the walls' turbulence holds nothing");
                assert!(account.worst_residual <= 1e-12 * account.peak, "{section}, {step}: the energy to {:.1e} of its peak a step", account.worst_residual / account.peak);
            }
        }
    }

    /**
        A voice spoken a sample at a time is the reference's: JD2 (where the speaker's file is on this machine) on the
        settings the body's returns were read on, the noise silent, says an open vowel with its lips shut upon it and
        opened again, by the folds as their section has them and as the block has them, whose flat faces meet harder.
        Between the two readings the folds' periods before the lips begin to close, a cent apart at the most (the
        block's five), and the sound's level; and the energy, which each step gives back to rounding, as the reference's does.
          The block's faces meet too hard for the steps the reference takes for its shortest element: at five pressures
        and pitches of this vowel its level moved by 0.03 to 0.29 dB and its pitch by 1 to 11 cents when it took twice as
        many, and there this step lay within 0.11 dB of it. So it is held to that one; and at 5,000 dPa, since at 8,000 a
        pattern three pulses long is about to begin, which the reference shows from 480 kHz up and this step at any. */
    #[test]
    fn a_voice_spoken_a_sample_at_a_time_is_the_references() {
        let Some((file, mut score)) = an_open_vowel(0.3, Some((0.12, 0.07))) else { return };
        for (section, near, lung_dpa, steps) in [("measured", 1.0, 8_000.0, 1), ("block", 5.0, 5_000.0, 10)] {
            score.seq[LUNG_PRESSURE].gestures[0].d_val = lung_dpa;
            let said = |step: &str, steps: usize| {
                let (sound, mut passive) = says(&file, &score, &format!("noise=0 section={section} step={step} oversampling={steps}"));
                let account = passive.account.take().unwrap();
                let flow: Vec<f64> = passive.trace.take_breath().iter().map(|breath| breath.flow).collect();
                (sound, pulses(&flow[..(0.12 * passive.rate_hz) as usize], passive.rate_hz), account.worst_residual / account.peak)
            };
            let ((theirs, their_pulses, their_residual), (ours, our_pulses, residual)) = (said("leapfrog", steps), said("sample", 1));
            let level = |x: &[f64]| 10.0 * (x.iter().map(|x| x * x).sum::<f64>() / x.len() as f64).log10();
            let n = theirs.len().min(ours.len());
            let louder = level(&ours[..n]) - level(&theirs[..n]);
            let periods = |pulses: &[f64]| (pulses.len() - 1) as f64 / (pulses[pulses.len() - 1] - pulses[0]);
            let cents = 1200.0 * (periods(&our_pulses) / periods(&their_pulses)).log2();
            println!("{section}: {} pulses, {cents:+.2} cents and {louder:+.3} dB from the reference's, the energy to {residual:.1e} of its peak a step, the reference's to {their_residual:.1e}", our_pulses.len());
            assert!(our_pulses.len() == their_pulses.len() && cents.abs() <= near && louder.abs() <= 0.1, "{section}: {cents:+.2} cents and {louder:+.3} dB from the reference's");
            assert!(residual <= 4.0 * their_residual.max(1e-14), "{section}: the energy to {residual:.1e} of its peak a step, the reference's to {their_residual:.1e}");
        }
    }

    /// When each pulse of a flow taken `rate_hz` times a second begins (s): where it passes half the most it has been over the last fiftieth of a second, upward.
    fn pulses(flow: &[f64], rate_hz: f64) -> Vec<f64> {
        let back = (0.02 * rate_hz) as usize;
        let half: Vec<f64> = (0..flow.len()).map(|i| HALF * flow[i.saturating_sub(back)..=i].iter().fold(0.0f64, |most, x| most.max(*x))).collect();
        (1..flow.len()).filter(|&i| i > back && flow[i - 1] <= half[i] && flow[i] > half[i]).map(|i| (i as f64 - (flow[i] - half[i]) / (flow[i] - flow[i - 1])) / rate_hz).collect()
    }
}
