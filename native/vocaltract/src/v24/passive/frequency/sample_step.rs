/*
    VocalWind's network stepped a sample at a time (research/VOCALWIND_REDUCTION_PLAN.md, design 1): the reduction's
    step, on the network `PassiveModel::network` extracts for a still tube. With its coefficients held over a step h
    the network is linear, E dx/dt = A x + g -- x its nodes' pressures, its edges' flows, its viscous branches' flows
    and its thermal branches' pressures; g a flow put in and the lungs' held pressure -- and the two-stage Gauss
    method, whose stability function is the (2,2) Pade approximant of the exponential, steps it by one solve at one
    complex frequency:
        w  = (s1 E - A)^-1 (E x + g / s1),   s1 = (3 + i sqrt 3) / h
        x+ = x - (2/h) Re[(6 - 6 sqrt 3 i) w]
    w is the network's own answer at s1 from what it carries: the nodes' system a response solves
    (`Network::assemble`), each edge, branch and share adding what it holds to the right side, and each one's own
    answer read back from the nodes'. The step's two stages are the real parts of other weights on the same w, so
    what the resistances take over a step and what the sources give are said exactly, and the method conserves every
    quadratic invariant: the energy stored changes by just that (`Account`).
      Of order four, and stable whatever the step: no shortest element limits it, and a lossless mode turns on the
    unit circle. Its response is the continuous one's at two frequencies (`Network::response_sampled`), by which a
    step is held to the network it steps (the tests).
      What the answers are made with at s1 is laid once and not each step ("Stages" 2): each edge's admittance, a wall's
    with its spring's in it (`Network::sprung`), so that a wall is no unknown; each boundary layer's branches' answers
    (`Layer`, `Weighing`), so that a branch costs a step a few products; and the nodes' system, factored in the order
    that fills it least, what stands before what moves (frequency/symmetric.rs). */
use super::super::{duct_of, wall_moves, Kind, THERMAL_N};
use super::symmetric::{least_degree, Symmetric};
use super::{pole, Assembled, Branches, Complex, Ends, Laid, Network, PassiveModel, Response, Spring, Stepping, DIFFUSIVE_N, FLOWS, LUNGS, NODES, OPENINGS};
use crate::v24::tube;

/*
    The (2,2) Pade approximant of the exponential in partial fractions, R(z) = 1 + 2 Re[AFTER / (z - POLE)] for a real
    z: its pole 3 + i sqrt 3 and that pole's weight 6 - 6 sqrt 3 i. The two-stage Gauss method's stages have the same
    pole, each with the weight -2 sqrt 3 i (1 -+ z sqrt 3 / 6) taken at it: their mean's is -2 sqrt 3 i (MEAN), half
    their difference's -sqrt 3 + 3 i (APART). */
const SQRT_3: f64 = 1.732_050_807_568_877_2;
const POLE: Complex = Complex::new(3.0, SQRT_3);
const AFTER: Complex = Complex::new(6.0, -6.0 * SQRT_3);
const MEAN: Complex = Complex::new(0.0, -2.0 * SQRT_3);
const APART: Complex = Complex::new(-SQRT_3, 3.0);

/// A complex answer and its conjugate's, taken together: twice its real part.
const PAIRED: f64 = 2.0;

/// The products a reading of a branch is the sum of (`Weighing`): of its value, and of its drive's two parts.
const PRODUCTS: usize = 3;

/// A wall's values: its flow and its spring's pressure.
const WALL_VALUES: usize = 2;

/**
    Where each part's own values stand among a step's: the nodes' pressures first, an unknown each; then from `flows`
    the flows (`Network::flows`, then the radiations' inductances'), from `charges` each share's c_0's pressure, from
    `springs` each spring's, and from `layers` each boundary layer's branches' values (`Network::layers`). Those before
    `springs` have each an answer of its own in a step; the rest are read from what drives them (`Weighing`). */
#[derive(Clone, Copy, Debug)]
struct Places {
    flows: usize,
    charges: usize,
    springs: usize,
    layers: usize,
    all: usize,
}

impl Places {
    fn of(network: &Network) -> Places {
        let flows = network.mp.len();
        let charges = flows + network.flows().count() + network.ends.len();
        let springs = charges + network.shares.iter().map(Vec::len).sum::<usize>();
        let layers = springs + network.springs().count();
        Places { flows, charges, springs, layers, all: layers + DIFFUSIVE_N * network.layers().count() }
    }
}

/// The nodes a flow is between, with B's coefficients: nought where it has fewer than an element's.
#[derive(Clone, Copy, Debug)]
struct Joined {
    at: [usize; NODES],
    by: [f64; NODES],
}

impl Joined {
    /// `v` put into its nodes, by its coefficients.
    #[inline]
    fn give(&self, right: &mut [Complex], v: Complex) {
        for (&a, &c) in self.at.iter().zip(&self.by) {
            right[a] += v * c;
        }
    }

    /// The pressure `p` across it.
    #[inline]
    fn across(&self, p: &[Complex]) -> Complex {
        self.at.iter().zip(&self.by).fold(Complex::ZERO, |sum, (&a, &c)| sum + p[a] * c)
    }
}

/**
    An edge that ends on a spring of its own, as a step takes it: the node it is on with B's coefficient, what its
    spring's pressure puts on it, and its admittance. */
#[derive(Clone, Copy, Debug)]
struct Sprung {
    node: usize,
    by: f64,
    pressed: Complex,
    admittance: Complex,
}

/**
    A boundary layer's branches at the step's frequency: what each one's value puts on its flow's or its node's
    equation, a e / (s e + a) for a branch of resistance or conductance a that stores by e. */
#[derive(Clone, Copy, Debug)]
struct Layer {
    holds: [Complex; DIFFUSIVE_N],
}

impl Layer {
    fn of(branches: &Branches, s: Complex) -> Layer {
        Layer { holds: branches.map(|(a, e)| (s * e + Complex::new(a, 0.0)).recip() * (a * e)) }
    }

    /// What its values `v` put together.
    #[inline]
    fn held(&self, v: &[f64; DIFFUSIVE_N]) -> Complex {
        self.holds.iter().zip(v).fold(Complex::ZERO, |sum, (&holds, &v)| sum + holds * v)
    }
}

/**
    A share as a step takes it: its node, what its c_0's pressure and its branches' put on its node's equation (its
    admittance over s, and over what stands beside c_0), and its c_0's own answer: from its node's pressure, and from
    what it holds. */
#[derive(Clone, Copy, Debug)]
struct Charged {
    node: usize,
    own: Complex,
    beside: Complex,
    pressed: Complex,
    left: Complex,
}

/**
    One reading of a step from its answers: each value `kept` times what it was and the real part of `by` times its
    own answer. What has no answer of its own stores by some e, leaks by some a and is driven through some c, and
    answers (c q + e v) / (s e + a) from what drives it, q, and its value v: `springs` and `layers` hold the products
    of v, of q's real part and of its imaginary. A spring is driven by its edge's flow through B's coefficient and
    leaks nothing; a layer's branch is driven through its own a by its flow, or by its node's pressure less its c_0's. */
#[derive(Clone, Debug)]
struct Weighing {
    kept: f64,
    by: Complex,
    springs: Vec<[f64; PRODUCTS]>,
    layers: Vec<[[f64; DIFFUSIVE_N]; PRODUCTS]>,
}

impl Weighing {
    /// The reading of `network`'s steps of `h` seconds with `weight` at the approximant's pole.
    fn of(network: &Network, h: f64, weight: Complex, kept: f64) -> Weighing {
        let (s, by) = (POLE * (1.0 / h), weight * (-PAIRED / h));
        let products = |e: f64, a: f64, c: f64| {
            let answer = by * (s * e + Complex::new(a, 0.0)).recip();
            [kept + e * answer.re, c * answer.re, -c * answer.im]
        };
        let springs = network.springs().map(|spring| products(spring.c, 0.0, spring.by)).collect();
        let layers = network.layers().map(|branches| {
            let read = branches.map(|(a, e)| products(e, a, a));
            std::array::from_fn(|k| read.map(|products| products[k]))
        });
        Weighing { kept, by, springs, layers: layers.collect() }
    }
}

/// What a boundary layer's branches take (erg/s) with `drive` on them all and the values `v` held.
fn layer_takes(branches: &Branches, drive: f64, v: &[f64]) -> f64 {
    branches.iter().zip(v).map(|(&(a, _), &held)| a * (drive - held) * (drive - held)).sum()
}

impl Network {
    /// Its boundary layers' branches: each flow's that has them, in the flows' order, then each share's in its node's.
    fn layers(&self) -> impl Iterator<Item = Branches> + '_ {
        self.flows().filter_map(|flow| flow.branches).chain(self.shares.iter().flatten().map(|share| share.branches()))
    }

    /// The springs its edges end on alone, in the edges' order.
    fn springs(&self) -> impl Iterator<Item = Spring> + '_ {
        self.edges.iter().filter_map(|edge| edge.spring)
    }

    /// What each of a step's values stores energy by, in their order (`Places`).
    fn stores(&self) -> Vec<f64> {
        let flows = self.flows().map(|flow| flow.mu).chain(self.ends.iter().map(|end| end.inductance));
        let charges = self.shares.iter().flatten().map(|share| share.c0);
        let springs = self.springs().map(|spring| spring.c);
        let layers = self.layers().flat_map(|branches| branches.map(|(_, e)| e));
        self.mp.iter().copied().chain(flows).chain(charges).chain(springs).chain(layers).collect()
    }

    /// The flow into the lungs' held node (cm^3/s) at the values `v`: what they draw is its opposite.
    fn into_lungs(&self, places: &Places, v: &[f64]) -> f64 {
        self.flows().zip(&v[places.flows..]).map(|(flow, &u)| flow.held * u).sum()
    }

    /**
        What its resistances take (erg/s) at the values `v`: each flow's and its branches'; each radiating end's on
        what leaves it beside its inductance; each share's conductance g_0 and its branches', on its node's pressure
        less its c_0's. */
    fn takes(&self, places: &Places, v: &[f64]) -> f64 {
        let mut layers = v[places.layers..].chunks_exact(DIFFUSIVE_N);
        let mut of_layer = |branches: &Branches, drive: f64| layer_takes(branches, drive, layers.next().expect("a layer's values"));
        let mut taken = 0.0;
        for (flow, &u) in self.flows().zip(&v[places.flows..]) {
            taken += flow.r * u * u + flow.branches.as_ref().map_or(0.0, |branches| of_layer(branches, u));
        }
        let ends = &v[places.flows + self.edges.len()..places.charges];
        let (elements, inductances) = ends.split_at(ends.len() - self.ends.len());
        for ((end, u), radiated) in self.ends.iter().zip(elements.chunks_exact(FLOWS)).zip(inductances) {
            let out = end.d[0] * u[0] + end.d[1] * u[1] - radiated;
            taken += end.resistance * out * out;
        }
        let shares = self.shares.iter().enumerate().flat_map(|(a, shares)| shares.iter().map(move |share| (a, share)));
        for ((a, share), &charge) in shares.zip(&v[places.charges..]) {
            let across = v[a] - charge;
            taken += share.leak() * across * across + of_layer(&share.branches(), across);
        }
        taken
    }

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

/**
    A step's account (erg): what the network stored before it and after it, what its sources gave over it -- the
    flow put in, on its node's mean pressure over the step; the lungs' held pressure, on the mean flow they drew --
    and what its resistances took, at the step's two stages. After less before is given less taken, to rounding. */
#[derive(Clone, Copy, Debug)]
pub struct Account {
    pub before: f64,
    pub after: f64,
    pub given: f64,
    pub taken: f64,
}

/// A step as it is read: its answers, the values before it, and what drives the values that have no answer of their own.
struct Reading<'a> {
    places: &'a Places,
    answers: &'a [Complex],
    was: &'a [f64],
    sprung: usize,
    on: &'a [usize],
    charged: &'a [Charged],
}

impl Reading<'_> {
    /// Every value read by `weighing` into `values`.
    fn read(&self, weighing: &Weighing, values: &mut [f64]) {
        let Places { flows, charges, springs, layers, .. } = *self.places;
        let (through, charge) = (&self.answers[flows..charges], &self.answers[charges..]);
        let Weighing { kept, by, .. } = *weighing;
        for ((v, &was), w) in values[..springs].iter_mut().zip(self.was).zip(self.answers) {
            *v = kept * was + (by.re * w.re - by.im * w.im);
        }
        for (((v, &was), [held, re, im]), drive) in values[springs..layers].iter_mut().zip(&self.was[springs..]).zip(&weighing.springs).zip(&through[self.sprung..]) {
            *v = held * was + (re * drive.re + im * drive.im);
        }
        let of_flows = self.on.iter().map(|&flow| through[flow]);
        let of_shares = self.charged.iter().zip(charge).map(|(share, &charge)| self.answers[share.node] - charge);
        let (values, _) = values[layers..].as_chunks_mut::<DIFFUSIVE_N>();
        let (was, _) = self.was[layers..].as_chunks::<DIFFUSIVE_N>();
        for (((v, was), [held, re, im]), drive) in values.iter_mut().zip(was).zip(&weighing.layers).zip(of_flows.chain(of_shares)) {
            for i in 0..DIFFUSIVE_N {
                v[i] = held[i] * was[i] + (re[i] * drive.re + im[i] * drive.im);
            }
        }
    }
}

/**
    A still network and what it carries from step to step, each `h` seconds long (the module's), its walls sprung and its
    unknowns in the order they are eliminated in.

    `stands`: How many of its unknowns stand as the tract speaks: the first.

    `system`: The nodes' system at the step's frequency, factored. `stores`: What each value stores energy by.

    `flows`: The nodes its flows are between, but those that end on a spring and the radiations' inductances': the
    edges' first. `admittances`: Each such edge's at the step's frequency; `inverses`, the radiating ends' edges'
    matrices inverted there; `sprung`, the edges that end on a spring. `pressed`: The flows on the lungs' node, with
    B's coefficient on it.

    `layers`: Its boundary layers (`Network::layers`); `on`, the flow each of a flow's is on. `charged`: Its shares.

    `after`: How a step's end is read from its answers.

    `x`, `was`: Its values, and as they were before the last step; `answers`, that step's; `put`, the flow put in
    through it and the lungs' pressure it was pressed by. `lungs`: The lungs' pressure from the next step on. */
pub struct Sampled {
    network: Network,
    h: f64,
    stands: usize,
    system: Symmetric,
    stores: Vec<f64>,
    flows: Vec<Joined>,
    admittances: Vec<Complex>,
    inverses: Ends,
    sprung: Vec<Sprung>,
    pressed: Vec<(usize, f64)>,
    layers: Vec<Layer>,
    on: Vec<usize>,
    charged: Vec<Charged>,
    after: Weighing,
    places: Places,
    x: Vec<f64>,
    was: Vec<f64>,
    answers: Vec<Complex>,
    put: (f64, f64),
    lungs: f64,
}

impl Sampled {
    /// `network` at rest, to be stepped `h` seconds at a time.
    pub fn new(network: Network, h: f64) -> Sampled {
        let network = network.sprung();
        let order = least_degree(&network.graph(), &network.moves);
        let network = network.renumbered(&order);
        let s = POLE * (1.0 / h);
        let mut system = Symmetric::new(&network.graph());
        let Assembled { inverses, .. } = network.assemble(s, Stepping::Continuous, &mut system);
        system.factor(0);
        let joined = |flow: &Laid| {
            let node = |i: usize| flow.at.get(i).copied().unwrap_or((0, 0.0));
            Joined { at: std::array::from_fn(|i| node(i).0), by: std::array::from_fn(|i| node(i).1) }
        };
        let sprung = network.edges.iter().filter_map(|edge| {
            let (spring, (node, by)) = (edge.spring?, edge.at[0]);
            Some(Sprung { node, by, pressed: s.recip() * -spring.by, admittance: edge.impedance(s).recip() })
        });
        let shares = network.shares.iter().enumerate().flat_map(|(node, shares)| shares.iter().map(move |share| (node, share)));
        let charged = shares.map(|(node, share)| {
            let (admittance, stored) = (share.admittance(s), (s * share.c0).recip());
            Charged { node, own: admittance / s, beside: admittance / share.beside(s), pressed: admittance * stored, left: stored }
        });
        let places = Places::of(&network);
        Sampled {
            h,
            stands: network.moves.iter().filter(|&&moves| !moves).count(),
            system,
            stores: network.stores(),
            flows: network.flows().filter(|flow| flow.spring.is_none()).map(joined).collect(),
            admittances: network.edges.iter().filter(|edge| edge.spring.is_none()).map(|edge| edge.impedance(s).recip()).collect(),
            inverses,
            sprung: sprung.collect(),
            pressed: network.flows().map(|flow| flow.held).enumerate().filter(|&(_, held)| held != 0.0).collect(),
            layers: network.layers().map(|branches| Layer::of(&branches, s)).collect(),
            on: network.flows().enumerate().filter(|(_, flow)| flow.branches.is_some()).map(|(i, _)| i).collect(),
            charged: charged.collect(),
            after: Weighing::of(&network, h, AFTER, 1.0),
            x: vec![0.0; places.all],
            was: vec![0.0; places.all],
            answers: vec![Complex::ZERO; places.springs],
            places,
            put: (0.0, 0.0),
            lungs: 0.0,
            network,
        }
    }

    /// The lungs' pressure (dPa), held from the next step on.
    pub fn set_lungs(&mut self, pressure: f64) {
        self.lungs = pressure;
    }

    /// Its values: the nodes' pressures, the flows, the springs' and what the boundary layers carry.
    pub fn size(&self) -> usize {
        self.places.all
    }

    /// The unknowns that stand as the tract speaks and those that move, and the entries their factors have below the diagonal.
    pub fn eliminated(&self) -> ((usize, usize), usize) {
        ((self.stands, self.places.flows - self.stands), self.system.fill())
    }

    /// The moving unknowns' rows factored again, as a tract that moves has them each step; what stands is kept.
    pub fn factor_moving(&mut self) {
        self.system.factor(self.stands);
    }

    /**
        One step (the module's), with the flow `inlet` (cm^3/s) put into the pharynx's first node throughout it and
        the lungs' pressure held as set. */
    /*
        what each node, flow and share's c_0 holds of its own; each flow's branches', the lungs' pressure, the flow
        put in

        each edge's answer to what it holds, put into its nodes: the edges', the sprung ones', the radiating ends',
        the shares'

        the nodes' pressures, and each answer completed by them

        every value read as the step leaves it */
    pub fn step(&mut self, inlet: f64) {
        std::mem::swap(&mut self.x, &mut self.was);
        self.put = (inlet, self.lungs);
        let Sampled { network, h, system, stores, flows, admittances, inverses, sprung, pressed, layers, on, charged, after, places, x, was, answers, lungs, .. } = self;
        let over_s = POLE.recip() * *h;
        for ((w, &e), &v) in answers.iter_mut().zip(stores.iter()).zip(was.iter()) {
            *w = Complex::new(e * v, 0.0);
        }
        let (p, rest) = answers.split_at_mut(places.flows);
        let (through, charge) = rest.split_at_mut(places.charges - places.flows);
        let (values, _) = was[places.layers..].as_chunks::<DIFFUSIVE_N>();
        let (of_flows, of_shares) = layers.split_at(on.len());
        let (on_flows, on_shares) = values.split_at(on.len());
        for ((layer, v), &flow) in of_flows.iter().zip(on_flows).zip(on.iter()) {
            through[flow] += layer.held(v);
        }
        for &(flow, held) in pressed.iter() {
            through[flow] -= over_s * (*lungs * held);
        }
        p[network.inlet] += over_s * inlet;
        let (edges, ends) = flows.split_at(admittances.len());
        let (through_edges, rest) = through.split_at_mut(edges.len());
        let (through_sprung, rest) = rest.split_at_mut(sprung.len());
        let (through_ends, radiated) = rest.split_at_mut(ends.len());
        for ((w, edge), &y) in through_edges.iter_mut().zip(edges).zip(admittances.iter()) {
            *w = *w * y;
            edge.give(p, *w);
        }
        for ((w, edge), &v) in through_sprung.iter_mut().zip(sprung.iter()).zip(&was[places.springs..]) {
            *w = (*w + edge.pressed * v) * edge.admittance;
            p[edge.node] += *w * edge.by;
        }
        let pairs = || ends.chunks_exact(FLOWS).zip(inverses.iter());
        for (((pair, inverse), w), out) in pairs().zip(through_ends.chunks_exact_mut(FLOWS)).zip(radiated.iter_mut()) {
            let holds = [w[0], w[1], *out];
            [w[0], w[1], *out] = inverse.map(|row| row.iter().zip(&holds).fold(Complex::ZERO, |sum, (&y, &v)| sum + y * v));
            pair[0].give(p, w[0]);
            pair[1].give(p, w[1]);
        }
        for (((w, share), &v), (layer, held)) in charge.iter_mut().zip(charged.iter()).zip(&was[places.charges..]).zip(of_shares.iter().zip(on_shares)) {
            let holds = share.own * v + share.beside * layer.held(held);
            p[share.node] += holds;
            *w = (*w - holds) * share.left;
        }
        system.solve(p);
        for ((w, edge), &y) in through_edges.iter_mut().zip(edges).zip(admittances.iter()) {
            *w -= edge.across(p) * y;
        }
        for (w, edge) in through_sprung.iter_mut().zip(sprung.iter()) {
            *w -= p[edge.node] * edge.by * edge.admittance;
        }
        for (((pair, inverse), w), out) in pairs().zip(through_ends.chunks_exact_mut(FLOWS)).zip(radiated.iter_mut()) {
            let across = [pair[0].across(p), pair[1].across(p)];
            let [a, b, c] = inverse.map(|row| row[0] * across[0] + row[1] * across[1]);
            w[0] -= a;
            w[1] -= b;
            *out -= c;
        }
        for (w, share) in charge.iter_mut().zip(charged.iter()) {
            *w += share.pressed * p[share.node];
        }
        Reading { places, answers, was, sprung: edges.len(), on, charged }.read(after, x);
    }

    /// The flows out at the lips and at the nostrils as the last step left them (cm^3/s).
    pub fn radiated(&self) -> [f64; OPENINGS] {
        let ends = &self.x[self.places.flows + self.network.edges.len()..];
        [0, 1].map(|e| self.network.ends[e].d.iter().zip(&ends[e * FLOWS..]).map(|(d, u)| d * u).sum())
    }

    /// The pressures beside the glottis as the last step left them (dPa): the trachea's last node's, the pharynx's first's.
    pub fn beside_glottis(&self) -> (f64, f64) {
        (self.x[self.network.below], self.x[self.network.inlet])
    }

    /// The last step, to be read.
    fn last(&self) -> Reading<'_> {
        Reading { places: &self.places, answers: &self.answers, was: &self.was, sprung: self.admittances.len(), on: &self.on, charged: &self.charged }
    }

    /// The last step's account: its stages' mean and half their difference read off its answers, as its end was.
    pub fn account(&self) -> Account {
        let (network, places) = (&self.network, &self.places);
        let energy = |v: &[f64]| self.stores.iter().zip(v).map(|(c, v)| c * v * v).sum::<f64>() / 2.0;
        let [mean, apart] = [MEAN, APART].map(|weight| {
            let mut read = vec![0.0; places.all];
            self.last().read(&Weighing::of(network, self.h, weight, 0.0), &mut read);
            read
        });
        let (inlet, lungs) = self.put;
        Account {
            before: energy(&self.was),
            after: energy(&self.x),
            given: self.h * (inlet * mean[network.inlet] - lungs * network.into_lungs(places, &mean)),
            taken: self.h * (network.takes(places, &mean) + network.takes(places, &apart)),
        }
    }
}

/**
    A part of the network as laid, counted (`PassiveModel::census`): whether its walls move as the tract speaks, its
    elements, the pressures its nodes hold, its flows, what its boundary layers carry (a viscous branch a flow, a
    thermal one a pressure) and the walls on its nodes, each a flow and its spring's pressure. */
#[derive(Clone, Debug, PartialEq)]
pub struct Counted {
    pub part: &'static str,
    pub moves: bool,
    pub elements: usize,
    pub pressures: usize,
    pub flows: usize,
    pub layers: usize,
    pub walls: usize,
}

impl Counted {
    /// The values a step carries for it: its pressures, flows and layers, and each wall's.
    pub fn values(&self) -> usize {
        self.pressures + self.flows + self.layers + WALL_VALUES * self.walls
    }
}

/// A part of the network as the census names it, and whether its walls move as the tract speaks.
type Part = (&'static str, bool);

/// The part a section's elements are counted in.
fn part_of(section: usize) -> Part {
    let part = match duct_of(section).map(|(first, _, _)| first) {
        Some(tube::FIRST_TRACHEA_SECTION) => "trachea",
        Some(tube::FIRST_PHARYNX_SECTION) => "pharynx and mouth",
        Some(tube::FIRST_NOSE_SECTION) if wall_moves(section) => "velic port",
        Some(tube::FIRST_NOSE_SECTION) => "nose",
        Some(tube::FIRST_FOSSA_SECTION) => "piriform fossa",
        _ => "sinuses",
    };
    (part, wall_moves(section))
}

/// The count of `part` among `parts`, begun where it is not there yet.
fn counted(parts: &mut Vec<Counted>, (part, moves): Part) -> &mut Counted {
    let at = parts.iter().position(|c| c.part == part).unwrap_or(parts.len());
    if at == parts.len() {
        parts.push(Counted { part, moves, elements: 0, pressures: 0, flows: 0, layers: 0, walls: 0 });
    }
    &mut parts[at]
}

/// The nodes among `nodes` that no part has yet, taken for `part`: how many (a node two parts share is the first's).
fn taken(of: &mut [Option<Part>], nodes: &[usize], part: Part) -> usize {
    let mut fresh = 0;
    for &node in nodes {
        if of[node].is_none() {
            of[node] = Some(part);
            fresh += 1;
        }
    }
    fresh
}

impl PassiveModel {
    /**
        The network as laid, counted by its parts (the plan's stage 1): each duct's elements, its nodes' pressures
        (a node two ducts share is the first's), its flows and what its boundary layers carry; the walls with the
        part their node is of; the glottis's edge; the sinuses, each a neck's flow and a cavity's pressure; each
        radiation's inductance with its end's duct. The lungs' node and the radiating ends' hold nothing and are
        not counted. */
    pub fn census(&self) -> Vec<Counted> {
        let mut parts: Vec<Counted> = Vec::new();
        let mut of: Vec<Option<Part>> = vec![None; self.mp.len()];
        of[LUNGS] = Some(("lungs", false));
        for &(_, end) in &self.radiating {
            of[end] = Some(("radiation", false));
        }
        let viscous = if self.viscous_layer { FLOWS * DIFFUSIVE_N } else { 0 };
        for (e, el) in self.elements.iter().enumerate() {
            let part = part_of(el.section);
            let thermal = if self.thermal_live() { (0..NODES).filter(|m| self.ty[NODES * e + m] != 0.0).count() * THERMAL_N } else { 0 };
            let fresh = taken(&mut of, &el.nodes, part);
            let count = counted(&mut parts, part);
            (count.elements, count.pressures, count.flows, count.layers) = (count.elements + 1, count.pressures + fresh, count.flows + FLOWS, count.layers + viscous + thermal);
        }
        for edge in &self.edges {
            match edge.kind {
                Kind::Wall => {
                    let part = of[edge.from].unwrap_or(("walls", false));
                    taken(&mut of, &[edge.to], part);
                    counted(&mut parts, part).walls += 1;
                }
                Kind::Inductance(w) => counted(&mut parts, part_of(self.elements[self.radiating[w].0].section)).flows += 1,
                Kind::Glottis => counted(&mut parts, ("glottis", true)).flows += 1,
                Kind::Neck(_) => {
                    let part = ("sinuses", false);
                    let fresh = taken(&mut of, &[edge.to], part);
                    let count = counted(&mut parts, part);
                    (count.pressures, count.flows) = (count.pressures + fresh, count.flows + 1);
                }
            }
        }
        parts
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{still_tube, OPEN_GLOTTIS_CM2};
    use super::*;
    use crate::v24::tds::MIN_AREA_CM2;
    use crate::v24::tube::{LOWER_GLOTTIS_SECTION, UPPER_GLOTTIS_SECTION};
    use std::f64::consts::PI;

    /**
        A step a sample long is the network's own: the still tube of this folder's tests stepped from rest with a
        flow put into the pharynx's first node for its first step alone, at one step a 48 kHz sample and at two,
        with each law of the ducts' losses, the glottis shut and open. The lips' and the nostrils' flows' and that
        node's pressure's z-transforms, taken where they are damped enough that their sums have ended, against
        `Network::response_sampled`, which is the continuous response at two frequencies: within 1e-9 of the
        response's largest (22 December 2026: 1.1e-12 at most). And every step's account closes: what it stores
        after less before is what it was given less what its resistances took, within 1e-9 of the most it stored
        (1e-14). The model's census counts every value the step carries. */
    #[test]
    fn a_step_a_sample_long_is_the_networks_own() {
        for (law, area) in [("fitted", MIN_AREA_CM2), ("zk", MIN_AREA_CM2), ("2.4", MIN_AREA_CM2), ("fitted", OPEN_GLOTTIS_CM2), ("zk", OPEN_GLOTTIS_CM2)] {
            let (mut model, k, _) = still_tube(law, "implicit", area);
            let network = model.network(&k);
            let counted: usize = model.census().iter().map(Counted::values).sum();
            for steps in [1.0, 2.0] {
                let h = 1.0 / (48000.0 * steps);
                let said = format!("losses={law}, the glottis {area} cm^2 open, {steps} steps a sample");
                let mut sampled = Sampled::new(network.clone(), h);
                assert_eq!(counted, sampled.size(), "{said}: the census counts every value a step carries");
                let n = (0.02 / h).round() as usize;
                let (mut out, mut open, mut most) = (Vec::with_capacity(n), 0.0f64, 0.0f64);
                for step in 0..n {
                    sampled.step(if step == 0 { 1.0 } else { 0.0 });
                    let (account, [mouth, nostrils], (_, inlet)) = (sampled.account(), sampled.radiated(), sampled.beside_glottis());
                    out.push([mouth, nostrils, inlet]);
                    open = open.max((account.after - account.before - account.given + account.taken).abs());
                    most = most.max(account.after);
                }
                println!("{said}: {} values; its account open by {:.1e} of the most it stored", sampled.size(), open / most);
                assert!(open <= 1e-9 * most, "{said}: its account open by {open:.2e} erg, of {most:.2e} stored at most");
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
                    println!("{said}: {what}'s steps {:.1e} of its largest from the continuous response at the step's two frequencies", worst[j] / largest[j]);
                    assert!(worst[j] <= 1e-9 * largest[j], "{said}: {what}'s steps {:.2e} from the response, of {:.2e}", worst[j], largest[j]);
                }
            }
        }
    }

    /**
        The lungs' held pressure presses the network as it presses the reference: the still tube with its glottis
        open, the lungs' pressure set from rest (so small that the reference's jets, quadratic in the flow, take no
        part), stepped a sample at a time and by the reference at its own rate; the lips' and the nostrils' flows
        and the pressures beside the glottis, each its mean over the last fifth of 50 ms, within a thousandth of the
        reference's (22 December 2026: 9e-5 at most, the nostrils' flow's). And its account closes with the lungs'
        work in it.
          The reference's pressures are its corrected ones, which its edges' own equations take and its folds are
        pressed by (`glottis_pressures`): in a steady flow those are the network's. The pressures it stores
        (`section_pressure`) differ from them beside the glottis by its step's correction, dt^2/12 of the second
        difference its edges make of the pressure, which a resistance's drop has and a wave's has not: printed, as
        parts of the pressure across the glottis (22 December 2026: 7e-4 more below and 7e-3 less above, the glottis
        0.1 cm^2 open). */
    #[test]
    fn the_lungs_press_it_as_they_press_the_reference() {
        let (mut model, k, rate) = still_tube("fitted", "implicit", OPEN_GLOTTIS_CM2);
        let network = model.network(&k);
        let (pressure, seconds, last) = (1e-6, 0.05, 0.01);
        model.set_pressure_source(pressure, tube::FIRST_TRACHEA_SECTION as i32);
        let (n, tail) = ((seconds * rate).round() as usize, (last * rate).round() as usize);
        let mut reference = [0.0f64; 6];
        for step in 0..n {
            let radiated = model.proceed_time_step_with(&k);
            if step >= n - tail {
                let stored = [LOWER_GLOTTIS_SECTION, UPPER_GLOTTIS_SECTION].map(|section| model.section_pressure(section));
                for (sum, v) in reference.iter_mut().zip([radiated.mouth, radiated.nostrils, model.pt[model.trachea_top], model.pt[model.pharynx_bottom], stored[0], stored[1]]) {
                    *sum += v / tail as f64;
                }
            }
        }
        let h = 1.0 / 48000.0;
        let mut sampled = Sampled::new(network, h);
        sampled.set_lungs(pressure);
        let (n, tail) = ((seconds / h).round() as usize, (last / h).round() as usize);
        let (mut own, mut open, mut most) = ([0.0f64; 4], 0.0f64, 0.0f64);
        for step in 0..n {
            sampled.step(0.0);
            let account = sampled.account();
            open = open.max((account.after - account.before - account.given + account.taken).abs());
            most = most.max(account.after);
            if step >= n - tail {
                let ([mouth, nostrils], (below, above)) = (sampled.radiated(), sampled.beside_glottis());
                for (sum, v) in own.iter_mut().zip([mouth, nostrils, below, above]) {
                    *sum += v / tail as f64;
                }
            }
        }
        assert!(open <= 1e-9 * most, "its account open by {open:.2e} erg with the lungs pressing, of {most:.2e} stored at most");
        for ((what, own), reference) in ["the lips' flow", "the nostrils' flow", "the pressure below the glottis", "the pressure above it"].iter().zip(own).zip(reference) {
            println!("{what}: {own:.6e} a sample at a time, the reference's {reference:.6e}");
            assert!((own - reference).abs() <= 1e-3 * reference.abs(), "{what}: {own:.4e} a sample at a time, the reference's {reference:.4e}");
        }
        let across = reference[2] - reference[3];
        println!("the reference's stored pressures beside the glottis: {:.2e} and {:.2e} of the pressure across it from its corrected ones", (reference[4] - reference[2]) / across, (reference[5] - reference[3]) / across);
        assert!(own[2] > own[3] && own[3] > 0.0 && own[0] > 0.0, "the lungs' pressure presses the air up and out");
    }
}
