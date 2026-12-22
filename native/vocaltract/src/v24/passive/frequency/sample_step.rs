/*
    VocalWind's network stepped a sample at a time (research/VOCALWIND_REDUCTION_PLAN.md, design 1): the reduction's
    step, on the network `PassiveModel::network` extracts for a still tube. With its coefficients held over a step h
    the network is linear, E dx/dt = A x + g -- x its nodes' pressures, its edges' flows, its viscous branches' flows
    and its thermal branches' pressures; g a flow put in and the lungs' held pressure -- and the two-stage Gauss
    method, whose stability function is the (2,2) Pade approximant of the exponential, steps it by one solve at one
    complex frequency:
        w  = (s1 E - A)^-1 (E x + g / s1),   s1 = (3 + i sqrt 3) / h
        x+ = x - (2/h) Re[(6 - 6 sqrt 3 i) w]
    w is the network's own answer at s1 from what it carries: the nodes' system as a response solves it
    (`Network::assembled`), each edge, branch and share adding what it holds to the right side, and each one's own
    answer read back from the nodes'. The step's two stages are the real parts of other weights on the same w, so
    what the resistances take over a step and what the sources give are said exactly, and the method conserves every
    quadratic invariant: the energy stored changes by just that (`Account`).
      Of order four, and stable whatever the step: no shortest element limits it, and a lossless mode turns on the
    unit circle. Its response is the continuous one's at two frequencies (`Network::response_sampled`), by which a
    step is held to the network it steps (the tests). Slow and plain, as stage 1 of the plan is: one banded solve a
    step, and every branch in its turn. */
use super::super::{duct_of, wall_moves, Kind, THERMAL_N};
use super::{pole, Assembled, Complex, Factored, Laid, Network, PassiveModel, Response, Share, Stepping, DIFFUSIVE_N, LUNGS};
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

/**
    Where each part's own values stand among a step's: the nodes' pressures first, an unknown each; then each edge's
    flow with its viscous branches' flows after it, each radiating end's two flows likewise, its radiation's
    inductance's flow, and each share's pressures, c_0's and then its branches'. */
#[derive(Clone, Debug)]
struct Places {
    flows: Vec<usize>,
    ends: [[usize; 2]; 2],
    radiated: [usize; 2],
    charges: Vec<Vec<usize>>,
    all: usize,
}

impl Places {
    fn of(network: &Network) -> Places {
        let mut next = network.mp.len();
        let mut take = |count: usize| {
            let at = next;
            next += count;
            at
        };
        let flows = network.edges.iter().map(|edge| take(1 + edge.branches.len())).collect();
        let ends = [0, 1].map(|e| [0, 1].map(|k| take(1 + network.ends[e].flows[k].branches.len())));
        let radiated = [0, 1].map(|_| take(1));
        let charges = network.shares.iter().map(|shares| shares.iter().map(|_| take(1 + DIFFUSIVE_N)).collect()).collect();
        Places { flows, ends, radiated, charges, all: next }
    }
}

impl Laid {
    /// What its own values store energy by: its inertance, then each branch's.
    fn stores(&self, stored: &mut [f64]) {
        stored[0] = self.mu;
        for (i, &(_, l)) in self.branches.iter().enumerate() {
            stored[1 + i] = l;
        }
    }

    /**
        What it holds, on its own equation's right side at `s`: its flow's momentum, each branch's flow through
        r l / (s l + r), and the lungs' pressure over s (`held`) by B's coefficient on their node. `own`: its
        flow, then its branches'. */
    fn holds(&self, s: Complex, own: &[f64], held: Complex) -> Complex {
        self.branches.iter().zip(&own[1..]).fold(Complex::new(self.mu * own[0], 0.0) - held * self.held, |sum, (&(r, l), &flow)| sum + (s * l + Complex::new(r, 0.0)).recip() * (r * l * flow))
    }

    /// Its own answers at `s` from its flow's: the flow, and each branch's inertance's, (r U + l j) / (s l + r).
    fn answers(&self, s: Complex, flow: Complex, own: &[f64], answers: &mut [Complex]) {
        answers[0] = flow;
        for (i, &(r, l)) in self.branches.iter().enumerate() {
            answers[1 + i] = (flow * r + Complex::new(l * own[1 + i], 0.0)) / (s * l + Complex::new(r, 0.0));
        }
    }

    /// What it takes (erg/s) at the values `v`: its resistance on its flow, each branch's on what passes its inertance by.
    fn takes(&self, v: &[f64]) -> f64 {
        self.branches.iter().zip(&v[1..]).fold(self.r * v[0] * v[0], |sum, (&(r, _), &flow)| sum + r * (v[0] - flow) * (v[0] - flow))
    }
}

impl Share {
    /// What its own values store energy by: c_0, then each branch's c_i.
    fn stores(&self, stored: &mut [f64]) {
        stored[0] = self.c0;
        for (i, &(_, c)) in self.branches().iter().enumerate() {
            stored[1 + i] = c;
        }
    }

    /**
        What it holds, on its node's right side at `s`: its admittance on c_0's pressure over s and on its branches'
        pressures, each through g c / (s c + g), over what stands beside them. `own`: c_0's pressure, then the
        branches'. */
    fn holds(&self, s: Complex, own: &[f64]) -> Complex {
        let branches = self.branches().iter().zip(&own[1..]).fold(Complex::ZERO, |sum, (&(g, c), &v)| sum + (s * c + Complex::new(g, 0.0)).recip() * (g * c * v));
        self.admittance(s) * (Complex::new(own[0], 0.0) / s + branches / self.beside(s))
    }

    /**
        Its own answers at `s` from its node's pressure's: c_0's from the flux it takes, then each branch's from what
        is left across it. */
    fn answers(&self, s: Complex, pressure: Complex, own: &[f64], answers: &mut [Complex]) {
        let flux = self.admittance(s) * pressure - self.holds(s, own);
        answers[0] = (flux + Complex::new(self.c0 * own[0], 0.0)) / (s * self.c0);
        for (i, &(g, c)) in self.branches().iter().enumerate() {
            answers[1 + i] = ((pressure - answers[0]) * g + Complex::new(c * own[1 + i], 0.0)) / (s * c + Complex::new(g, 0.0));
        }
    }

    /// What it takes (erg/s) at its node's pressure and the values `v`: g_0 and each g_i on the pressure across it.
    fn takes(&self, pressure: f64, v: &[f64]) -> f64 {
        let across = pressure - v[0];
        self.branches().iter().zip(&v[1..]).fold(self.leak() * across * across, |sum, (&(g, _), &held)| sum + g * (across - held) * (across - held))
    }
}

impl Network {
    /// The flow into the lungs' held node (cm^3/s) at the values `v`: what they draw is its opposite.
    fn into_lungs(&self, places: &Places, v: &[f64]) -> f64 {
        let ends: f64 = (0..2).map(|e| (0..2).map(|k| self.ends[e].flows[k].held * v[places.ends[e][k]]).sum::<f64>()).sum();
        self.edges.iter().zip(&places.flows).map(|(edge, &at)| edge.held * v[at]).sum::<f64>() + ends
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

/**
    A still network and what it carries from step to step, each `h` seconds long (the module's): the nodes' system
    at the step's frequency, factored once; each edge's admittance there and the radiating ends' matrices inverted;
    its values `x`, the energy each stores by (`stored`), and of its last step the answers `w`, the stages' mean and
    half their difference, what it stored before and what it was given. */
pub struct Sampled {
    network: Network,
    h: f64,
    s: Complex,
    factors: Factored,
    inverses: [[[Complex; 3]; 3]; 2],
    admittances: Vec<Complex>,
    places: Places,
    stored: Vec<f64>,
    x: Vec<f64>,
    w: Vec<Complex>,
    mean: Vec<f64>,
    apart: Vec<f64>,
    before: f64,
    given: f64,
    lungs: f64,
}

impl Sampled {
    /// `network` at rest, to be stepped `h` seconds at a time.
    pub fn new(network: Network, h: f64) -> Sampled {
        let s = POLE * (1.0 / h);
        let Assembled { k, inverses, .. } = network.assembled(s, Stepping::Continuous);
        let places = Places::of(&network);
        let admittances = network.edges.iter().map(|edge| edge.impedance(s).recip()).collect();
        let mut stored = vec![0.0; places.all];
        stored[..network.mp.len()].copy_from_slice(&network.mp);
        for (edge, &at) in network.edges.iter().zip(&places.flows) {
            edge.stores(&mut stored[at..]);
        }
        for e in 0..2 {
            for k in 0..2 {
                network.ends[e].flows[k].stores(&mut stored[places.ends[e][k]..]);
            }
            stored[places.radiated[e]] = network.ends[e].inductance;
        }
        for (shares, at) in network.shares.iter().zip(&places.charges) {
            for (share, &at) in shares.iter().zip(at) {
                share.stores(&mut stored[at..]);
            }
        }
        let all = places.all;
        Sampled { network, h, s, factors: k.factored(), inverses, admittances, places, stored, x: vec![0.0; all], w: vec![Complex::ZERO; all], mean: vec![0.0; all], apart: vec![0.0; all], before: 0.0, given: 0.0, lungs: 0.0 }
    }

    /// The lungs' pressure (dPa), held from the next step on.
    pub fn set_lungs(&mut self, pressure: f64) {
        self.lungs = pressure;
    }

    /// Its values: the nodes' pressures, the flows and what the boundary layers carry.
    pub fn size(&self) -> usize {
        self.places.all
    }

    /// The energy it stores (erg).
    pub fn energy(&self) -> f64 {
        self.stored.iter().zip(&self.x).map(|(c, v)| c * v * v).sum::<f64>() / 2.0
    }

    /**
        One step (the module's), with the flow `inlet` (cm^3/s) put into the pharynx's first node throughout it and
        the lungs' pressure held as set. */
    pub fn step(&mut self, inlet: f64) {
        self.before = self.energy();
        let Sampled { network, h, s, factors, inverses, admittances, places, x, w, mean, apart, given, lungs, .. } = self;
        let (s, n) = (*s, network.mp.len());
        let held = Complex::new(*lungs, 0.0) / s;
        let mut right: Vec<Complex> = (0..n).map(|a| Complex::new(network.mp[a] * x[a], 0.0)).collect();
        right[network.inlet] += Complex::new(inlet, 0.0) / s;
        let sources: Vec<Complex> = network.edges.iter().zip(&places.flows).map(|(edge, &at)| edge.holds(s, &x[at..], held)).collect();
        for ((edge, &source), &y) in network.edges.iter().zip(&sources).zip(admittances.iter()) {
            for &(a, ca) in &edge.at {
                right[a] += source * y * ca;
            }
        }
        let ends: [[Complex; 3]; 2] = [0, 1].map(|e| {
            let end = &network.ends[e];
            [end.flows[0].holds(s, &x[places.ends[e][0]..], held), end.flows[1].holds(s, &x[places.ends[e][1]..], held), Complex::new(end.inductance * x[places.radiated[e]], 0.0)]
        });
        for e in 0..2 {
            for (k, flow) in network.ends[e].flows.iter().enumerate() {
                let through = (0..3).fold(Complex::ZERO, |sum, j| sum + inverses[e][k][j] * ends[e][j]);
                for &(a, ca) in &flow.at {
                    right[a] += through * ca;
                }
            }
        }
        for (a, (shares, at)) in network.shares.iter().zip(&places.charges).enumerate() {
            for (share, &at) in shares.iter().zip(at) {
                right[a] += share.holds(s, &x[at..]);
            }
        }
        let p = factors.solve(right);
        let drive = |flow: &Laid| flow.at.iter().fold(Complex::ZERO, |sum, &(a, ca)| sum + p[a] * ca);
        for (((edge, &at), &source), &y) in network.edges.iter().zip(&places.flows).zip(&sources).zip(admittances.iter()) {
            edge.answers(s, (source - drive(edge)) * y, &x[at..], &mut w[at..]);
        }
        for e in 0..2 {
            let end = &network.ends[e];
            let right = [ends[e][0] - drive(&end.flows[0]), ends[e][1] - drive(&end.flows[1]), ends[e][2]];
            let through = [0, 1, 2].map(|k| (0..3).fold(Complex::ZERO, |sum, j| sum + inverses[e][k][j] * right[j]));
            for k in 0..2 {
                end.flows[k].answers(s, through[k], &x[places.ends[e][k]..], &mut w[places.ends[e][k]..]);
            }
            w[places.radiated[e]] = through[2];
        }
        for (a, (shares, at)) in network.shares.iter().zip(&places.charges).enumerate() {
            for (share, &at) in shares.iter().zip(at) {
                share.answers(s, p[a], &x[at..], &mut w[at..]);
            }
        }
        w[..n].copy_from_slice(&p);
        let by = -2.0 / *h;
        for (((x, w), mean), apart) in x.iter_mut().zip(w.iter()).zip(mean.iter_mut()).zip(apart.iter_mut()) {
            (*mean, *apart) = (by * (MEAN * *w).re, by * (APART * *w).re);
            *x += by * (AFTER * *w).re;
        }
        *given = *h * (inlet * mean[network.inlet] - *lungs * network.into_lungs(places, mean));
    }

    /// The flows out at the lips and at the nostrils as the last step left them (cm^3/s).
    pub fn radiated(&self) -> [f64; 2] {
        [0, 1].map(|e| self.network.ends[e].d[0] * self.x[self.places.ends[e][0]] + self.network.ends[e].d[1] * self.x[self.places.ends[e][1]])
    }

    /// The pressures beside the glottis as the last step left them (dPa): the trachea's last node's, the pharynx's first's.
    pub fn beside_glottis(&self) -> [f64; 2] {
        [self.x[self.network.below], self.x[self.network.inlet]]
    }

    /// The last step's account.
    pub fn account(&self) -> Account {
        Account { before: self.before, after: self.energy(), given: self.given, taken: self.h * (self.takes(&self.mean) + self.takes(&self.apart)) }
    }

    /**
        What its resistances take (erg/s) at the values `v`: each edge's and its branches'; each radiating end's on
        what leaves it beside its inductance; each share's conductances. */
    fn takes(&self, v: &[f64]) -> f64 {
        let (network, places) = (&self.network, &self.places);
        let mut taken: f64 = network.edges.iter().zip(&places.flows).map(|(edge, &at)| edge.takes(&v[at..])).sum();
        for e in 0..2 {
            let (end, [a, b]) = (&network.ends[e], places.ends[e]);
            let out = end.d[0] * v[a] + end.d[1] * v[b] - v[places.radiated[e]];
            taken += end.flows[0].takes(&v[a..]) + end.flows[1].takes(&v[b..]) + end.resistance * out * out;
        }
        for (a, (shares, at)) in network.shares.iter().zip(&places.charges).enumerate() {
            for (share, &at) in shares.iter().zip(at) {
                taken += share.takes(v[a], &v[at..]);
            }
        }
        taken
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
    /// The values a step carries for it: its pressures, flows and layers, and each wall's two.
    pub fn values(&self) -> usize {
        self.pressures + self.flows + self.layers + 2 * self.walls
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
        let viscous = if self.viscous_layer { 2 * DIFFUSIVE_N } else { 0 };
        for (e, el) in self.elements.iter().enumerate() {
            let part = part_of(el.section);
            let thermal = if self.thermal_live() { (0..3).filter(|m| self.ty[3 * e + m] != 0.0).count() * THERMAL_N } else { 0 };
            let fresh = taken(&mut of, &el.nodes, part);
            let count = counted(&mut parts, part);
            (count.elements, count.pressures, count.flows, count.layers) = (count.elements + 1, count.pressures + fresh, count.flows + 2, count.layers + viscous + thermal);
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
                    let (account, [mouth, nostrils], [_, inlet]) = (sampled.account(), sampled.radiated(), sampled.beside_glottis());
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
                let ([mouth, nostrils], [below, above]) = (sampled.radiated(), sampled.beside_glottis());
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
