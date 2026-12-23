/*
    VocalWind's network in frequency (research/VOCALWIND_BOUNDARY_LAYER.md, "The network in frequency"): the engine's own
    network as `lay` lays it for a still tube -- its elements' masses and compliances, the ducts' loss branches, the walls,
    the sinuses, the glottis as its sections stand, the radiation -- answering a flow put into the pharynx's first node at
    a complex frequency s: with its time derivative as s (Stepping::Continuous), or as the step takes it at the model's own
    rate (Stepping::Stepped: the corrected leapfrog, the centred resistances and the thermal branches' implicit midpoint,
    in z = e^(s dt)), which is the stepped response itself, the step's error and all. The owner, 14 November 2026, of its
    design (the engine's own network solved at each frequency, its equations and not a second model's): "Yes, build the
    frequency-domain solver, then continue with the optimization." A small signal's, as a transfer function is: the jets'
    terms (Bernoulli's drops and recoveries), quadratic in the flow, take no part, nor the noise.
      The flows come out edge by edge -- each edge's flow its drive over its impedance, the radiating ends' three edges
    together as `radiate` solves them -- leaving the nodes' pressures P:
        (D sigma + (B^T Z^-1 B + Phi) C) P = (1 + z^-1)/2 Q,
    D each node's implicit compliance (`own`), C the step's correction (I - dt^2/12 D^-1 B^T M_u^-1 B, `correct`), Phi its
    thermal branches' answer and Q the flow put in. Continuous: D = M_p, C = I, (1 + z^-1)/2 = 1, sigma = s, every
    impedance and admittance at s. Stepped: sigma = sinh(s dt)/dt (the leapfrog's), every edge's impedance at
    s~ = (2/dt) tanh(s dt/2) (the centred step's, its branches' too), Phi = cosh^2(s dt/2) sum (Y(s~) - y) + (1 + z^-1)/2
    sum y over the node's thermal shares (y a share's instantaneous answer in its implicit midpoint), and the flows out
    2/(1 + z^-1) times their centred values; and where the glottis's edge is stepped implicitly (`implicit_glottis`, the
    default), D with the compliance its two nodes share between them, D' = D + g (1, -1; -1, 1) on the two (`shared`), in
    the nodes' term and in the correction alike, as the step takes them (`with_shared`). The unknowns numbered in reverse
    Cuthill-McKee order, which bands them; solved by Gaussian elimination with partial pivoting within the band. */
use super::{wall_moves, Kind, PassiveModel, ATMOSPHERE, D, DIFFUSIVE_A, DIFFUSIVE_A0, DIFFUSIVE_B, DIFFUSIVE_N, FLOWS, HALF, LIMIT_SQUARED, LUNGS, NODES, NONE};
use crate::v24::tds::TubeCoefficients;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

// (The pole finder's secant settings, acoustics/tract.json "poles".)
include!(concat!(env!("OUT_DIR"), "/tract-v24-passive-frequency.rs"));

mod sample_step;
mod symmetric;
pub use sample_step::{Account, Counted, Sampled};

/// The openings that radiate: the mouth's and the nostrils'.
const OPENINGS: usize = 2;
/// The edges a radiating end's flows are solved on together: its element's and its radiation's inductance.
const END: usize = FLOWS + 1;

/// The matrices of the radiating ends' edges at one frequency, inverted.
type Ends = [[[Complex; END]; END]; OPENINGS];

/// A complex number: a frequency (rad/s) or a response.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    pub const ZERO: Complex = Complex { re: 0.0, im: 0.0 };
    pub const ONE: Complex = Complex { re: 1.0, im: 0.0 };

    pub const fn new(re: f64, im: f64) -> Complex {
        Complex { re, im }
    }

    /// A steady tone's frequency, j 2 pi f (rad/s), of `hz`.
    pub fn tone(hz: f64) -> Complex {
        Complex::new(0.0, 2.0 * PI * hz)
    }

    /// The pole of a resonance at `hz`, `width_hz` wide: -pi b + j 2 pi f.
    pub fn resonance(hz: f64, width_hz: f64) -> Complex {
        Complex::new(-PI * width_hz, 2.0 * PI * hz)
    }

    /// A pole's frequency and bandwidth (Hz).
    pub fn frequency_and_bandwidth(self) -> (f64, f64) {
        (self.im / (2.0 * PI), -self.re / PI)
    }

    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    pub fn recip(self) -> Complex {
        let d = self.re * self.re + self.im * self.im;
        Complex::new(self.re / d, -self.im / d)
    }

    pub fn exp(self) -> Complex {
        let m = self.re.exp();
        Complex::new(m * self.im.cos(), m * self.im.sin())
    }

    /// Its square root, the one of the right half plane.
    pub fn sqrt(self) -> Complex {
        let m = self.abs();
        Complex::new(((m + self.re) / 2.0).sqrt(), ((m - self.re) / 2.0).sqrt().copysign(self.im))
    }

    fn sinh(self) -> Complex {
        Complex::new(self.re.sinh() * self.im.cos(), self.re.cosh() * self.im.sin())
    }

    fn cosh(self) -> Complex {
        Complex::new(self.re.cosh() * self.im.cos(), self.re.sinh() * self.im.sin())
    }

    fn tanh(self) -> Complex {
        let (a, b) = (self.re + self.re, self.im + self.im);
        let d = a.cosh() + b.cos();
        Complex::new(a.sinh() / d, b.sin() / d)
    }
}

impl Add for Complex {
    type Output = Complex;
    fn add(self, o: Complex) -> Complex {
        Complex::new(self.re + o.re, self.im + o.im)
    }
}

impl Sub for Complex {
    type Output = Complex;
    fn sub(self, o: Complex) -> Complex {
        Complex::new(self.re - o.re, self.im - o.im)
    }
}

impl Mul for Complex {
    type Output = Complex;
    fn mul(self, o: Complex) -> Complex {
        Complex::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}

impl Mul<f64> for Complex {
    type Output = Complex;
    fn mul(self, o: f64) -> Complex {
        Complex::new(self.re * o, self.im * o)
    }
}

impl Div for Complex {
    type Output = Complex;
    fn div(self, o: Complex) -> Complex {
        self * o.recip()
    }
}

impl Neg for Complex {
    type Output = Complex;
    fn neg(self) -> Complex {
        Complex::new(-self.re, -self.im)
    }
}

impl AddAssign for Complex {
    fn add_assign(&mut self, o: Complex) {
        *self = *self + o;
    }
}

impl SubAssign for Complex {
    fn sub_assign(&mut self, o: Complex) {
        *self = *self - o;
    }
}

/// A response with d/dt as s, or the step's own at the model's rate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stepping {
    Continuous,
    Stepped,
}

/**
    The network's answer to a unit flow put into the pharynx's first node (cm^3/s, the glottis shut as its sections
    stand): the lips' and the nostrils' flows out (the volume velocity's transfer, as vocalfork_transfer records the
    lips'), and that node's pressure (dPa: the impedance the glottis sees, dPa s/cm^3; stepped, for the flow put in
    centred on the pressure's instant, where a step's flow is put in over the step: 2/(1 + z^-1) times the pressure the
    step answers it with). */
#[derive(Clone, Copy, Debug)]
pub struct Response {
    pub mouth: Complex,
    pub nostrils: Complex,
    pub inlet: Complex,
}

/// The branches of a boundary layer as laid: each one's conductance or resistance, and what it stores by.
type Branches = [(f64, f64); DIFFUSIVE_N];

/// A compliance one edge alone ends on (`Network::sprung`): B's coefficient on it, and itself.
#[derive(Clone, Copy, Debug)]
struct Spring {
    by: f64,
    c: f64,
}

/**
    An edge as laid: the unknowns it joins with B's coefficients, its inertance and resistance, its viscous branches
    (each a resistance and an inertance in parallel: `viscous_layer`), B's coefficient on the lungs' held node
    (`held`: nought where it does not reach it), which a response leaves at rest and a step takes its pressure by, and
    the compliance it alone ends on where that is no unknown (`spring`). */
#[derive(Clone, Debug)]
struct Laid {
    at: Vec<(usize, f64)>,
    mu: f64,
    r: f64,
    branches: Option<Branches>,
    held: f64,
    spring: Option<Spring>,
}

impl Laid {
    fn impedance(&self, s: Complex) -> Complex {
        let mut z = s * self.mu + Complex::new(self.r, 0.0);
        if let Some(branches) = &self.branches {
            for &(r, l) in branches {
                let ls = s * l;
                z += ls * r / (ls + Complex::new(r, 0.0));
            }
        }
        if let Some(spring) = self.spring {
            z += (s * spring.c).recip() * (spring.by * spring.by);
        }
        z
    }
}

/**
    A radiating end's three edges, solved together (`radiate`): its element's two flows and the radiation's inductance,
    the radiation's resistance R [d; -1][d; -1]^T across them. */
#[derive(Clone, Debug)]
struct Radiating {
    flows: [Laid; FLOWS],
    d: [f64; FLOWS],
    resistance: f64,
    inductance: f64,
}

impl Radiating {
    /// Its three edges' matrix at s, inverted (the first two rows and columns are its element's flows').
    // (by cofactors, the indices taken cyclically: their signs come with them)
    fn inverse(&self, s: Complex) -> [[Complex; END]; END] {
        let d = [self.d[0], self.d[1], -1.0];
        let mut a = [[Complex::ZERO; END]; END];
        for i in 0..END {
            for j in 0..END {
                a[i][j] = Complex::new(self.resistance * d[i] * d[j], 0.0);
            }
        }
        a[0][0] += self.flows[0].impedance(s);
        a[1][1] += self.flows[1].impedance(s);
        a[2][2] += s * self.inductance;
        let cofactor = |i: usize, j: usize| {
            let [(i1, i2), (j1, j2)] = [i, j].map(|k| ((k + 1) % END, (k + FLOWS) % END));
            a[i1][j1] * a[i2][j2] - a[i1][j2] * a[i2][j1]
        };
        let det = (0..END).fold(Complex::ZERO, |sum, j| sum + a[0][j] * cofactor(0, j));
        let mut inverse = [[Complex::ZERO; END]; END];
        for i in 0..END {
            for j in 0..END {
                inverse[i][j] = cofactor(j, i) / det;
            }
        }
        inverse
    }
}

/**
    A node's thermal share as laid (`thermal_layer`): its isothermal excess c_0, its conductances' unit and its implicit
    midpoint's instantaneous answer y. */
#[derive(Clone, Copy, Debug)]
struct Share {
    c0: f64,
    unit: f64,
    y: f64,
}

impl Share {
    /**
        Its admittance at s: c_0 in series with g_0 beside the branches g_i -- c_i in series (OpenWInD's, as `lay`
        lays them: g_0 = unit a_0, g_i = unit a_i / b_i, c_i = c_0 a_i). */
    fn admittance(&self, s: Complex) -> Complex {
        ((s * self.c0).recip() + self.beside(s).recip()).recip()
    }

    /// Its branches as `lay` lays them: each one's conductance g_i and capacity c_i.
    fn branches(&self) -> Branches {
        std::array::from_fn(|i| (self.unit * DIFFUSIVE_A[i] / DIFFUSIVE_B[i], self.c0 * DIFFUSIVE_A[i]))
    }

    /// Its conductance g_0, which stands beside its branches.
    fn leak(&self) -> f64 {
        self.unit * DIFFUSIVE_A0
    }

    /// What stands in series with c_0, at s: g_0 beside the branches, each g_i with its c_i in series.
    fn beside(&self, s: Complex) -> Complex {
        self.branches().iter().fold(Complex::new(self.leak(), 0.0), |g, &(gi, ci)| g + (Complex::new(1.0 / gi, 0.0) + (s * ci).recip()).recip())
    }
}

/**
    What the model's own step takes a network by beside what is laid (Stepping::Stepped).

    `dt`: The step.

    `own`: Each unknown's implicit compliance.

    `correction`: The step's correction, row by row: (unknown, coefficient).

    `shared`: The compliance the glottis's two nodes share in the step (`shared`: nothing where its edge is stepped
    explicitly), between the unknowns `below` and `inlet`.

    `band`: The stepped system's band: unknowns two edges apart share a row, through the correction. */
#[derive(Clone, Debug)]
struct Leapfrog {
    dt: f64,
    own: Vec<f64>,
    correction: Vec<Vec<(usize, f64)>>,
    shared: f64,
    band: usize,
}

/**
    The network a still tube lays, for its response in frequency (PassiveModel::network).

    `mp`: Each unknown's compliance, its thermal shares, and whether what is laid at it moves as the tract speaks
    (`moves`: a moving duct's nodes, its walls' and the glottis's two).

    `edges`: The edges but the radiating ends', and the radiating ends (the mouth's, the nostrils').

    `band`: The continuous system's band: how far apart an edge's unknowns are numbered at most.

    `inlet`, `below`: The pharynx's first node's unknown, and the trachea's last node's (below the glottis).

    `leapfrog`: What the model's own step adds, while the unknowns are that step's (`renumbered`). */
#[derive(Clone, Debug)]
pub struct Network {
    mp: Vec<f64>,
    shares: Vec<Vec<Share>>,
    moves: Vec<bool>,
    edges: Vec<Laid>,
    ends: [Radiating; OPENINGS],
    band: usize,
    inlet: usize,
    below: usize,
    leapfrog: Option<Leapfrog>,
}

impl PassiveModel {
    /**
        The network the still tube `k` lays, with the glottis's sections as set, for its response in frequency
        (Network::response): laid as a step lays it, the model's motion left as it was. */
    /*
        (the areas its walls' displaced air is counted from kept as its last step left them)

        (the lungs' node is held, the radiating ends hold no air: neither is an unknown)

        each edge's nodes and B's coefficients (`apply_b`), the held left out

        the unknowns, numbered in reverse Cuthill-McKee order on the graph of the nodes the edges join

        each unknown's compliances and thermal shares, and whether it moves (a wall as the node it is on)

        the edges, the radiating ends' apart

        the step's correction, every edge in it (`correct`); the glottis's two nodes' rows together where they share
        a compliance, B^T M_u^-1 B's two rows through their implicit compliances with the shared one (`with_shared`)

        (each of the two rows: the inverse's row on the two rows of B^T M_u^-1 B) */
    pub fn network(&mut self, k: &TubeCoefficients) -> Network {
        let (stepped_a, stepped_c, glottis_volume, started) = (self.stepped_a.clone(), self.stepped_c.clone(), self.glottis_volume, self.started);
        self.started = false;
        self.lay(k, None);
        (self.stepped_a, self.stepped_c, self.glottis_volume, self.started) = (stepped_a, stepped_c, glottis_volume, started);
        let dt = self.time_step;
        let n_nodes = self.mp.len();
        let mut free = vec![true; n_nodes];
        free[LUNGS] = false;
        for &(_, end) in &self.radiating {
            free[end] = false;
        }
        let fe = self.fe_edges;
        let (rows, held): (Vec<Vec<(usize, f64)>>, Vec<f64>) = (0..self.u.len())
            .map(|e| {
                let mut at = Vec::with_capacity(NODES);
                if e < fe {
                    let el = self.elements[e / FLOWS];
                    for m in 0..NODES {
                        at.push((el.nodes[m], D[e % FLOWS][m]));
                    }
                } else {
                    let edge = self.edges[e - fe];
                    if edge.to != ATMOSPHERE {
                        at.push((edge.to, 1.0));
                    }
                    at.push((edge.from, -1.0));
                }
                let held = at.iter().find(|&&(node, _)| node == LUNGS).map_or(0.0, |&(_, c)| c);
                at.retain(|&(node, _)| free[node]);
                (at, held)
            })
            .unzip();
        let nodes: Vec<usize> = (0..n_nodes).filter(|&v| free[v]).collect();
        let mut local = vec![NONE; n_nodes];
        for (i, &v) in nodes.iter().enumerate() {
            local[v] = i;
        }
        let graph = joined(nodes.len(), rows.iter().map(|row| row.iter().map(|&(node, _)| local[node]).collect()));
        let mut unknown = vec![NONE; n_nodes];
        for (place, &i) in reverse_cuthill_mckee(&graph).iter().enumerate() {
            unknown[nodes[i]] = place;
        }
        let n = nodes.len();
        let renumber = |row: &[(usize, f64)]| -> Vec<(usize, f64)> { row.iter().map(|&(v, c)| (unknown[v], c)).collect() };
        let (mut mp, mut own) = (vec![0.0; n], vec![0.0; n]);
        for &v in &nodes {
            mp[unknown[v]] = self.mp[v];
            own[unknown[v]] = self.own[v];
        }
        let mut moving = vec![false; n_nodes];
        for el in self.elements.iter().filter(|el| wall_moves(el.section)) {
            el.nodes.iter().for_each(|&node| moving[node] = true);
        }
        for edge in self.edges.iter().filter(|edge| edge.kind == Kind::Glottis) {
            (moving[edge.from], moving[edge.to]) = (true, true);
        }
        for edge in self.edges.iter().filter(|edge| edge.kind == Kind::Wall && edge.to != ATMOSPHERE) {
            moving[edge.to] = moving[edge.from];
        }
        let mut moves = vec![false; n];
        for &v in &nodes {
            moves[unknown[v]] = moving[v];
        }
        let mut shares = vec![Vec::new(); n];
        if self.thermal_live() {
            for (e, el) in self.elements.iter().enumerate() {
                for m in 0..NODES {
                    let share = NODES * e + m;
                    if self.ty[share] != 0.0 {
                        shares[unknown[el.nodes[m]]].push(Share { c0: self.tc0[share], unit: self.tunit[share], y: self.ty[share] });
                    }
                }
            }
        }
        let laid = |e: usize| -> Laid {
            let branches = (self.viscous_layer && e < fe).then(|| std::array::from_fn(|i| (self.branches[e / FLOWS].r[i], self.branches[e / FLOWS].l[i])));
            Laid { at: renumber(&rows[e]), mu: self.mu[e], r: self.r[e], branches, held: held[e], spring: None }
        };
        let edges = (0..self.u.len()).filter(|&e| !self.in_block[e]).map(|e| laid(e)).collect();
        let ends = [0, 1].map(|w| {
            let (el, _) = self.radiating[w];
            Radiating { flows: std::array::from_fn(|k| laid(FLOWS * el + k)), d: D.map(|at| at[NODES - 1]), resistance: self.resistance[w], inductance: self.mu[self.radiation[w]] }
        });
        let (shared, pair) = (self.shared, [unknown[self.trachea_top], unknown[self.pharynx_bottom]]);
        let mut c: Vec<BTreeMap<usize, f64>> = (0..n).map(|a| BTreeMap::from([(a, 1.0)])).collect();
        let mut together = [BTreeMap::<usize, f64>::new(), BTreeMap::new()];
        for (e, row) in rows.iter().enumerate() {
            for &(va, ca) in row {
                let a = unknown[va];
                for &(vb, cb) in row {
                    match pair.iter().position(|&x| x == a).filter(|_| shared > 0.0) {
                        Some(side) => *together[side].entry(unknown[vb]).or_insert(0.0) += ca * cb / self.mu[e],
                        None => *c[a].entry(unknown[vb]).or_insert(0.0) -= dt * dt / LIMIT_SQUARED * ca * cb / (self.mu[e] * own[a]),
                    }
                }
            }
        }
        if shared > 0.0 {
            let (da, db) = (own[pair[0]], own[pair[1]]);
            let det = da * db + shared * (da + db);
            for (side, weights) in [[(db + shared) / det, shared / det], [shared / det, (da + shared) / det]].iter().enumerate() {
                for (from, w) in together.iter().zip(weights) {
                    for (&b, &v) in from {
                        *c[pair[side]].entry(b).or_insert(0.0) -= dt * dt / LIMIT_SQUARED * w * v;
                    }
                }
            }
        }
        let correction: Vec<Vec<(usize, f64)>> = c.into_iter().map(|m| m.into_iter().collect()).collect();
        let mut band = 0;
        for a in 0..n {
            for &(b, _) in &correction[a] {
                for &(far, _) in &correction[b] {
                    band = band.max(a.abs_diff(far));
                }
            }
        }
        let leapfrog = Some(Leapfrog { dt, own, correction, shared, band });
        Network { mp, shares, moves, edges, ends, band: 0, inlet: unknown[self.pharynx_bottom], below: unknown[self.trachea_top], leapfrog }.banded()
    }
}

impl Network {
    /// Its flows as laid but the radiations' inductances': the edges', then each radiating end's element's two.
    fn flows(&self) -> impl Iterator<Item = &Laid> {
        self.edges.iter().chain(self.ends.iter().flat_map(|end| &end.flows))
    }

    /// Which unknowns its edges join each to.
    fn graph(&self) -> Vec<Vec<usize>> {
        joined(self.mp.len(), self.flows().map(|flow| flow.at.iter().map(|&(a, _)| a).collect()))
    }

    /**
        Itself with the unknowns of `order` alone, numbered in it: the model's step is by its own unknowns, so its
        answers are then the continuous ones only. */
    fn renumbered(mut self, order: &[usize]) -> Network {
        let mut place = vec![NONE; self.mp.len()];
        for (i, &v) in order.iter().enumerate() {
            place[v] = i;
        }
        for flow in self.edges.iter_mut().chain(self.ends.iter_mut().flat_map(|end| &mut end.flows)) {
            flow.at.iter_mut().for_each(|(v, _)| *v = place[*v]);
        }
        self.mp = order.iter().map(|&v| self.mp[v]).collect();
        self.moves = order.iter().map(|&v| self.moves[v]).collect();
        self.shares = order.iter().map(|&v| std::mem::take(&mut self.shares[v])).collect();
        (self.inlet, self.below) = (place[self.inlet], place[self.below]);
        self.leapfrog = None;
        self.banded()
    }

    /**
        Itself with each unknown that one edge alone is on, and that holds nothing but its compliance, taken into that
        edge, which then ends on a spring of its own (`Laid::spring`): a wall. Its answers are the same, and the edges
        so ended are its last. */
    fn sprung(mut self) -> Network {
        let mut on = vec![0; self.mp.len()];
        for &(a, _) in self.flows().flat_map(|flow| &flow.at) {
            on[a] += 1;
        }
        let bare = |a: usize| on[a] == 1 && self.shares[a].is_empty() && a != self.inlet && a != self.below;
        let mut left = vec![true; on.len()];
        for edge in self.edges.iter_mut().filter(|edge| edge.at.len() > 1) {
            if let Some(i) = edge.at.iter().position(|&(a, _)| bare(a)) {
                let (a, by) = edge.at.remove(i);
                edge.spring = Some(Spring { by, c: self.mp[a] });
                left[a] = false;
            }
        }
        self.edges.sort_by_key(|edge| edge.spring.is_some());
        let left: Vec<usize> = (0..left.len()).filter(|&a| left[a]).collect();
        self.renumbered(&left)
    }

    /// What the model's own step adds, where an answer is asked as it steps.
    fn leapfrog(&self, stepping: Stepping) -> Option<&Leapfrog> {
        (stepping == Stepping::Stepped).then(|| self.leapfrog.as_ref().expect("a network whose unknowns are its model's step's"))
    }

    /// Itself, its continuous band as its unknowns are numbered.
    fn banded(mut self) -> Network {
        let apart = |flow: &Laid| flow.at.iter().flat_map(|&(a, _)| flow.at.iter().map(move |&(b, _)| a.abs_diff(b))).max();
        self.band = self.flows().filter_map(apart).max().unwrap_or(0);
        self
    }

    /// Its unknowns (the nodes' pressures, the held left out) and the bands they are solved in, continuous and stepped.
    pub fn size(&self) -> (usize, (usize, usize)) {
        (self.mp.len(), (self.band, self.leapfrog(Stepping::Stepped).map_or(0, |step| step.band)))
    }

    /// Its response at the complex frequency `s` (rad/s; Complex::tone for a steady tone).
    pub fn response(&self, s: Complex, stepping: Stepping) -> Response {
        self.answer(s, stepping, self.inlet)
    }

    /**
        The impedance the glottis sees below it at `s` (dPa s/cm^3, continuous): the trachea's last node's pressure for a
        unit flow put in there, the glottis shut as its sections stand -- the subglottal system's input impedance, whose
        poles are its resonances (those people's were measured as: S. M. Lulich, A. Alwan, H. Arsikere, J. R. Morton & M.
        S. Sommers 2011, "Resonances and wave propagation velocity in the subglottal airways", JASA 130(4), 2108-2115,
        doi:10.1121/1.3632091). */
    pub fn below(&self, s: Complex) -> Complex {
        self.answer(s, Stepping::Continuous, self.below).inlet
    }

    /*
        (Its answer to a unit flow put into the unknown `inlet`: the lips' and the nostrils' flows out, and the pressure
        where it was put in.)

        what each part sees of s: the edges (the centred step's frequency), the nodes (the leapfrog's), the flow put
        in (its share at the step's start), and the thermal branches' weight

        (a term of row a on node b's corrected pressure: through the correction's row b, where stepped)

        (the compliance the glottis's two nodes share, as the step takes it: on the pressure across the edge)

        the ends' flows from their elements' drives (B Pt), their three edges together, the flows out from the centred */
    fn answer(&self, s: Complex, stepping: Stepping, inlet: usize) -> Response {
        let n = self.mp.len();
        let step = self.leapfrog(stepping);
        let mut k = Band::new(n, step.map_or(self.band, |step| step.band));
        let Assembled { inverses, half } = self.assemble(s, stepping, &mut k);
        let mut rhs = vec![Complex::ZERO; n];
        rhs[inlet] = half;
        let p = k.solve(rhs);
        let corrected_pressure = |a: usize| step.map_or(p[a], |step| step.correction[a].iter().fold(Complex::ZERO, |sum, &(c, v)| sum + p[c] * v));
        let out = |w: usize| -> Complex {
            let (end, inverse) = (&self.ends[w], &inverses[w]);
            let drive: Vec<Complex> = end.flows.iter().map(|f| f.at.iter().fold(Complex::ZERO, |sum, &(a, ca)| sum + corrected_pressure(a) * ca)).collect();
            let centred = [0, 1].map(|i| -(inverse[i][0] * drive[0] + inverse[i][1] * drive[1]));
            (centred[0] * end.d[0] + centred[1] * end.d[1]) / half
        };
        Response { mouth: out(0), nostrils: out(1), inlet: p[inlet] / half }
    }

    /**
        The nodes' system at `s` (the module's (D sigma + (B^T Z^-1 B + Phi) C), continuous or stepped) laid in `k`:
        what `answer` solves, and what a step a sample long solves at its own frequency (frequency/sample_step.rs). */
    fn assemble<M: Entries>(&self, s: Complex, stepping: Stepping, k: &mut M) -> Assembled {
        let step = self.leapfrog(stepping);
        let (edge_s, node_s, half, both) = match step {
            Some(step) => {
                let x = s * step.dt;
                let c = (x * HALF).cosh();
                ((x * HALF).tanh() * (1.0 / (HALF * step.dt)), x.sinh() * (1.0 / step.dt), (Complex::ONE + (-x).exp()) * HALF, c * c)
            }
            None => (s, s, Complex::ONE, Complex::ONE),
        };
        let corrected = |k: &mut M, a: usize, b: usize, w: Complex| match step {
            Some(step) => step.correction[b].iter().for_each(|&(c, v)| k.add(a, c, w * v)),
            None => k.add(a, b, w),
        };
        for edge in &self.edges {
            let y = edge.impedance(edge_s).recip();
            for &(a, ca) in &edge.at {
                for &(b, cb) in &edge.at {
                    corrected(k, a, b, y * (ca * cb));
                }
            }
        }
        let inverses = [self.ends[0].inverse(edge_s), self.ends[1].inverse(edge_s)];
        for (end, inverse) in self.ends.iter().zip(&inverses) {
            for i in 0..FLOWS {
                for j in 0..FLOWS {
                    for &(a, ca) in &end.flows[i].at {
                        for &(b, cb) in &end.flows[j].at {
                            corrected(k, a, b, inverse[i][j] * (ca * cb));
                        }
                    }
                }
            }
        }
        for (a, &mp) in self.mp.iter().enumerate() {
            k.add(a, a, node_s * step.map_or(mp, |step| step.own[a]));
            if !self.shares[a].is_empty() {
                let mut phi = Complex::ZERO;
                for share in &self.shares[a] {
                    phi += if step.is_some() { both * (share.admittance(edge_s) - Complex::new(share.y, 0.0)) + half * share.y } else { share.admittance(s) };
                }
                corrected(k, a, a, phi);
            }
        }
        if let Some(step) = step.filter(|step| step.shared > 0.0) {
            let (a, b) = (self.below, self.inlet);
            let g = node_s * step.shared;
            k.add(a, a, g);
            k.add(b, b, g);
            k.add(a, b, -g);
            k.add(b, a, -g);
        }
        Assembled { inverses, half }
    }

    /**
        A resonance of the lips' transfer near `guess` (a pole: Complex::resonance(f, b) for one at f Hz, b Hz wide), by
        the secant method on the transfer's reciprocal, analytic and nought at the pole. None where it does not settle in
        40 steps. */
    pub fn resonance(&self, guess: Complex, stepping: Stepping) -> Option<Complex> {
        pole(|s| self.response(s, stepping).mouth.recip(), guess)
    }

    /// A resonance of the subglottal system near `guess`, as `resonance` finds the lips' (`below`'s pole).
    pub fn resonance_below(&self, guess: Complex) -> Option<Complex> {
        pole(|s| self.below(s).recip(), guess)
    }
}

/*
    (A pole near `guess` of what `f` is the reciprocal of -- a root of `f` -- by the secant method: None where it does not
    settle in SECANT_STEPS steps.) */
pub(crate) fn pole(f: impl Fn(Complex) -> Complex, guess: Complex) -> Option<Complex> {
    let (mut s0, mut s1) = (guess, guess + Complex::new(SECANT_START[0], SECANT_START[1]) * guess.abs());
    let (mut f0, mut f1) = (f(s0), f(s1));
    for _ in 0..SECANT_STEPS {
        let step = f1 * (s1 - s0) / (f1 - f0);
        let s2 = s1 - step;
        if !(s2.re.is_finite() && s2.im.is_finite()) {
            return None;
        }
        if step.abs() <= SECANT_SETTLED * s2.abs() {
            return Some(s2);
        }
        (s0, f0, s1) = (s1, f1, s2);
        f1 = f(s1);
    }
    None
}

/**
    What the nodes' system was laid with at one frequency (`Network::assemble`): the radiating ends' edges' matrices
    inverted there, and what a flow put in is weighed by ((1 + z^-1)/2 stepped, one continuous). */
struct Assembled {
    inverses: Ends,
    half: Complex,
}

/// A matrix a system's terms are added into (`Network::assemble`).
trait Entries {
    /// `v` added at row `i`, column `j`.
    fn add(&mut self, i: usize, j: usize, v: Complex);
}

/**
    A banded matrix, for a system of any symmetry at any frequency: each row's entries from `band` before its diagonal
    to twice `band` after it (room for partial pivoting's fill). */
struct Band {
    n: usize,
    band: usize,
    after: usize,
    width: usize,
    a: Vec<Complex>,
}

impl Band {
    fn new(n: usize, band: usize) -> Band {
        let after = band + band;
        let width = band + 1 + after;
        Band { n, band, after, width, a: vec![Complex::ZERO; n * width] }
    }

    #[inline]
    fn at(&self, i: usize, j: usize) -> usize {
        i * self.width + j + self.band - i
    }

    /**
        x with A x = b: Gaussian elimination with partial pivoting, each column's pivot from the band's rows below it,
        then back substitution. */
    fn solve(mut self, mut b: Vec<Complex>) -> Vec<Complex> {
        let (n, band, after) = (self.n, self.band, self.after);
        for k in 0..n {
            let (last, end) = ((k + band).min(n - 1), (k + after).min(n - 1));
            let mut p = k;
            for i in k + 1..=last {
                if self.a[self.at(i, k)].abs() > self.a[self.at(p, k)].abs() {
                    p = i;
                }
            }
            if p != k {
                for c in k..=end {
                    let (x, y) = (self.at(k, c), self.at(p, c));
                    self.a.swap(x, y);
                }
                b.swap(k, p);
            }
            let pivot = self.a[self.at(k, k)];
            for i in k + 1..=last {
                let f = self.a[self.at(i, k)] / pivot;
                if f == Complex::ZERO {
                    continue;
                }
                for c in k + 1..=end {
                    let (v, x) = (self.a[self.at(k, c)], self.at(i, c));
                    self.a[x] -= f * v;
                }
                let bk = b[k];
                b[i] -= f * bk;
            }
        }
        for k in (0..n).rev() {
            let end = (k + after).min(n - 1);
            let mut v = b[k];
            for c in k + 1..=end {
                v -= self.a[self.at(k, c)] * b[c];
            }
            b[k] = v / self.a[self.at(k, k)];
        }
        b
    }
}

impl Entries for Band {
    fn add(&mut self, i: usize, j: usize, v: Complex) {
        let x = self.at(i, j);
        self.a[x] += v;
    }
}

/// The graph of `n` vertices in which each of `cliques` joins its own to one another: each one's neighbours, ascending.
fn joined(n: usize, cliques: impl Iterator<Item = Vec<usize>>) -> Vec<Vec<usize>> {
    let mut graph = vec![Vec::new(); n];
    for clique in cliques {
        for &a in &clique {
            graph[a].extend(clique.iter().copied().filter(|&b| b != a));
        }
    }
    for near in graph.iter_mut() {
        near.sort_unstable();
        near.dedup();
    }
    graph
}

/**
    The reverse Cuthill-McKee order of a graph's vertices: each component breadth first from a far vertex of least
    degree, neighbours by degree, the whole reversed -- which keeps neighbours near each other in it. */
// (a far vertex: of the last level reached from the least connected vertex left, the least connected)
fn reverse_cuthill_mckee(graph: &[Vec<usize>]) -> Vec<usize> {
    let n = graph.len();
    let mut placed = vec![false; n];
    let mut order = Vec::with_capacity(n);
    while order.len() < n {
        let first = (0..n).filter(|&v| !placed[v]).min_by_key(|&v| graph[v].len()).unwrap();
        let mut level = vec![usize::MAX; n];
        level[first] = 0;
        let mut reached = vec![first];
        let mut head = 0;
        while head < reached.len() {
            let v = reached[head];
            head += 1;
            for &u in &graph[v] {
                if !placed[u] && level[u] == usize::MAX {
                    level[u] = level[v] + 1;
                    reached.push(u);
                }
            }
        }
        let deepest = level[*reached.last().unwrap()];
        let start = reached.iter().copied().filter(|&v| level[v] == deepest).min_by_key(|&v| graph[v].len()).unwrap();
        let mut head = order.len();
        placed[start] = true;
        order.push(start);
        while head < order.len() {
            let v = order[head];
            head += 1;
            let mut next: Vec<usize> = graph[v].iter().copied().filter(|&u| !placed[u]).collect();
            next.sort_by_key(|&u| (graph[u].len(), u));
            for u in next {
                placed[u] = true;
                order.push(u);
            }
        }
    }
    order.reverse();
    order
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::tds::{TdsModel, MIN_AREA_CM2};
    use crate::v24::tube::{self, Articulator, Tube, NUM_PHARYNX_MOUTH_SECTIONS};

    /// A glottis open as in breathy voice (cm^2), against the shut one's least area.
    pub(super) const OPEN_GLOTTIS_CM2: f64 = 0.1;

    /**
        The still tube this module's steps are held on: a vowel's two tubes, narrow behind and wide in front, the
        velum open, the noise silent, the lungs at rest; its ducts' losses by `law`, its glottis's edge stepped as
        `edge` says and `area` (cm^2) open, at the rate its own step needs. -> the model, its tube's coefficients
        and that rate (Hz). */
    pub(super) fn still_tube(law: &str, edge: &str, area: f64) -> (PassiveModel, TubeCoefficients, f64) {
        let mut template = Tube::new();
        let n = NUM_PHARYNX_MOUTH_SECTIONS;
        let areas: Vec<f64> = (0..n).map(|i| if i < n / 2 { 1.0 } else { 6.0 }).collect();
        template.set_pharynx_mouth_sections(&[16.0 / n as f64; NUM_PHARYNX_MOUTH_SECTIONS], &areas, &[Articulator::Other; NUM_PHARYNX_MOUTH_SECTIONS]);
        template.set_aux_params(0.3, 15.0, 0.0);
        let mut options = TdsModel::new().options;
        options.generate_noise_sources = false;
        let mut tds = TdsModel::new();
        tds.options = options;
        tds.set_tube(&template, false);
        let mut k = TubeCoefficients::default();
        tds.tube_coefficients(&mut k);
        let glottis = [0.3, 0.3];
        let mut model = PassiveModel::new(&template, options);
        model.take_switches(&[format!("losses={law}"), format!("glottisedge={edge}")]);
        let rate = 48000.0 * model.steps_needed(&k, &glottis) as f64;
        model.set_rate(rate);
        model.set_glottis_sections(&glottis, &[area; 2]);
        model.set_pressure_source(0.0, 0);
        (model, k, rate)
    }

    /**
        The stepped response is the step's own: a still tube -- a vowel's two tubes, narrow behind and wide in front,
        the velum open -- stepped from a small volume put into the pharynx's first node, the glottis shut as
        vocalfork_transfer shuts it; the lips' and the nostrils' flows' and that node's pressure's z-transforms taken
        where they are damped enough that their sums have ended, against Network::response, with each law of the ducts'
        losses (the fitted law, Zwikker and Kosten's with its thermal branches, 2.4's): within 1e-10 of the response's
        largest (2e-12 when written, 674 unknowns, 4800 steps). The volume a picolitre, so that the jets' terms,
        quadratic in the flow, are some 1e-12 of the response. And the continuous response is the limit the stepped one
        tends to as the step shrinks (halving it brought the lips' 4.2 times nearer at 1 kHz, the pressure 5 times).
        The glottis's edge stepped implicitly, as it is unless asked otherwise, and explicitly; and with the glottis
        open (OPEN_GLOTTIS_CM2), where the compliance its two nodes share is a thousand times what it is shut and the
        trachea answers through it: 2.7e-12 at most in the seven (21 November 2026; before the response took that
        compliance, the edge implicit and the glottis shut, 3e-6). */
    /*
        (the lips' and the nostrils' flows after each step, and the node's pressure, a unit volume's)

        (damped so that e^-30 of the sums' start is left at their end)

        (the node's pressure as a step leaves it is the next step's, z times the step's own; the response's
        pressure the step's own over (1 + z^-1)/2)

        the continuous response the stepped one's limit */
    #[test]
    fn the_stepped_response_is_the_steps_own() {
        for (law, edge, area) in [
            ("fitted", "implicit", MIN_AREA_CM2),
            ("zk", "implicit", MIN_AREA_CM2),
            ("2.4", "implicit", MIN_AREA_CM2),
            ("fitted", "explicit", MIN_AREA_CM2),
            ("fitted", "implicit", OPEN_GLOTTIS_CM2),
            ("zk", "implicit", OPEN_GLOTTIS_CM2),
            ("fitted", "explicit", OPEN_GLOTTIS_CM2),
        ] {
            let losses = format!("{law}, the glottis's edge {edge}, its area {area} cm^2");
            let (mut model, k, rate) = still_tube(law, edge, area);
            let (volume, n) = (1e-12, (0.02 * rate) as usize);
            let out: Vec<[f64; 3]> = (0..n)
                .map(|s| {
                    model.injected = if s == 0 { volume * rate } else { 0.0 };
                    let radiated = model.proceed_time_step_with(&k);
                    [radiated.mouth / volume, radiated.nostrils / volume, model.section_pressure(tube::UPPER_GLOTTIS_SECTION) / volume]
                })
                .collect();
            let network = model.network(&k);
            let damping = 30.0 / (n as f64 / rate);
            let (mut worst, mut largest) = ([0.0f64; 3], [0.0f64; 3]);
            for hz in [300.0, 900.0, 2100.0, 4000.0, 7500.0, 12000.0] {
                let s = Complex::new(damping, 2.0 * PI * hz);
                let back = (-(s * model.time_step)).exp();
                let (mut sums, mut power) = ([Complex::ZERO; 3], Complex::ONE);
                for x in &out {
                    for j in 0..3 {
                        sums[j] += power * x[j];
                    }
                    power = power * back;
                }
                let response = network.response(s, Stepping::Stepped);
                let half = (Complex::ONE + back) * 0.5;
                let own = [sums[0] * model.time_step, sums[1] * model.time_step, sums[2] * back * model.time_step];
                let solved = [response.mouth, response.nostrils, response.inlet * half];
                for j in 0..3 {
                    worst[j] = worst[j].max((own[j] - solved[j]).abs());
                    largest[j] = largest[j].max(solved[j].abs());
                }
            }
            for (j, what) in ["the lips' flow", "the nostrils' flow", "the pressure"].iter().enumerate() {
                println!("losses={losses}: {what}'s stepped response {:.1e} of its largest from the step's own", worst[j] / largest[j]);
                assert!(worst[j] <= 1e-10 * largest[j], "losses={losses}: {what}'s stepped response {:.2e} from the step's own, of {:.2e}", worst[j], largest[j]);
            }
            let s = Complex::tone(1000.0);
            let continuous = network.response(s, Stepping::Continuous);
            let stepped = network.response(s, Stepping::Stepped);
            let coarse = [(stepped.mouth - continuous.mouth).abs(), (stepped.inlet - continuous.inlet).abs()];
            model.set_rate(2.0 * rate);
            let halved = model.network(&k).response(s, Stepping::Stepped);
            let fine = [(halved.mouth - continuous.mouth).abs(), (halved.inlet - continuous.inlet).abs()];
            for j in 0..2 {
                assert!(fine[j] < coarse[j] / 3.0, "losses={losses}: halving the step took the stepped response from {:.2e} to {:.2e} of the continuous", coarse[j], fine[j]);
            }
        }
    }
}
