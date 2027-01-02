/*
    VocalWind's network in frequency (research/VOCALWIND_BOUNDARY_LAYER.md, "The network in frequency"): the engine's own
    network as `lay` lays it for a still tube -- its elements' masses and compliances, the ducts' loss branches, the walls,
    the sinuses, the glottis as its sections stand, the radiation -- answering a flow put into the pharynx's first node at
    a complex frequency s: with its time derivative as s (Stepping::Continuous), or as the step takes it at the model's own
    rate (Stepping::Stepped: the corrected leapfrog, the centred resistances and the thermal branches' implicit midpoint,
    in z = e^(s dt)), which is the stepped response itself, the step's error and all. On 14 November 2026 we chose to
    solve the engine's own network at each frequency before continuing optimization. This transfer function describes
    small signals. It omits noise and the jet terms (Bernoulli's drops and recoveries), which are quadratic in the flow.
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
use super::{PassiveModel, ATMOSPHERE, D, DIFFUSIVE_A, DIFFUSIVE_A0, DIFFUSIVE_B, DIFFUSIVE_N, FLOWS, LIMIT_SQUARED, LUNGS, NODES, NONE};
use crate::v24::jet::{Blown, HissLaw};
use crate::v24::tds::{ConstrictionGeometry, TubeCoefficients};
use crate::v24::tube;
use std::collections::BTreeMap;
#[cfg(test)]
use std::f64::consts::PI;
use musebots_registry::arithmetic::{FOUR, HALF, PAIR, TWO};

// (The pole finder's secant settings, acoustics/tract.json "poles".)
include!(concat!(env!("OUT_DIR"), "/tract-v24-passive-frequency.rs"));

mod census;
pub use census::Counted;

/// The openings that radiate: the mouth's and the nostrils'.
const OPENINGS: usize = 2;
/// The edges a radiating end's flows are solved on together: its element's and its radiation's inductance.
const END: usize = FLOWS + 1;

/// This network forms the reciprocal before multiplying each complex quotient.
pub type Complex = musebots_registry::complex::Complex<true, true>;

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
pub(super) type Branches = [(f64, f64); DIFFUSIVE_N];

/**
    An edge as laid: its place among the model's flows, the unknowns it joins with B's coefficients, its inertance and
    resistance, and its viscous branches (each a resistance and an inertance in parallel: `viscous_layer`). */
#[derive(Clone, Debug)]
struct Laid {
    flow: usize,
    at: Vec<(usize, f64)>,
    mu: f64,
    r: f64,
    branches: Vec<(f64, f64)>,
}

impl Laid {
    fn impedance(&self, s: Complex) -> Complex {
        let mut z = s * self.mu + Complex::new(self.r, 0.0);
        for &(r, l) in &self.branches {
            let ls = s * l;
            z += ls * r / (ls + Complex::new(r, 0.0));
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
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Share {
    pub(super) c0: f64,
    pub(super) unit: f64,
    pub(super) y: f64,
}

impl Share {
    /**
        Its admittance at s: c_0 in series with g_0 beside the branches g_i -- c_i in series (OpenWInD's, as `lay`
        lays them: g_0 = unit a_0, g_i = unit a_i / b_i, c_i = c_0 a_i). */
    pub(super) fn admittance(&self, s: Complex) -> Complex {
        ((s * self.c0).recip() + self.beside(s).recip()).recip()
    }

    /// Its branches as `lay` lays them: each one's conductance g_i and capacity c_i.
    pub(super) fn branches(&self) -> Branches {
        std::array::from_fn(|i| (self.unit * DIFFUSIVE_A[i] / DIFFUSIVE_B[i], self.c0 * DIFFUSIVE_A[i]))
    }

    /// Its conductance g_0, which stands beside its branches.
    pub(super) fn leak(&self) -> f64 {
        self.unit * DIFFUSIVE_A0
    }

    /// What stands in series with c_0, at s: g_0 beside the branches, each g_i with its c_i in series.
    pub(super) fn beside(&self, s: Complex) -> Complex {
        self.branches().iter().fold(Complex::new(self.leak(), 0.0), |g, &(gi, ci)| g + (Complex::new(1.0 / gi, 0.0) + (s * ci).recip()).recip())
    }
}

/** Invert the diagonal wall impedances plus D r rᵀ. Only the
second term in the rank-one inverse is new. Both the ordinary
response and its derivative need the two cross terms. */
#[derive(Clone, Debug)]
struct ShearDrag {
    pair: [usize; PAIR],
    r: [f64; PAIR],
    damping: f64,
}

impl ShearDrag {
    fn correction(&self, edges: &[Laid], s: Complex, mut put: impl FnMut(&Laid, &Laid, Complex)) {
        let walls = self.pair.map(|i| &edges[i]);
        let d = [0, 1].map(|i| walls[i].impedance(s).recip() * self.r[i]);
        let scale = -(Complex::ONE + (d[0] * self.r[0] + d[1] * self.r[1]) * self.damping).recip() * self.damping;
        for i in 0..PAIR {
            for j in 0..PAIR {
                put(walls[i], walls[j], scale * d[i] * d[j]);
            }
        }
    }
}

/**
    The network a still tube lays, for its response in frequency (PassiveModel::network).

    `mp`: Each unknown's compliance and implicit compliance (`own`), and its thermal shares.

    `edges`: The edges but the radiating ends', and the radiating ends (the mouth's, the nostrils').

    `correction`: The step's correction, row by row: (unknown, coefficient).

    `shared`: The compliance the glottis's two nodes share in the step (`shared`: nothing where its edge is stepped
    explicitly), between the unknowns `below` and `inlet`.

    `bands`: The bands: continuous, unknowns an edge apart share a row; stepped, two edges apart (through the correction).
    And the pharynx's first node's unknown, and the trachea's last node's (below the glottis).

    `first`: Each of the tube's sections' first element, where what strikes in it does (`struck`). */
#[derive(Clone, Debug)]
pub struct Network {
    dt: f64,
    mp: Vec<f64>,
    own: Vec<f64>,
    shares: Vec<Vec<Share>>,
    edges: Vec<Laid>,
    shear_drag: Vec<ShearDrag>,
    covers: Vec<(usize, super::slit::Normal)>,
    ends: [Radiating; OPENINGS],
    correction: Vec<Vec<(usize, f64)>>,
    shared: f64,
    bands: [usize; PAIR],
    inlet: usize,
    below: usize,
    first: Vec<usize>,
}

impl PassiveModel {
    /** Express each supraglottal spring pair in coordinates with
    diagonal compliance D. For K the link stiffness, let
    B = rᵀ D r, α = K/(1 + √(1 + K B)), T = I + α r rᵀ D.
    T D⁻¹ Tᵀ = D⁻¹ + K r rᵀ, so writing physical pressure as T p
    reproduces both stiffnesses and their shear coupling. Transform
    just the incidences of the two private spring nodes before
    ordering the network. All airway pressures remain in their
    original coordinates. */
    fn couple_slit_springs(&self, rows: &mut [Vec<(usize, f64)>]) {
        for v in &self.slits {
            let link = v.shear(self);
            let r = link.r;
            let b = v.margins.iter().zip(r).map(|(m, x)| self.mp[m.spring] * x * x).sum::<f64>();
            let alpha = link.stiffness / (1. + (1. + link.stiffness * b).sqrt());
            for (i, m) in v.margins.iter().enumerate() {
                let row = &mut rows[m.edge];
                row.retain(|&(at, _)| at != m.spring);
                for (j, other) in v.margins.iter().enumerate() {
                    let same = if i == j { 1. } else { 0. };
                    row.push((other.spring, same + alpha * r[i] * r[j] * self.mp[other.spring]));
                }
            }
        }
    }

    /**
        The network the still tube `k` lays, with the glottis's sections as set, for its response in frequency
        (Network::response): laid as a step lays it, the model's motion left as it was. */
    /*
        (the areas its walls' displaced air is counted from kept as its last step left them)

        (the lungs' node is held, the radiating ends hold no air: neither is an unknown)

        each edge's nodes and B's coefficients (`apply_b`), the held left out

        the unknowns, numbered in reverse Cuthill-McKee order on the graph of the nodes the edges join

        each unknown's compliances and thermal shares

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
        let mut rows: Vec<Vec<(usize, f64)>> = (0..self.u.len())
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
                at.retain(|&(node, _)| free[node]);
                at
            })
            .collect();
        self.couple_slit_springs(&mut rows);
        let nodes: Vec<usize> = (0..n_nodes).filter(|&v| free[v]).collect();
        let mut local = vec![NONE; n_nodes];
        for (i, &v) in nodes.iter().enumerate() {
            local[v] = i;
        }
        let mut graph = vec![Vec::new(); nodes.len()];
        for row in &rows {
            for &(a, _) in row {
                for &(b, _) in row {
                    if a != b {
                        graph[local[a]].push(local[b]);
                    }
                }
            }
        }
        for g in graph.iter_mut() {
            g.sort_unstable();
            g.dedup();
        }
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
            let branches = if self.viscous_layer && e < fe { (0..DIFFUSIVE_N).map(|i| (self.branches[e / FLOWS].r[i], self.branches[e / FLOWS].l[i])).collect() } else { Vec::new() };
            Laid { flow: e, at: renumber(&rows[e]), mu: self.mu[e], r: self.r[e], branches }
        };
        let mut edges: Vec<Laid> = (0..self.u.len()).filter(|&e| !self.in_block[e]).map(|e| laid(e)).collect();
        for v in &self.slits {
            for m in &v.margins {
                for edge in edges.iter_mut().filter(|edge| edge.flow / FLOWS == m.element) {
                    edge.r = v.resistance(self, m.element, self.laid_a[m.element], edge.r);
                }
            }
        }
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
        let mut bands = [0, 0];
        for row in &rows {
            for &(a, _) in row {
                for &(b, _) in row {
                    bands[0] = bands[0].max(unknown[a].abs_diff(unknown[b]));
                }
            }
        }
        for a in 0..n {
            for &(b, _) in &correction[a] {
                for &(far, _) in &correction[b] {
                    bands[1] = bands[1].max(a.abs_diff(far));
                }
            }
        }
        let shear_drag = self.slits.iter().filter_map(|v| {
            let link = v.shear(self);
            if link.damping == 0. { return None }
            let pair = v.margins.map(|m| edges.iter().position(|e| e.flow == m.edge).expect("slit wall"));
            let rows = pair.map(|i| &edges[i].at);
            for left in rows {
                for &(a, _) in left {
                    for right in rows {
                        for &(b, _) in right {
                            bands[0] = bands[0].max(a.abs_diff(b));
                            for &(c, _) in &correction[b] { bands[1] = bands[1].max(a.abs_diff(c)); }
                        }
                    }
                }
            }
            Some(ShearDrag { pair, r: link.r, damping: link.damping })
        }).collect();
        let mut covers = Vec::new();
        for v in &self.slits {
            for m in v.margins {
                if let Some(normal) = v.normal(self, m) { covers.push((unknown[m.node], normal)); }
            }
        }
        Network { dt, mp, own, shares, edges, shear_drag, covers, ends, correction, shared, bands, inlet: unknown[self.pharynx_bottom], below: unknown[self.trachea_top], first: self.first_element.clone() }
    }

    /**
        The same with a steady `flow` going through it and out of the lips (cm^3/s). What a jet loses past a widening, and into
        the open air, goes as the flow's square, so that a small change of the flow meets twice that loss over the flow; and
        none of it is given back, since a jet reattaches too late for a hiss's frequencies. */
    // (half of an element's loss on each of its two flows, as `jpos`)
    pub fn network_blown(&mut self, k: &TubeCoefficients, flow: f64) -> Network {
        let mut network = self.network(k);
        let mut lost = vec![0.0; self.jpos.len()];
        self.widenings().for_each(|n| lost[self.joins[n].up.edge / FLOWS] += self.join_c[n]);
        lost[self.radiating[0].0] += self.end_c[0];
        let ends = network.ends.iter_mut().flat_map(|end| &mut end.flows);
        network.edges.iter_mut().chain(ends).filter(|edge| edge.flow < FLOWS * lost.len()).for_each(|edge| edge.r += lost[edge.flow / FLOWS] * flow);
        network
    }

    /// The joins of the pharynx and the mouth that widen toward the lips, as the tube was last laid.
    fn widenings(&self) -> impl Iterator<Item = usize> + '_ {
        let mouth = tube::FIRST_PHARYNX_SECTION..tube::LAST_MOUTH_SECTION;
        (0..self.joins.len()).filter(move |&n| !self.joins[n].branch && mouth.contains(&self.joins[n].up.section) && self.join_faces[n][1] > self.join_faces[n][0])
    }

    /**
        The steady flow (cm^3/s) that a pressure above the folds (dPa) drives through the still tube `k` and out of the lips:
        against its walls' friction, and what its jets lose for good past each widening and into the open air. */
    pub fn steady_flow(&mut self, k: &TubeCoefficients, pressure_dpa: f64) -> f64 {
        self.network(k);
        let [friction, widened] = self.spent(tube::FIRST_PHARYNX_SECTION..tube::LAST_MOUTH_SECTION + 1);
        let lost = self.end_c[0] + widened;
        TWO * pressure_dpa / (friction + (friction * friction + FOUR * lost * pressure_dpa).sqrt())
    }

    /// What is left of that pressure (dPa) as its steady flow comes to one of the tube's sections.
    pub fn left_at(&self, section: usize, pressure_dpa: f64, flow: f64) -> f64 {
        let [friction, widened] = self.spent(tube::FIRST_PHARYNX_SECTION..section);
        pressure_dpa - flow * (friction + flow * widened)
    }

    /// What a steady flow through these sections of the tube last laid loses for good: to their walls' friction, by the flow, and past each widening, by its square.
    fn spent(&self, way: std::ops::Range<usize>) -> [f64; PAIR] {
        let friction = self.elements.iter().enumerate().filter(|(_, el)| way.contains(&el.section)).map(|(e, _)| self.r[FLOWS * e] + self.r[FLOWS * e + 1]).sum();
        [friction, self.widenings().filter(|&n| way.contains(&self.joins[n].up.section)).map(|n| (1.0 - self.join_back[n]) * self.join_c[n]).sum()]
    }
}

impl Network {
    /// Its unknowns (the nodes' pressures, the held left out) and the bands they are solved in, continuous and stepped.
    pub fn size(&self) -> (usize, [usize; PAIR]) {
        (self.mp.len(), self.bands)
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
        what each part sees of s: the edges (the centred step's frequency), the nodes (the leapfrog's), the flow put
        in (its share at the step's start), and the thermal branches' weight

        (a term of row a on node b's corrected pressure: through the correction's row b, where stepped)

        (the compliance the glottis's two nodes share, as the step takes it: on the pressure across the edge) */
    /// Its equations at `s` for its unknowns' pressures, its radiating ends' three edges as solved together there, and the share of a flow put in that they answer.
    fn assembled(&self, s: Complex, stepping: Stepping) -> (Band, [[[Complex; END]; END]; OPENINGS], Complex) {
        let n = self.mp.len();
        let stepped = stepping == Stepping::Stepped;
        let (edge_s, node_s, half, both) = if stepped {
            let x = s * self.dt;
            let c = (x * HALF).cosh();
            ((x * HALF).tanh() * (TWO / self.dt), x.sinh() * (1.0 / self.dt), (Complex::ONE + (-x).exp()) * HALF, c * c)
        } else {
            (s, s, Complex::ONE, Complex::ONE)
        };
        let mut k = Band::new(n, self.bands[stepped as usize]);
        let corrected = |k: &mut Band, a: usize, b: usize, w: Complex| {
            if stepped {
                for &(c, v) in &self.correction[b] {
                    k.add(a, c, w * v);
                }
            } else {
                k.add(a, b, w);
            }
        };
        for &(i, normal) in &self.covers {
            corrected(&mut k, i, i, normal.admittance(edge_s));
        }
        for edge in &self.edges {
            let y = edge.impedance(edge_s).recip();
            for &(a, ca) in &edge.at {
                for &(b, cb) in &edge.at {
                    corrected(&mut k, a, b, y * (ca * cb));
                }
            }
        }
        for drag in &self.shear_drag {
            drag.correction(&self.edges, edge_s, |left, right, y| {
                for &(a, ca) in &left.at {
                    for &(b, cb) in &right.at { corrected(&mut k, a, b, y * (ca * cb)); }
                }
            });
        }
        let inverses = [self.ends[0].inverse(edge_s), self.ends[1].inverse(edge_s)];
        for (end, inverse) in self.ends.iter().zip(&inverses) {
            for i in 0..FLOWS {
                for j in 0..FLOWS {
                    for &(a, ca) in &end.flows[i].at {
                        for &(b, cb) in &end.flows[j].at {
                            corrected(&mut k, a, b, inverse[i][j] * (ca * cb));
                        }
                    }
                }
            }
        }
        for a in 0..n {
            k.add(a, a, node_s * if stepped { self.own[a] } else { self.mp[a] });
            if !self.shares[a].is_empty() {
                let mut phi = Complex::ZERO;
                for share in &self.shares[a] {
                    phi += if stepped { both * (share.admittance(edge_s) - Complex::new(share.y, 0.0)) + half * share.y } else { share.admittance(s) };
                }
                corrected(&mut k, a, a, phi);
            }
        }
        if stepped && self.shared > 0.0 {
            let (a, b) = (self.below, self.inlet);
            let g = node_s * self.shared;
            k.add(a, a, g);
            k.add(b, b, g);
            k.add(a, b, -g);
            k.add(b, a, -g);
        }
        (k, inverses, half)
    }

    /*
        (Its answer to a unit flow put into the unknown `inlet`: the lips' and the nostrils' flows out, and the pressure
        where it was put in.)

        the ends' flows from their elements' drives (B Pt), their three edges together, the flows out from the centred */
    fn answer(&self, s: Complex, stepping: Stepping, inlet: usize) -> Response {
        let n = self.mp.len();
        let stepped = stepping == Stepping::Stepped;
        let (k, inverses, half) = self.assembled(s, stepping);
        let mut rhs = vec![Complex::ZERO; n];
        rhs[inlet] = half;
        let [p] = k.solve([rhs]);
        let corrected_pressure = |a: usize| -> Complex {
            if stepped {
                self.correction[a].iter().fold(Complex::ZERO, |sum, &(c, v)| sum + p[c] * v)
            } else {
                p[a]
            }
        };
        let out = |w: usize| -> Complex {
            let (end, inverse) = (&self.ends[w], &inverses[w]);
            let drive: Vec<Complex> = end.flows.iter().map(|f| f.at.iter().fold(Complex::ZERO, |sum, &(a, ca)| sum + corrected_pressure(a) * ca)).collect();
            let centred = [0, 1].map(|i| -(inverse[i][0] * drive[0] + inverse[i][1] * drive[1]));
            (centred[0] * end.d[0] + centred[1] * end.d[1]) / half
        };
        Response { mouth: out(0), nostrils: out(1), inlet: p[inlet] / half }
    }

    /// What each unknown's pressure sends out of the mouth and the nostrils together at `s`, continuous, by its ends' three edges as solved together (`Radiating::inverse`).
    fn sent(&self, inverses: &[[[Complex; END]; END]; OPENINGS]) -> impl Iterator<Item = (usize, Complex)> + '_ {
        let by_flow = [0, 1].map(|w| std::array::from_fn::<Complex, FLOWS, _>(|j| -(inverses[w][0][j] * self.ends[w].d[0] + inverses[w][1][j] * self.ends[w].d[1])));
        self.ends.iter().zip(by_flow).flat_map(|(end, by)| end.flows.iter().zip(by).flat_map(|(flow, by)| flow.at.iter().map(move |&(a, c)| (a, by * c))))
    }

    /// Its equations at `s`, continuous, between two sets of its unknowns' pressures: x^T K y, and its ends' edges as solved together there.
    fn between(&self, s: Complex, x: &[Complex], y: &[Complex]) -> (Complex, [[[Complex; END]; END]; OPENINGS]) {
        let across = |at: &[(usize, f64)], v: &[Complex]| at.iter().fold(Complex::ZERO, |sum, &(a, c)| sum + v[a] * c);
        let mut sum = self.edges.iter().fold(Complex::ZERO, |sum, edge| sum + edge.impedance(s).recip() * across(&edge.at, x) * across(&edge.at, y));
        for &(i, normal) in &self.covers {
            sum += normal.admittance(s) * x[i] * y[i];
        }
        for drag in &self.shear_drag {
            drag.correction(&self.edges, s, |left, right, yij| sum += yij * across(&left.at, x) * across(&right.at, y));
        }
        let inverses = [self.ends[0].inverse(s), self.ends[1].inverse(s)];
        for (end, inverse) in self.ends.iter().zip(&inverses) {
            let [of_x, of_y] = [x, y].map(|v| std::array::from_fn::<Complex, FLOWS, _>(|i| across(&end.flows[i].at, v)));
            (0..FLOWS * FLOWS).for_each(|k| sum += inverse[k / FLOWS][k % FLOWS] * of_x[k / FLOWS] * of_y[k % FLOWS]);
        }
        for (a, (mp, shares)) in self.mp.iter().zip(&self.shares).enumerate() {
            sum += shares.iter().fold(s * *mp, |sum, share| sum + share.admittance(s)) * x[a] * y[a];
        }
        (sum, inverses)
    }

    /**
        The flow out of the mouth and the nostrils together for a unit flow put into the pharynx's first node at `s`, continuous (as
        `response`), and the same of each of `near`: networks of the same joints that stand little apart from this one, whose answers go from
        this one's to the first order. Its equations are symmetric, so that one more right side, what the ends are sent by each
        pressure, tells what any change of any part does to what is sent: one solve in place of one for each (how a derivative is had
        backwards). */
    pub fn sent_near(&self, near: &[Network], s: Complex) -> (Complex, Vec<Complex>) {
        let (k, inverses, _) = self.assembled(s, Stepping::Continuous);
        let (mut put, mut sent) = (vec![Complex::ZERO; self.mp.len()], vec![Complex::ZERO; self.mp.len()]);
        put[self.inlet] = Complex::ONE;
        self.sent(&inverses).for_each(|(a, by)| sent[a] += by);
        let [pressures, back] = k.solve([put, sent]);
        let out = |by: &Network, inverses: &[[[Complex; END]; END]; OPENINGS]| by.sent(inverses).fold(Complex::ZERO, |sum, (a, by)| sum + pressures[a] * by);
        let own = out(self, &inverses);
        let moved = |by: &Network| {
            let (between, inverses) = by.between(s, &back, &pressures);
            out(by, &inverses) + own - between
        };
        (own, near.iter().map(moved).collect())
    }

    /**
        The flow out of the mouth and the nostrils together (cm^3/s) for a unit pressure (dPa) at `s`, continuous, that a jet's
        turbulence pushes the air by where it strikes: `strikes`, the sections, each with its share (ConstrictionGeometry). */
    pub fn struck(&self, s: Complex, strikes: &[(usize, f64)]) -> Complex {
        let heard = self.pushed(s, strikes.iter().map(|&(section, _)| self.first[section] + 1).max().unwrap_or(0));
        strikes.iter().fold(Complex::ZERO, |sum, &(section, share)| sum + heard[self.first[section]] * share)
    }

    /// What the mouth's jets make come out by their law, a hertz at `hz` (cm^6/s^2), each apart from the others: `jets`, where each strikes and as what it is blown (Still::blown).
    pub fn hissed(&self, jets: &[(ConstrictionGeometry, Blown)], law: &HissLaw, hz: f64) -> f64 {
        jets.iter().map(|(jet, blown)| law.density(blown, hz) * self.struck(Complex::tone(hz), &jet.strikes[..jet.strike_count]).abs().powi(2)).sum()
    }

    /**
        The same for a unit pressure pushing each of the first `elements` elements' flows, half of it on each of an element's
        two (Strike). All of them are found in one solve: the network is its own transpose, so that what a push there gives at
        the openings is what one at the openings gives there. */
    /*
        (the flow out as a sum over the unknowns' pressures: each end's two flows from their elements' drives)

        (an edge's own flow for what the unknowns then hold; an end's, solved with its other edges, and what goes straight
        out of it) */
    fn pushed(&self, s: Complex, elements: usize) -> Vec<Complex> {
        let (k, inverses, _) = self.assembled(s, Stepping::Continuous);
        let mut out = vec![Complex::ZERO; elements];
        let mut leaves = vec![Complex::ZERO; self.mp.len()];
        let weights = [0, 1].map(|w: usize| [0, 1].map(|j: usize| (0..FLOWS).fold(Complex::ZERO, |sum, i| sum + inverses[w][i][j] * self.ends[w].d[i])));
        for (end, weight) in self.ends.iter().zip(&weights) {
            for (flow, w) in end.flows.iter().zip(weight) {
                flow.at.iter().for_each(|&(a, ca)| leaves[a] -= *w * ca);
            }
        }
        let [held] = k.solve([leaves]);
        let drive = |at: &[(usize, f64)]| at.iter().fold(Complex::ZERO, |sum, &(a, ca)| sum + held[a] * ca);
        let mut take = |flow: usize, given: Complex| {
            if let Some(at) = out.get_mut(flow / FLOWS) {
                *at += given * HALF;
            }
        };
        for edge in &self.edges {
            take(edge.flow, edge.impedance(s).recip() * drive(&edge.at));
        }
        for ((end, inverse), weight) in self.ends.iter().zip(&inverses).zip(&weights) {
            let drives = [0, 1].map(|i: usize| drive(&end.flows[i].at));
            for j in 0..FLOWS {
                take(end.flows[j].flow, (0..FLOWS).fold(weight[j], |sum, i| sum + inverse[i][j] * drives[i]));
            }
        }
        out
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
    A banded matrix: each row's entries from `band` before its diagonal to twice `band` after it (room for partial
    pivoting's fill). */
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

    fn add(&mut self, i: usize, j: usize, v: Complex) {
        let x = self.at(i, j);
        self.a[x] += v;
    }

    /**
        x with A x = b, for each of so many right sides: Gaussian elimination with partial pivoting, each column's pivot from
        the band's rows below it, then back substitution. */
    fn solve<const SIDES: usize>(mut self, mut b: [Vec<Complex>; SIDES]) -> [Vec<Complex>; SIDES] {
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
                b.iter_mut().for_each(|b| b.swap(k, p));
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
                b.iter_mut().for_each(|b| { let bk = b[k]; b[i] -= f * bk });
            }
        }
        for b in &mut b {
            for k in (0..n).rev() {
                let end = (k + after).min(n - 1);
                let mut v = b[k];
                for c in k + 1..=end {
                    v -= self.a[self.at(k, c)] * b[c];
                }
                b[k] = v / self.a[self.at(k, k)];
            }
        }
        b
    }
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
pub(super) mod tests {
    use super::*;
    use crate::v24::tds::{TdsModel, MIN_AREA_CM2};
    use crate::v24::tube::{self, Articulator, Tube, NUM_PHARYNX_MOUTH_SECTIONS};

    /// A glottis open as in breathy voice (cm^2), against the shut one's least area.
    pub(in crate::v24::passive) const OPEN_GLOTTIS_CM2: f64 = 0.1;

    /**
        The still tube this module's steps are held on: a vowel's two tubes, narrow behind and wide in front, the
        velum open, the noise silent, the lungs at rest; its ducts' losses by `law`, its glottis's edge stepped as
        `edge` says and `area` (cm^2) open, at the rate its own step needs. -> the model, its tube's coefficients
        and that rate (Hz). */
    pub(in crate::v24::passive) fn still_tube(law: &str, edge: &str, area: f64) -> (PassiveModel, TubeCoefficients, f64) {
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

    /// What each element's push gives at the openings (`struck`) is what the network gives for that push alone, solved straight: in the pharynx, at a narrowing, before the lips, in the lips' own element and in the nose.
    #[test]
    fn a_strike_is_heard_as_the_network_answers_it() {
        let (mut model, k, _) = still_tube("zk", "implicit", OPEN_GLOTTIS_CM2);
        let network = model.network(&k);
        let elements = model.elements.len();
        for hz in [300.0, 2700.0, 7100.0] {
            let s = Complex::tone(hz);
            let heard = network.pushed(s, elements);
            let most = heard.iter().map(|x| x.abs()).fold(0.0, f64::max);
            for element in (0..elements).step_by(7).chain([network.ends[0].flows[0].flow / FLOWS, network.ends[1].flows[0].flow / FLOWS]) {
                let push = |flow: usize| Complex::new(if flow / FLOWS == element { HALF } else { 0.0 }, 0.0);
                let (band, inverses, _) = network.assembled(s, Stepping::Continuous);
                let mut given = vec![Complex::ZERO; network.mp.len()];
                for edge in &network.edges {
                    edge.at.iter().for_each(|&(a, ca)| given[a] += edge.impedance(s).recip() * push(edge.flow) * ca);
                }
                let ends = |of: &dyn Fn(usize, usize) -> Complex| [0, 1].map(|w: usize| [0, 1].map(|i: usize| (0..FLOWS).fold(Complex::ZERO, |sum, j| sum + inverses[w][i][j] * of(w, j))));
                for (end, flows) in network.ends.iter().zip(ends(&|w, j| push(network.ends[w].flows[j].flow))) {
                    end.flows.iter().zip(flows).for_each(|(flow, u)| flow.at.iter().for_each(|&(a, ca)| given[a] += u * ca));
                }
                let [p] = band.solve([given]);
                let left = |w: usize, j: usize| network.ends[w].flows[j].at.iter().fold(push(network.ends[w].flows[j].flow), |sum, &(a, ca)| sum - p[a] * ca);
                let straight = ends(&left).iter().zip(&network.ends).fold(Complex::ZERO, |sum, (u, end)| sum + u[0] * end.d[0] + u[1] * end.d[1]);
                assert!((heard[element] - straight).abs() < 1e-9 * most, "{hz} Hz, element {element}: {:?} for {straight:?}", heard[element]);
            }
        }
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
