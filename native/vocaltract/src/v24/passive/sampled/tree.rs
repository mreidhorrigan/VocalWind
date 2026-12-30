/*
    The network without the glottis's edge: the two trees it is, solved at the pole and stepped (research/
    VOCALWIND_REDUCTION_PLAN.md, designs 5 and 10). A duct is a run of elements end to end, its root the node it is
    reached by from the glottis; the trachea and the pharynx with the mouth hang from the glottis's two nodes, the
    fossa and the nose from nodes of the pharynx, and the sinuses' cavities from the nose by their necks.
      A step is five passes, each through the arrays it reads in their own order. What each element and each node holds
    is put together (`hold`); every duct is taken into its root, from its far end (`gather`); once the pressures of
    the glottis's two nodes are found every answer follows from them outward (`complete`); what the resistances took is
    read where an account is kept (`taken`); and every value goes on to the step's end (`advance`). What a pass is
    worked out with stands from one laying of the tract to the next (`lay`), but for the losses of the jets and the
    strikes, which are each step's own, and for how wide each passage stands: its flows' inertance, its layers' sizes and
    its nodes' compliances go on from step to step (`answer`).
      An element's flows are taken as their mean m and half their difference d, which its two flow nodes hold apart:
    m is driven by its ends' pressures' difference, and d by its middle node's against its ends' (`D`). Its layer's
    branches are the same for both flows, so theirs are taken so too. Everything that resists a flow is taken over the
    flow's inertance, and what its layer's branches hold as momenta, as it holds its own: then a passage that widens
    with its air at the speed it had changes nothing it holds, and all it answers by its inertance alone. */
mod throat;
use throat::{Coupled, Throat};
use super::arithmetic::*;
use super::*;
use musebots_registry::arithmetic::{PAIR, QUADRUPLE, TRIPLE, TWO};

/// A thermal share's branches as they answer apart (`relaxations`).
const WARMED_N: usize = DIFFUSIVE_N + 1;
/**
    How an element stands at a step (`Tree::stands`): one over its flows' inertance (`LIGHT`); what their layer stores by and
    what resists a steady flow, over that inertance (`STORES`, `RESISTS`); and its thermal shares' isothermal excess (`SHARED`). */
pub(super) const STANDS: usize = 4;
const LIGHT: usize = 0;
const STORES: usize = 1;
const RESISTS: usize = 2;
const SHARED: usize = 3;

/**
    A boundary layer's N branches at the pole, each of a resistance or a conductance a that stores by e: what each
    one's value puts on what drives it, a e / (s e + a) (`holds`, real and imaginary), and how its value is read after
    a step: `kept` of itself, and `by` its drive's answer's real part and its imaginary. */
#[derive(Clone, Copy, Debug)]
pub(super) struct Layer<const N: usize> {
    holds: [Two; N],
    kept: [f64; N],
    by: [Two; N],
}

impl<const N: usize> Layer<N> {
    const NONE: Layer<N> = Layer { holds: [[0.0; 2]; N], kept: [1.0; N], by: [[0.0; 2]; N] };

    fn lay(&mut self, a: &[f64; N], e: &[f64; N], s: Complex, read: Reading) {
        for i in 0..N {
            let rate = a[i] / e[i];
            let re = s.re + rate;
            let over = 1.0 / (re * re + s.im * s.im);
            let answer = [re * over, -s.im * over];
            let gains = [read.gains[0] * answer[0] + read.gains[1] * answer[1], read.gains[1] * answer[0] - read.gains[0] * answer[1]];
            self.holds[i] = [a[i] * answer[0], a[i] * answer[1]];
            self.kept[i] = 1.0 + gains[0];
            self.by[i] = [rate * gains[0], rate * gains[1]];
        }
    }

    /// What its branches' answers with nothing held put together, over s: their impedance's, or their admittance's.
    fn whole(&self) -> Complex {
        self.holds.iter().fold(Complex::ZERO, |sum, holds| sum + Complex::new(holds[0], holds[1]))
    }

    /// What two sets of its values `v` put together, each set's real part and its imaginary.
    #[inline(always)]
    fn held(&self, v: &[Two; N]) -> [Two; PAIR] {
        (0..N).fold([[0.0; PAIR]; PAIR], |sum, i| [scaled_plus(self.holds[i], v[i][0], sum[0]), scaled_plus(self.holds[i], v[i][1], sum[1])])
    }

    /// `held`, of one set of values.
    #[inline(always)]
    fn held_alone(&self, v: &[f64; N]) -> Complex {
        let [re, im] = (0..N).fold([0.0; PAIR], |sum, i| scaled_plus(self.holds[i], v[i], sum));
        Complex::new(re, im)
    }

    /// `step`, of one set of values.
    #[inline(always)]
    fn step_alone(&self, drive: Complex, v: &mut [f64; N]) {
        for i in 0..N {
            v[i] = fused(self.by[i][1], drive.im, fused(self.by[i][0], drive.re, self.kept[i] * v[i]));
        }
    }

    /// Two sets of its values after a step whose drives' answers were `drives`.
    #[inline(always)]
    fn step(&self, drives: [Complex; PAIR], v: &mut [Two; N]) {
        let (re, im) = ([drives[0].re, drives[1].re], [drives[0].im, drives[1].im]);
        for i in 0..N {
            let kept = [self.kept[i] * v[i][0], self.kept[i] * v[i][1]];
            v[i] = scaled_plus(im, self.by[i][1], scaled_plus(re, self.by[i][0], kept));
        }
    }

    /// What its branches took a second over a step whose drive's answer was `drive`, from the values `v` before it.
    fn taken(&self, a: &[f64; N], e: &[f64; N], drive: Complex, v: [f64; N], read: Reading) -> f64 {
        (0..N)
            .map(|i| {
                let own = (drive * (a[i] / e[i]) + Complex::new(v[i], 0.0)) * Complex::new(self.holds[i][0] / a[i], self.holds[i][1] / a[i]);
                a[i] * read.square(drive - own)
            })
            .sum()
    }
}

/**
    A thermal share's five branches as they answer apart, each driven by its node's pressure alone: its rate over the
    share's own (its conductances' unit over its isothermal excess c_0) and its share of c_0. As it is laid it is c_0
    in series with a_0 beside four branches (frequency.rs `Share`); its admittance over the unit, at x = s c_0 / unit, is
    then x B / (x + B), B = a_0 + sum a_i x / (1 + b_i x), whose poles lie where l = B(-l), one below each 1 / b_i and
    one beyond the last, and which is sum a'_j x l_j / (x + l_j), a'_j = 1 / (1 + B'(-l_j)). The same motion in other
    coordinates, turned by no quantity of the share's own: charges held as a passage changes are held in these too. */
fn relaxations() -> [(f64, f64); WARMED_N] {
    const HALVINGS: usize = 200;
    let over = |l: f64| l - DIFFUSIVE_A0 + (0..DIFFUSIVE_N).map(|i| DIFFUSIVE_A[i] * l / (1.0 - DIFFUSIVE_B[i] * l)).sum::<f64>();
    let mut poles = DIFFUSIVE_B.map(|b| 1.0 / b);
    poles.sort_by(f64::total_cmp);
    std::array::from_fn(|j| {
        let mut low = if j == 0 { 0.0 } else { poles[j - 1] };
        let mut high = if j < DIFFUSIVE_N { poles[j] } else { TWO * low };
        while j == DIFFUSIVE_N && over(high) < 0.0 {
            high *= 2.0;
        }
        for _ in 0..HALVINGS {
            let middle = HALF * (low + high);
            if middle <= low || middle >= high {
                break;
            }
            if over(middle) < 0.0 {
                low = middle;
            } else {
                high = middle;
            }
        }
        let l = HALF * (low + high);
        (l, 1.0 / (1.0 + (0..DIFFUSIVE_N).map(|i| DIFFUSIVE_A[i] / (1.0 - DIFFUSIVE_B[i] * l).powi(2)).sum::<f64>()))
    })
}

/**
    An element's flows: their momentum, the mean's and half the difference's, and their layer's branches' values, each a
    flow times the inertance too. */
#[derive(Clone, Copy, Debug, Default)]
struct Flowing {
    momentum: Two,
    branches: [Two; DIFFUSIVE_N],
}

impl Flowing {
    /// The element's two flows, it standing as `stands` has it.
    #[inline(always)]
    fn flows(&self, stands: &[f64; STANDS]) -> Two {
        [(self.momentum[0] - self.momentum[1]) * stands[LIGHT], (self.momentum[0] + self.momentum[1]) * stands[LIGHT]]
    }
}

/// The layer an element's flows are stepped with, over all it stores by, and its impedance at the pole over that.
#[derive(Clone, Copy, Debug)]
struct Passing {
    layer: Layer<DIFFUSIVE_N>,
    z: Complex,
}

impl Passing {
    /// What the layer of element `el` of `model` resists and stores by, as it was last laid, over all it stores by.
    fn lined(model: &PassiveModel, el: usize) -> [[f64; DIFFUSIVE_N]; PAIR] {
        let Branches { r, l, .. } = &model.branches[el];
        let over = 1.0 / l.iter().sum::<f64>();
        [r.map(|r| r * over), l.map(|l| l * over)]
    }
}

/**
    An element's answer at the pole, its middle node taken in. `z`: its mean flow's impedance without a jet's or a strike's
    loss. `shunt`: what its ends' sum draws of each. `pushed`: what it pushes out of each end, by what its middle node
    holds and by what its half difference does. `middle`, `apart`: its middle node's pressure and its half difference,
    by those two and by its ends' sum. */
#[derive(Clone, Copy, Debug)]
struct Inner {
    z: Complex,
    shunt: Complex,
    pushed: [Complex; PAIR],
    middle: [Complex; TRIPLE],
    apart: [Complex; TRIPLE],
}

impl Inner {
    /// Of an element of impedance `z` whose middle node's admittance is `own`.
    fn lay(z: Complex, own: Complex) -> Inner {
        let y = z.recip();
        let d = (own + y * MIDDLE).recip();
        let spread = y * d;
        let (by_ends, turned) = (spread * ACROSS, spread * (TWO * S3));
        let pushed = (y - y * by_ends * TWO) * S3;
        let apart = y * HALF - y * turned * (TWO * S3);
        Inner { z, shunt: spread * own * SHUNT, pushed: [by_ends, pushed * TWO], middle: [d, turned * -TWO, by_ends], apart: [turned, apart * TWO, -pushed] }
    }
}

/// An element gathered: its mean flow with its ends alike and what their difference adds, and its far node's pressure with the near one's at nothing and by it.
#[derive(Clone, Copy, Debug, Default)]
struct Gathered {
    through: Complex,
    along: Complex,
    far: Complex,
    by_near: Complex,
}

/**
    A run of elements end to end: the first one's index and how many (`elements`), the node it is reached by (`root`), and
    whether it runs outward from it, its elements' first nodes the nearer the glottis, or toward it from the lungs. */
#[derive(Clone, Debug)]
struct Duct {
    elements: Range<usize>,
    root: usize,
    outward: bool,
}

/// A sinus's neck: its edge, the nose's node and the cavity's; its impedance without its jet's loss; and gathered.
#[derive(Clone, Copy, Debug)]
struct Neck {
    edge: usize,
    near: usize,
    far: usize,
    z: Complex,
    gathered: Gathered,
}

/**
    A wall at the pole: which it is, its node, and whether it is the skin's; what it was last laid from (its mass, its damping and its
    spring's compliance); its admittance, what its spring's content and its momentum put on its node, and what each of
    those two is after a step, by the two of them and by its node's pressure's real part and its imaginary; and what its
    momentum sends out through the skin (one over its mass, or nothing). */
#[derive(Clone, Copy, Debug)]
struct Yielding {
    which: usize,
    node: usize,
    skin: bool,
    laid: [f64; TRIPLE],
    y: Complex,
    holds: [Two; PAIR],
    turns: [Two; QUADRUPLE],
    sends: f64,
}

impl Yielding {
    fn lay(&mut self, laid: [f64; TRIPLE], s: Complex, read: Reading) {
        let (sprung, over) = ((s * laid[2]).recip(), s.recip());
        self.laid = laid;
        self.y = (s * laid[0] + Complex::new(laid[1], 0.0) + sprung).recip();
        let pressed = self.y * sprung;
        self.holds = [[pressed.re, pressed.im], [-self.y.re, -self.y.im]];
        let of = |flow: Complex| [laid[0] * read.gained(flow), read.gained(flow * over)];
        let ([moving, moved], [pressing, sprang]) = (of(self.y), of(pressed));
        self.turns = [[1.0 + moving, moved], [-pressing, 1.0 - sprang], of(self.y), of(self.y * Complex::new(0.0, 1.0))];
        self.sends = if self.skin { 1.0 / laid[0] } else { 0.0 };
    }

    /// What moves it outward: its node's pressure `p`, less what its own muscles press it in by all through the step (`PassiveModel::press_walls`; `over`, the step's own of a steady one).
    #[inline(always)]
    fn met(&self, p: Complex, over: Complex, by: f64) -> Complex {
        if by == 0.0 { p } else { p - over * by }
    }

    /// Final momentum and spring displacement for this same pole solution.
    #[inline(always)]
    fn after(&self, p: Complex, momentum: f64, spring: f64) -> Two {
        let turns = &self.turns;
        let held = scaled_plus(turns[1], spring, [turns[0][0] * momentum, turns[0][1] * momentum]);
        scaled_plus(turns[3], p.im, scaled_plus(turns[2], p.re, held))
    }
}

/**
    An element's thermal shares at the pole, on its first node, its middle one and its last: their unit over c_0 (`rate`,
    the same for the three, one passage's), each one's part of the element's c_0 (`parts`), their branches' layer over c_0
    and its admittance, and their branches' values times c_0 -- the ends' two side by side, and the middle's. */
#[derive(Clone, Copy, Debug)]
struct Warmed {
    element: usize,
    nodes: [usize; TRIPLE],
    rate: f64,
    parts: [f64; TRIPLE],
    layer: Layer<WARMED_N>,
    y: Complex,
    ends: [Two; WARMED_N],
    middle: [f64; WARMED_N],
}

/// A radiating end: which it is, its node, its inductance's edge, one over its resistance, and its inductance's admittance.
#[derive(Clone, Copy, Debug)]
struct End {
    which: usize,
    node: usize,
    edge: usize,
    leaks: f64,
    y: Complex,
}

/**
    `ducts`: From the glottis outward; gathered the other way about. `necks`, `ends`, `walls`, `warmed`: as they are named.

    `nodes`: Its own, in runs. `given`: Those its ducts hang from that are another's: what hangs there is gathered onto
    them, and their pressures are given it. `hung`: What hangs from its own and is stepped by itself (unmoved.rs): the
    node, and its admittance at the pole.

    `flows`: What each element's flows hold; `passing` and `inner`, what each is stepped and solved with; `stands`, how
    each stands at the step, and `mass`, its flows' inertance.

    `on`: Each node's admittance, its air's, its walls' and its shares' own (`beside`: its walls', or at an open end what
    leaves there); at the nodes a duct or a neck hangs from (`joined`, with their own) what hangs there gathered onto it. `of`: What each node holds, and what is gathered.

    `drives`: What each element's flows hold together (`Layer::held`), the mean's and half the difference's. `lagged`:
    Each one's mean flow as the step begins; `loss`: what its jets and its strikes resist it by.

    `p`, `flow`: Each node's pressure's answer, and each element's mean flow's and half difference's.

    `relaxed`: The shares' branches (`relaxations`). `stale`: Whether everything is to be laid. */
#[derive(Clone, Debug)]
pub(super) struct Tree {
    h: f64,
    s: Complex,
    pub(super) over: Complex,
    read: Reading,
    ducts: Vec<Duct>,
    nodes: Vec<Range<usize>>,
    given: Vec<usize>,
    pub(super) hung: Vec<(usize, Complex)>,
    necks: Vec<Neck>,
    ends: Vec<End>,
    walls: Vec<Yielding>,
    throats: Vec<Coupled>,
    warmed: Vec<Warmed>,
    flows: Vec<Flowing>,
    passing: Vec<Passing>,
    pub(super) mass: Vec<f64>,
    pub(super) stands: Vec<[f64; STANDS]>,
    inner: Vec<Inner>,
    gathered: Vec<Gathered>,
    on: Vec<Complex>,
    beside: Vec<Complex>,
    joined: Vec<(usize, Complex)>,
    pub(super) of: Vec<Complex>,
    drives: Vec<[Complex; PAIR]>,
    pub(super) lagged: Vec<f64>,
    loss: Vec<f64>,
    pub(super) p: Vec<Complex>,
    flow: Vec<[Complex; PAIR]>,
    relaxed: [(f64, f64); WARMED_N],
    stale: bool,
}

impl Tree {
    /**
        The elements `runs` of `model` and what hangs from them, with the nodes `roots`, stepped `h` seconds at a time: solved at
        `s` (POLE over h) and read by `read`. A duct that hangs from a node of none of them hangs from another's (`given`). A model's
        elements are numbered duct by duct, each one's two further nodes its own and one after the other, and a duct after the one
        it hangs from: what the passes go by. */
    pub(super) fn of(model: &PassiveModel, h: f64, s: Complex, read: Reading, runs: &[Range<usize>], roots: &[usize]) -> Tree {
        let elements = model.elements.len();
        let mut ducts: Vec<Duct> = Vec::new();
        for (e, first) in runs.iter().flat_map(|run| run.clone().map(|e| (e, e == run.start))) {
            let el = &model.elements[e];
            let runs_on = !first && el.nodes[0] == model.elements[e - 1].nodes[2];
            assert!(el.nodes[2] == el.nodes[1] + 1 && (!runs_on || el.nodes[1] == el.nodes[0] + 1), "element {e}'s nodes one after the other");
            match ducts.last_mut() {
                Some(duct) if runs_on => duct.elements.end = e + 1,
                _ => ducts.push(Duct { elements: e..e + 1, root: el.nodes[0], outward: el.nodes[0] != LUNGS }),
            }
        }
        let mut nodes = roots.to_vec();
        for duct in &mut ducts {
            nodes.extend(model.elements[duct.elements.clone()].iter().flat_map(|el| if duct.outward { [el.nodes[1], el.nodes[2]] } else { [el.nodes[0], el.nodes[1]] }).filter(|&node| node != LUNGS));
            if !duct.outward {
                duct.root = model.elements[duct.elements.end - 1].nodes[2];
                assert!(duct.root == model.trachea_top && model.elements[duct.elements.start].nodes[1] == LUNGS + 1, "the lungs' duct leads to the glottis");
            }
        }
        let necks: Vec<Neck> = model.neck.iter().map(|&edge| (edge, model.edges[edge - model.fe_edges])).filter(|(_, neck)| nodes.contains(&neck.from)).map(|(edge, neck)| Neck { edge, near: neck.from, far: neck.to, z: Complex::ONE, gathered: Gathered::default() }).collect();
        nodes.extend(necks.iter().map(|neck| neck.far));
        nodes.sort_unstable();
        nodes.dedup();
        let given: Vec<usize> = ducts.iter().map(|duct| duct.root).filter(|root| !nodes.contains(root)).collect();
        let before = |duct: &Duct| roots.contains(&duct.root) || given.contains(&duct.root) || ducts.iter().any(|other| other.elements.start < duct.elements.start && model.elements[other.elements.clone()].iter().any(|el| el.nodes[1..].contains(&duct.root)));
        assert!(ducts.iter().all(before), "the network without the glottis's edge is two trees, each duct after the one it hangs from");
        let mut joined: Vec<usize> = ducts.iter().map(|duct| duct.root).chain(necks.iter().map(|neck| neck.near)).collect();
        joined.sort_unstable();
        joined.dedup();
        let skin = |w: usize| model.skin_walls.contains(&(model.fe_edges + model.walls.first + w));
        let walls: Vec<Yielding> = model.walls.from.iter().enumerate().filter(|(_, node)| nodes.contains(node)).map(|(which, &node)| Yielding { which, node, skin: skin(which), laid: [f64::NAN; TRIPLE], y: Complex::ZERO, holds: [[0.0; PAIR]; PAIR], turns: [[0.0; PAIR]; QUADRUPLE], sends: 0.0 }).collect();
        assert!(model.edges[model.walls.first..].iter().enumerate().all(|(w, edge)| edge.kind == Kind::Wall && edge.to == model.walls.acoustic + w), "the walls' edges and their springs one after the other");
        let ends = model.radiating.iter().zip(model.radiation).enumerate().filter(|(_, ((_, node), _))| nodes.contains(node)).map(|(which, (&(_, node), edge))| End { which, node, edge, leaks: 0.0, y: Complex::ZERO }).collect();
        let mut own: Vec<Range<usize>> = Vec::new();
        for node in nodes {
            match own.last_mut() {
                Some(run) if run.end == node => run.end += 1,
                _ => own.push(node..node + 1),
            }
        }
        let nought = vec![Complex::ZERO; model.walls.acoustic];
        Tree {
            h,
            s,
            over: s.recip(),
            read,
            ducts,
            nodes: own,
            given,
            hung: Vec::new(),
            necks,
            ends,
            walls,
            throats: Vec::new(),
            warmed: Vec::with_capacity(elements),
            flows: vec![Flowing::default(); elements],
            passing: vec![Passing { layer: Layer::NONE, z: Complex::ZERO }; elements],
            mass: vec![1.0; elements],
            stands: vec![[1.0, 0.0, 0.0, 0.0]; elements],
            inner: vec![Inner::lay(Complex::ONE, Complex::ONE); elements],
            gathered: vec![Gathered::default(); elements],
            on: nought.clone(),
            beside: nought.clone(),
            joined: joined.into_iter().map(|node| (node, Complex::ZERO)).collect(),
            of: nought.clone(),
            drives: vec![[Complex::ZERO; PAIR]; elements],
            lagged: vec![0.0; elements],
            loss: vec![0.0; elements],
            p: nought,
            flow: vec![[Complex::ZERO; PAIR]; elements],
            relaxed: relaxations(),
            stale: true,
        }
    }

    /// Its elements, a duct after another.
    fn elements(&self) -> impl Iterator<Item = usize> + '_ {
        self.ducts.iter().flat_map(|duct| duct.elements.clone())
    }

    /// Its motion at rest.
    pub(super) fn rest(&mut self) {
        self.stale = true;
        self.flows.fill(Flowing::default());
        for warmed in &mut self.warmed {
            (warmed.ends, warmed.middle) = ([[0.0; PAIR]; WARMED_N], [0.0; WARMED_N]);
        }
    }

    /**
        Element `el`'s flows as its passage is laid again: their momenta by `moving`; and its shares' charges by what of
        them a contact left (`kept`). */
    pub(super) fn hold_air(&mut self, el: usize, moving: f64, kept: f64) {
        if moving != 1.0 {
            let Flowing { momentum, branches } = &mut self.flows[el];
            std::iter::once(momentum).chain(branches).for_each(|v| *v = v.map(|x| x * moving));
        }
        if kept != 1.0 {
            for warmed in self.warmed.iter_mut().filter(|warmed| warmed.element == el) {
                warmed.ends.iter_mut().flatten().chain(&mut warmed.middle).for_each(|x| *x *= kept);
            }
        }
    }

    /// Elements `elements`' flows a step on, each by its own of `slows`.
    pub(super) fn slow(&mut self, elements: Range<usize>, slows: &[f64]) {
        for (Flowing { momentum, branches }, &by) in self.flows[elements.clone()].iter_mut().zip(&slows[elements]) {
            if by != 1.0 {
                *momentum = momentum.map(|x| x * by);
                branches.iter_mut().for_each(|v| *v = v.map(|x| x * by));
            }
        }
    }

    /// How element `el` of `model` stands as its passage was last laid.
    pub(super) fn laid(model: &PassiveModel, el: usize) -> [f64; STANDS] {
        let [stores, resists, shared] = model.sizes[el];
        [1.0 / model.mu[PAIR * el], stores, resists, shared]
    }

    /**
        What the passes are worked out with, laid again where the model laid what it is made of again: each wall's, each
        element's flows' layer's and its shares', and what its walls add to each node's own. */
    /*
        (a share of a live element: `PassiveModel::ty` not nothing; its values stand as its passage changes)

        (a wall let go or held at its strength's limit changes its node's compliance and no element) */
    pub(super) fn lay(&mut self, model: &PassiveModel) {
        let (s, read, stale) = (self.s, self.read, self.stale);
        if stale {
            let live = |el: usize| model.thermal_live() && model.ty[TRIPLE * el..TRIPLE * el + TRIPLE].iter().any(|&y| y != 0.0);
            let warmed = |element: usize| Warmed { element, nodes: model.elements[element].nodes, rate: 0.0, parts: [0.0; TRIPLE], layer: Layer::NONE, y: Complex::ZERO, ends: [[0.0; PAIR]; WARMED_N], middle: [0.0; WARMED_N] };
            let mut count = 0;
            for el in self.ducts.iter().flat_map(|d| d.elements.clone()).filter(|&el| live(el)) {
                if let Some(held) = self.warmed.get_mut(count) {
                    assert!(el == held.element, "the shares stand on the same elements");
                    *held = Warmed { ends: held.ends, middle: held.middle, ..warmed(el) };
                } else {
                    self.warmed.push(warmed(el));
                }
                count += 1;
            }
            self.warmed.truncate(count);
        }
        let first = model.fe_edges + model.walls.first;
        for wall in &mut self.walls {
            let w = wall.which;
            let laid = [model.mu[first + w], model.r[first + w], model.mp[model.walls.acoustic + w]];
            if wall.laid != laid {
                wall.lay(laid, s, read);
            }
        }
        for el in self.ducts.iter().flat_map(|duct| duct.elements.clone()).filter(|&el| model.viscous_layer && (model.relined[el] || stale)) {
            let ([a, e], passing) = (Passing::lined(model, el), &mut self.passing[el]);
            passing.layer.lay(&a, &e, s, read);
            passing.z = s * passing.layer.whole();
        }
        for warmed in self.warmed.iter_mut().filter(|warmed| model.relined[warmed.element] || stale) {
            let shares = TRIPLE * warmed.element..TRIPLE * warmed.element + TRIPLE;
            let (c0, unit) = (&model.tc0[shares.clone()], &model.tunit[shares]);
            let largest = (0..TRIPLE).fold(0, |most, m| if c0[m] > c0[most] { m } else { most });
            let over = 1.0 / model.sizes[warmed.element][2];
            (warmed.parts, warmed.rate) = ([c0[0] * over, c0[1] * over, c0[2] * over], unit[largest] / c0[largest]);
            let [a, e] = warmed_branches(&self.relaxed, warmed.rate);
            warmed.layer.lay(&a, &e, s, read);
            warmed.y = s * warmed.layer.whole();
        }
        self.beside.fill(Complex::ZERO);
        for wall in &self.walls {
            self.beside[wall.node] += wall.y;
        }
        for &(node, y) in &self.hung {
            self.beside[node] += y;
        }
        for end in &mut self.ends {
            (end.leaks, end.y) = (1.0 / model.resistance[end.which], (s * model.mu[end.edge]).recip());
            self.beside[end.node] = Complex::new(end.leaks, 0.0) + end.y;
        }
        for neck in &mut self.necks {
            neck.z = s * model.mu[neck.edge] + Complex::new(model.r[neck.edge], 0.0);
        }
        if std::mem::take(&mut self.stale) {
            for el in self.ducts.iter().flat_map(|duct| duct.elements.clone()) {
                (self.mass[el], self.stands[el]) = (model.mu[PAIR * el], Tree::laid(model, el));
            }
            self.answer(model, 0..self.inner.len());
        }
    }

    #[inline]
    fn impedance(&self, el: usize, rate: f64) -> Complex {
        let (s, own, stands) = (self.s, self.passing[el].z, &self.stands[el]);
        let z = Complex::new(s.re + own.re * stands[STORES] + rate, s.im + own.im * stands[STORES]);
        z * self.mass[el]
    }

    /**
        What every node and those of its elements in `elements` answer as wide as their passages now stand: each node's own admittance by
        its compliance and its shares' sizes, and each element's inner answer by its inertance, its layer's size and its
        middle node's. */
    // (an open end holds no air)
    pub(super) fn answer(&mut self, model: &PassiveModel, elements: Range<usize>) {
        let s = self.s;
        self.given.iter().for_each(|&node| self.on[node] = Complex::ZERO);
        for run in &self.nodes {
            for ((on, &mp), &beside) in self.on[run.clone()].iter_mut().zip(&model.mp[run.clone()]).zip(&self.beside[run.clone()]) {
                *on = s * mp + beside;
            }
        }
        for warmed in &self.warmed {
            let y = warmed.y * self.stands[warmed.element][SHARED];
            for (node, part) in warmed.nodes.into_iter().zip(warmed.parts) {
                self.on[node] += y * part;
            }
        }
        for end in &self.ends {
            self.on[end.node] = self.beside[end.node];
        }
        for el in self.ducts.iter().flat_map(|duct| duct.elements.start.max(elements.start)..duct.elements.end.min(elements.end)) {
            self.inner[el] = Inner::lay(self.impedance(el, self.stands[el][RESISTS]), self.on[model.elements[el].nodes[1]]);
        }
        for (node, own) in &mut self.joined {
            *own = self.on[*node];
        }
    }

    /**
        What everything holds as the step begins, put together: each node's -- its air less what its walls' motion displaces
        (`moved`: a sink through the step), its walls', its shares', the radiations' inductances' --, and each element's, with
        what its jets resist its flow by. */
    /*
        (a jet's loss on the mean flow, by the flow as the step begins; what strikes there) */
    pub(super) fn hold(&mut self, model: &PassiveModel, moved: &[f64]) {
        let sink = POLE.recip();
        self.given.iter().for_each(|&node| self.of[node] = Complex::ZERO);
        for run in &self.nodes {
            for ((of, &q), &moved) in self.of[run.clone()].iter_mut().zip(&model.q[run.clone()]).zip(&moved[run.clone()]) {
                *of = Complex::new(fused(-sink.re, moved, q), -sink.im * moved);
            }
        }
        let (springs, momenta) = (&model.q[model.walls.acoustic..], &model.pi[model.fe_edges + model.walls.first..]);
        for wall in &self.walls {
            let (spring, momentum) = (springs[wall.which], momenta[wall.which]);
            let of = &mut self.of[wall.node];
            let [re, im] = scaled_plus(wall.holds[1], momentum, scaled_plus(wall.holds[0], spring, [of.re, of.im]));
            *of = Complex::new(re, im);
        }
        if model.any_pressed {
            for wall in &self.walls {
                self.of[wall.node] += wall.y * self.over * model.wall_pressed[model.walls.first + wall.which];
            }
        }
        for warmed in &self.warmed {
            let [first, last] = warmed.layer.held(&warmed.ends).map(|[re, im]| Complex::new(re, im));
            let middle = warmed.layer.held_alone(&warmed.middle);
            for (node, held) in warmed.nodes.into_iter().zip([first, middle, last]) {
                self.of[node] += held;
            }
        }
        for end in &self.ends {
            self.of[end.node] = end.y * -model.pi[end.edge];
        }
        for run in self.ducts.iter().map(|duct| duct.elements.clone()) {
            for (((passing, stands), flowing), drives) in self.passing[run.clone()].iter().zip(&self.stands[run.clone()]).zip(&self.flows[run.clone()]).zip(&mut self.drives[run.clone()]) {
                let held = passing.layer.held(&flowing.branches);
                *drives = std::array::from_fn(|i| {
                    let [re, im] = scaled_plus(held[i], stands[STORES], [flowing.momentum[i], 0.0]);
                    Complex::new(re, im)
                });
            }
            let jets = model.jpos[run.clone()].iter().zip(&model.jneg[run.clone()]);
            for (((lagged, loss), (stands, flowing)), (pos, neg)) in self.lagged[run.clone()].iter_mut().zip(&mut self.loss[run.clone()]).zip(self.stands[run.clone()].iter().zip(&self.flows[run])).zip(jets) {
                *lagged = flowing.momentum[0] * stands[LIGHT];
                *loss = HALF * fused(lagged.max(0.0), *pos, (-*lagged).max(0.0) * *neg);
            }
        }
        for &el in &model.struck_list {
            let [resists, pushes] = model.strike[el];
            self.loss[el] += resists;
            self.drives[el][0] -= self.over * (HALF * pushes);
        }
        self.throats.clear();
        for v in &model.slits {
            let pair = Coupled::on(self, model, v);
            pair.narrow(self);
            self.throats.push(pair);
        }
    }

    /// An element's far node, of admittance `on` and holding `of`, taken into its near one through it: gathered, and what the near one is given of an admittance and to hold.
    #[inline(always)]
    fn fold<const OUTWARD: bool>(inner: &Inner, loss: f64, [whole, apart]: [Complex; PAIR], middle: Complex, [on, of]: [Complex; PAIR]) -> (Gathered, [Complex; PAIR]) {
        let along = Complex::new(inner.z.re + loss, inner.z.im).recip();
        let through = times(along, whole);
        let along = along * HALF;
        let pushed = times_plus(inner.pushed[0], middle, times(inner.pushed[1], apart));
        let (far, near) = if OUTWARD { (pushed + through, pushed - through) } else { (pushed - through, pushed + through) };
        let (whole, across) = (inner.shunt + along, inner.shunt - along);
        let d = (on + whole).recip();
        let (far, by_near) = (times(d, of + far), times(d, across));
        (Gathered { through, along, far, by_near }, [times_plus(-across, by_near, whole), times_plus(-across, far, near)])
    }

    /**
        Every duct and neck taken into the node it hangs from, the farthest first, until all of it hangs from the glottis's
        two nodes: `on` and `of` there. `lungs`: their pressure, held through the step (dPa). */
    /*
        (a neck's one flow; its jet's loss by its flow as last stepped)

        (a duct's nodes two by two, each element's own: outward its middle and its far one, toward the glottis its far
        and its middle, the lungs' the first; the lungs' pressure given, their node takes nothing) */
    pub(super) fn gather(&mut self, model: &PassiveModel, lungs: f64) {
        for &(node, own) in &self.joined {
            self.on[node] = own;
        }
        if let Some(reservoir) = model.respiration() {
            (self.on[LUNGS], self.of[LUNGS]) = reservoir.port(lungs, self.h, self.over);
        }
        for neck in &mut self.necks {
            let flow = model.um[neck.edge];
            let loss = if flow >= 0.0 { model.cpos[neck.edge] } else { model.cneg[neck.edge] } * flow.abs();
            let along = (neck.z + Complex::new(loss, 0.0)).recip();
            let through = along * model.pi[neck.edge];
            let d = (self.on[neck.far] + along).recip();
            let (far, by_near) = (d * (self.of[neck.far] + through), -(d * along));
            neck.gathered = Gathered { through, along, far, by_near };
            self.on[neck.near] += along + along * by_near;
            self.of[neck.near] += along * far - through;
        }
        for duct in self.ducts.iter().rev() {
            let range = duct.elements.clone();
            let nodes = if duct.outward { model.elements[range.start].nodes[1] } else { LUNGS };
            let nodes = nodes..nodes + PAIR * range.len();
            let (on, of) = (self.on[nodes.clone()].as_chunks::<PAIR>().0, self.of[nodes].as_chunks::<PAIR>().0);
            let given = self.inner[range.clone()].iter().zip(&self.loss[range.clone()]).zip(&self.drives[range.clone()]).zip(on.iter().zip(of)).zip(&mut self.gathered[range.clone()]);
            let mut hangs = [Complex::ZERO; PAIR];
            if duct.outward {
                for (element, ((((inner, &loss), &drives), (&[_, on], &[middle, of])), gathered)) in range.zip(given).rev() {
                    let beyond = [on + hangs[0], of + hangs[1]];
                    (*gathered, hangs) = match Coupled::at(&mut self.throats, element) {
                        Some(t) => t.fold(element, inner, loss, drives, middle, beyond),
                        None => Tree::fold::<true>(inner, loss, drives, middle, beyond),
                    };
                }
            } else {
                for (at, ((((inner, &loss), &drives), (&[on, _], &[of, middle])), gathered)) in given.enumerate() {
                    (*gathered, hangs) = Tree::fold::<false>(inner, loss, drives, middle, [on + hangs[0], of + hangs[1]]);
                    if at == 0 && model.respiration.is_none() {
                        let (whole, across) = (inner.shunt + gathered.along, inner.shunt - gathered.along);
                        let near = times_plus(inner.pushed[0], middle, inner.pushed[1] * drives[1]) + gathered.through;
                        (gathered.far, gathered.by_near) = (self.over * lungs, Complex::ZERO);
                        hangs = [whole, near - across * gathered.far];
                    }
                }
            }
            self.on[duct.root] += hangs[0];
            self.of[duct.root] += hangs[1];
        }
    }

    /// The glottis's two nodes' pressures found (`p` at them), every other pressure and flow, from them outward.
    pub(super) fn complete(&mut self, model: &PassiveModel) {
        for duct in &self.ducts {
            let range = duct.elements.clone();
            let nodes = if duct.outward { model.elements[range.start].nodes[1] } else { LUNGS };
            let nodes = nodes..nodes + PAIR * range.len();
            let mut near = self.p[duct.root];
            let given = self.inner[range.clone()].iter().zip(&self.drives[range.clone()]).zip(&self.gathered[range.clone()]).zip(self.of[nodes.clone()].as_chunks::<PAIR>().0);
            let found = self.p[nodes].as_chunks_mut::<PAIR>().0.iter_mut().zip(&mut self.flow[range.clone()]);
            if duct.outward {
                for (element, ((((inner, &drives), gathered), &[middle, _]), (p, flow))) in range.zip(given.zip(found)) {
                    let far;
                    (far, p[0], *flow) = match Coupled::at(&mut self.throats, element) {
                        Some(t) => t.unfold(element, inner, drives, middle, gathered, near),
                        None => Tree::unfold::<true>(inner, drives, middle, gathered, near),
                    };
                    (p[1], near) = (far, far);
                }
            } else {
                for ((((inner, &drives), gathered), &[_, middle]), (p, flow)) in given.zip(found).rev() {
                    let far;
                    (far, p[1], *flow) = Tree::unfold::<false>(inner, drives, middle, gathered, near);
                    (p[0], near) = (far, far);
                }
            }
        }
        for neck in &self.necks {
            self.p[neck.far] = times_plus(-neck.gathered.by_near, self.p[neck.near], neck.gathered.far);
        }
    }

    /// An element's answers by its near node's pressure: its far node's pressure, its middle's, and its mean flow and half difference.
    #[inline(always)]
    fn unfold<const OUTWARD: bool>(inner: &Inner, [_, apart]: [Complex; PAIR], middle: Complex, gathered: &Gathered, near: Complex) -> (Complex, Complex, [Complex; PAIR]) {
        let far = times_plus(-gathered.by_near, near, gathered.far);
        let (ends, across) = (near + far, if OUTWARD { near - far } else { far - near });
        let by = |[held, own, by_ends]: [Complex; TRIPLE]| times_plus(held, middle, times_plus(own, apart, times(by_ends, ends)));
        (far, by(inner.middle), [times_plus(gathered.along, across, gathered.through), by(inner.apart)])
    }

    /**
        What the step's resistances took, what the lungs gave and what the walls' motion pressed into the air (erg; the
        account's), read from the answers before anything goes on. A sum of two flows' squares is twice their mean's and
        their half difference's. */
    pub(super) fn taken(&self, model: &PassiveModel, moved: &[f64], lungs: f64) -> Taken {
        let (h, read) = (self.h, self.read);
        let mut taken = Taken::default();
        for el in self.elements() {
            let ([mean, apart], stands, mass) = (self.flow[el], &self.stands[el], self.mass[el]);
            let rate = self.throats.iter().find_map(|pair| pair.rate(el)).unwrap_or(stands[RESISTS]);
            taken.lost += h * TWO * rate * mass * (read.square(mean) + read.square(apart));
            if model.viscous_layer {
                let [a, e] = Passing::lined(model, el);
                for (lane, flow) in [mean, apart].into_iter().enumerate() {
                    taken.lost += h * TWO * self.passing[el].layer.taken(&a, &e, flow * mass, self.flows[el].branches.map(|v| v[lane]), read) * stands[STORES] * stands[LIGHT];
                }
            }
            taken.lost += h * if self.lagged[el] >= 0.0 { model.jpos[el] } else { model.jneg[el] } * self.drew(el);
            if model.elements[el].nodes[0] == LUNGS {
                taken.lungs += h * lungs * self.breathed(el);
            }
        }
        for neck in &self.necks {
            let lagged = model.um[neck.edge];
            let loss = if lagged >= 0.0 { model.cpos[neck.edge] } else { model.cneg[neck.edge] } * lagged.abs();
            taken.lost += h * (model.r[neck.edge] + loss) * read.square(self.through(neck));
        }
        for end in &self.ends {
            taken.lost += h * end.leaks * read.square(self.p[end.node]);
        }
        for (&p, &moved) in self.nodes.iter().flat_map(|run| self.p[run.clone()].iter().zip(&moved[run.clone()])) {
            taken.pressed -= read.mean(p) * moved;
        }
        let first = model.fe_edges + model.walls.first;
        for wall in &self.walls {
            let w = wall.which;
            let [pressed, moving] = wall.holds.map(|[re, im]| Complex::new(re, im));
            let by = model.wall_pressed[model.walls.first + w];
            let flow = wall.y * wall.met(Throat::pressure(self, wall), self.over, by) - pressed * model.q[model.walls.acoustic + w] - moving * model.pi[first + w];
            taken.lost += h * model.r[first + w] * read.square(flow);
            taken.pressed -= h * by * read.mean(flow);
        }
        for warmed in &self.warmed {
            let [a, e] = warmed_branches(&self.relaxed, warmed.rate);
            for (m, values) in [warmed.ends.map(|v| v[0]), warmed.middle, warmed.ends.map(|v| v[1])].into_iter().enumerate() {
                let c0 = warmed.parts[m] * self.stands[warmed.element][SHARED];
                if c0 > 0.0 {
                    taken.lost += h * warmed.layer.taken(&a, &e, self.p[warmed.nodes[m]] * c0, values, read) / c0;
                }
            }
        }
        taken
    }

    /// Flow at the boundary, including the linear variation within its element.
    pub(super) fn tracheal_flow(&self, el: usize) -> Complex {
        self.flow[el][0] - self.flow[el][1] * (TWO * S3)
    }

    /// The mean over the step of what the lungs send into element `el`, their duct's first.
    pub(super) fn breathed(&self, el: usize) -> f64 {
        self.read.mean(self.flow[el][0]) - TWO * S3 * self.read.mean(self.flow[el][1])
    }

    /// What element `el`'s jets' coefficients take by over the step: its flow's size as the step began times the mean square of its flow over the step's stages.
    pub(super) fn drew(&self, el: usize) -> f64 {
        self.lagged[el].abs() * self.read.square(self.flow[el][0])
    }

    /// Element `el`'s mean flow over the step, and its square about that in the mean over the step's stages (`jets_struck`).
    pub(super) fn flowed(&self, el: usize) -> [f64; PAIR] {
        let flow = self.flow[el][0];
        [self.read.mean(flow), self.read.apart(flow)]
    }

    /// A neck's flow's answer.
    fn through(&self, neck: &Neck) -> Complex {
        times_plus(neck.gathered.along, self.p[neck.near] - self.p[neck.far], neck.gathered.through)
    }

    /**
        Every value on to the step's end, by the answers: each node's content, each wall's momentum and its spring's, each
        element's flows, the necks' and the radiations', each share's. The model's own arrays keep the nodes', the walls',
        the necks' and the ends'; its elements' flows are given it (`u`). */
    /*
        (each content's and each spring's a step before kept: a wall is seized by both, `wall_turn`)

        (the radiating ends hold no air: their pressures, and their inductances' flows) */
    pub(super) fn advance(&mut self, model: &mut PassiveModel) {
        let read = self.read;
        std::mem::swap(&mut model.q, &mut model.q_prev);
        let ((contents, springs), (held, sprung)) = (model.q.split_at_mut(model.walls.acoustic), model.q_prev.split_at(model.walls.acoustic));
        for run in &self.nodes {
            for (((q, &held), &mp), p) in contents[run.clone()].iter_mut().zip(&held[run.clone()]).zip(&model.mp[run.clone()]).zip(&self.p[run.clone()]) {
                *q = fused(mp, read.gained(*p), held);
            }
        }
        let momenta = &mut model.pi[model.fe_edges + model.walls.first..];
        for wall in &self.walls {
            let p = wall.met(Throat::pressure(self, wall), self.over, model.wall_pressed[model.walls.first + wall.which]);
            let i = wall.which;
            [momenta[i], springs[i]] = wall.after(p, momenta[i], sprung[i]);
        }
        let u = model.u.as_chunks_mut::<PAIR>().0;
        for run in self.ducts.iter().map(|duct| duct.elements.clone()) {
            for (((passing, flowing), flow), (u, (&mass, stands))) in self.passing[run.clone()].iter().zip(&mut self.flows[run.clone()]).zip(&self.flow[run.clone()]).zip(u[run.clone()].iter_mut().zip(self.mass[run.clone()].iter().zip(&self.stands[run]))) {
                let moves = flow.map(|flow| flow * mass);
                flowing.momentum = scaled_plus([moves[0].im, moves[1].im], read.gains[1], scaled_plus([moves[0].re, moves[1].re], read.gains[0], flowing.momentum));
                passing.layer.step(moves, &mut flowing.branches);
                *u = flowing.flows(stands);
            }
        }
        for warmed in &mut self.warmed {
            let shared = self.stands[warmed.element][SHARED];
            let [first, middle, last] = std::array::from_fn(|m| self.p[warmed.nodes[m]] * (warmed.parts[m] * shared));
            warmed.layer.step([first, last], &mut warmed.ends);
            warmed.layer.step_alone(middle, &mut warmed.middle);
        }
        for neck in &self.necks {
            let (e, flow) = (neck.edge, self.through(neck));
            model.um[e] = read.mean(flow);
            model.pi[e] += model.mu[e] * read.gained(flow);
            model.u[e] = model.pi[e] / model.mu[e];
        }
        for end in &self.ends {
            let (e, p) = (end.edge, self.p[end.node]);
            let flow = (p + Complex::new(model.pi[e], 0.0)) * end.y;
            model.end_pressure[end.which] = read.mean(p);
            model.um[e] = read.mean(flow);
            model.pi[e] += model.mu[e] * read.gained(flow);
            model.u[e] = model.pi[e] / model.mu[e];
            model.q[end.node] = 0.0;
        }
    }

    /// The flow its walls send out through the skin.
    pub(super) fn sent(&self, model: &PassiveModel) -> f64 {
        let momenta = &model.pi[model.fe_edges + model.walls.first..];
        self.walls.iter().fold(0.0, |sent, wall| fused(momenta[wall.which], wall.sends, sent))
    }

    /**
        Every value it stores energy by, each with what its square stores twice (erg): its elements' flows and their layers', its
        shares', its nodes' air, and what its walls, its necks and its ends hold. `each` may set it. */
    pub(super) fn stored(&mut self, model: &mut PassiveModel, mut each: impl FnMut(&mut f64, f64)) {
        for el in self.ducts.iter().flat_map(|duct| duct.elements.clone()) {
            let (stands, Flowing { momentum, branches }) = (&self.stands[el], &mut self.flows[el]);
            momentum.iter_mut().for_each(|x| each(x, TWO * stands[LIGHT]));
            if model.viscous_layer {
                let [_, stores] = Passing::lined(model, el);
                for (values, share) in branches.iter_mut().zip(stores) {
                    values.iter_mut().for_each(|x| each(x, TWO * stands[LIGHT] * stands[STORES] * share));
                }
            }
        }
        for Warmed { element, parts, ends, middle, .. } in &mut self.warmed {
            for ((ends, middle), &(_, share)) in ends.iter_mut().zip(middle).zip(&self.relaxed) {
                let [first, last] = ends;
                for (value, part) in [first, middle, last].into_iter().zip(*parts).filter(|(_, part)| *part > 0.0) {
                    each(value, share / (part * self.stands[*element][SHARED]));
                }
            }
        }
        for n in self.nodes.iter().flat_map(|run| run.clone()) {
            each(&mut model.q[n], 1.0 / model.mp[n]);
        }
        for wall in &self.walls {
            let (e, spring) = (model.fe_edges + model.walls.first + wall.which, model.walls.acoustic + wall.which);
            each(&mut model.pi[e], 1.0 / model.mu[e]);
            each(&mut model.q[spring], 1.0 / model.mp[spring]);
        }
        for e in self.necks.iter().map(|neck| neck.edge).chain(self.ends.iter().map(|end| end.edge)) {
            each(&mut model.pi[e], 1.0 / model.mu[e]);
        }
    }

    /// The glottis's node `node` as gathered: its answer to a flow, and its pressure's with none.
    pub(super) fn root(&self, node: usize) -> [Complex; PAIR] {
        let z = self.on[node].recip();
        [z, z * self.of[node]]
    }
}

/// A share's branches, each one's conductance and capacity over its c_0, at the rate `rate` (`relaxations`).
fn warmed_branches(relaxed: &[(f64, f64); WARMED_N], rate: f64) -> [[f64; WARMED_N]; PAIR] {
    [relaxed.map(|(own, share)| rate * own * share), relaxed.map(|(_, share)| share)]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::passive::frequency::Share;

    /**
        A thermal share's branches taken apart are the share: their admittance is its own from a hundredth of its rate to
        ten thousand times it, on and off the real axis, to rounding; and their capacities are its c_0 together. */
    #[test]
    fn a_share_taken_apart_answers_as_it_did() {
        let relaxed = relaxations();
        let whole: f64 = relaxed.iter().map(|(_, share)| share).sum();
        assert!((whole - 1.0).abs() < 1e-13, "the shares of c_0 {whole:.16}");
        let share = Share { c0: 3e-7, unit: 2e-4, y: 1.0 };
        let [a, e] = warmed_branches(&relaxed, share.unit / share.c0);
        for decade in -2..=4 {
            for turn in [0.0, 0.7, 1.5] {
                let s = (Complex::new(0.0, turn).exp()) * (share.unit / share.c0 * 10f64.powi(decade));
                let apart = (0..WARMED_N).fold(Complex::ZERO, |sum, j| sum + s * (a[j] * e[j]) / (s * e[j] + Complex::new(a[j], 0.0))) * share.c0;
                let own = share.admittance(s);
                assert!((apart - own).abs() < 1e-12 * own.abs(), "at 1e{decade} of its rate, {turn} off the real axis: {apart:?} for {own:?}");
            }
        }
    }
}
