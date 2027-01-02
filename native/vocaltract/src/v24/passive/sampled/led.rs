/*
    A laying of the tract led over the steps it stands for (research/VOCALWIND_REDUCTION_PLAN.md, design 9). A step a
    sample long needs no new tract each time: the tube is laid as often as its passages ask (synth.rs `Stepper::
    standing`), and between two layings its passages go on from the one to the other, each of its steps standing on
    passages as wide as they are at that step: the flows' inertances, the layers' sizes and the nodes' compliances, by which
    nearly all of what a tract's motion does is done. What else a laying does to the air's motion -- the momentum and the content its
    planes' own motion counts in or out, what a contact lets back, the air the walls push out of their way -- each step
    does its share of; done whole at the laying it would sound at the layings' own rate, some kilohertz, and the tract's
    resonances there would ring on it. So would a layer's size, which a steady flow's momentum in it goes by; its rates,
    by which a steady flow loses nothing, stand until a passage is LINED_SHARE from what they were laid for
    (`PassiveModel::stands_within`). A tract laid for its own step alone is laid as the reference lays it. */
use super::tree::STANDS;
use super::*;
use musebots_registry::arithmetic::{PAIR, QUADRUPLE, SIX, TWO};

/**
    What moves is what is led: the elements whose walls move (`elements`), their nodes (`nodes`) and those nodes' walls
    (`walls`), and any other from the laying after one that laid it again.

    `steps`: How many steps the last laying stands for, and `left` how many of them are yet to come.

    `ways`: How each element stands (`Tree::stands`) as it was laid, and what it gains a step on the way there; `rooms`,
    each node's compliance likewise. `changing` if either changes between steps of this laying.

    `contents`, `yielding`, `ends`: Before it, each node's compliance and content; each wall's inertance, momentum,
    spring's compliance and its content; and each radiating end's inductance's inertance and momentum.

    `slows`: What each step takes each element's momenta by; `turns`, each wall's momentum and its spring's content;
    `fades`, each end's momentum; `thins` and `gives`, each node's content, and what it adds to it (cm^3): what came to a
    node as its tract was laid, let back from beside a contact or given back by its wall.

    `drops`: Each join's loss's coefficient and what of it it gives back, before the laying; then what each step adds to them.

    `faces`: The passages the glottis and the open air face (`facing`), as laid, and what each gains a step on the way there.

    `mean`, `end`, `more`, `bends`: The air each node's walls displace a step (cm^3; `Sampling::moved`): the last laying's
    mean rate and the rate it ended at, and what the rate gains from a step to the next, and what that gains. */
#[derive(Clone, Debug, Default)]
pub(super) struct Led {
    elements: Range<usize>,
    nodes: Range<usize>,
    walls: Range<usize>,
    steps: usize,
    left: usize,
    changing: bool,
    ways: Vec<[[f64; STANDS]; PAIR]>,
    rooms: Vec<[f64; PAIR]>,
    contents: Vec<[f64; PAIR]>,
    yielding: Vec<[f64; QUADRUPLE]>,
    ends: [[f64; PAIR]; PAIR],
    slows: Vec<f64>,
    turns: Vec<[f64; PAIR]>,
    fades: [f64; PAIR],
    thins: Vec<f64>,
    gives: Vec<f64>,
    drops: [Vec<f64>; PAIR],
    faces: [[[f64; PAIR]; PAIR]; PAIR],
    mean: Vec<f64>,
    end: Vec<f64>,
    more: Vec<f64>,
    bends: Vec<f64>,
}

/// The least range that holds `range` and `i`.
fn with(range: &Range<usize>, i: usize) -> Range<usize> {
    if range.is_empty() { i..i + 1 } else { range.start.min(i)..range.end.max(i + 1) }
}

impl Led {
    /// What moves of `model`, nothing yet laid.
    pub(super) fn of(model: &PassiveModel) -> Led {
        let mut led = Led { slows: vec![1.0; model.elements.len()], fades: [1.0; PAIR], ways: vec![[[0.0; STANDS]; PAIR]; model.elements.len()], rooms: vec![[0.0; PAIR]; model.walls.acoustic], ..Led::default() };
        let (nodes, walls) = (model.walls.acoustic, model.walls.from.len());
        led.contents.reserve(nodes);
        led.yielding.reserve(walls);
        led.turns.reserve(walls);
        led.thins.reserve(nodes);
        led.gives.reserve(nodes);
        led.drops[0].reserve(model.join_c.len());
        led.drops[1].reserve(model.join_back.len());
        for rates in [&mut led.mean, &mut led.end, &mut led.more, &mut led.bends] {
            rates.resize(model.walls.acoustic, 0.0);
        }
        for el in (0..model.elements.len()).filter(|&el| wall_moves(model.elements[el].section)) {
            led.reach(model, el);
        }
        led
    }

    /// Element `el` among what moves.
    fn reach(&mut self, model: &PassiveModel, el: usize) {
        self.elements = with(&self.elements, el);
        for &node in &model.elements[el].nodes {
            self.nodes = with(&self.nodes, node);
        }
        for w in (0..model.walls.from.len()).filter(|&w| self.nodes.contains(&model.walls.from[w])) {
            self.walls = with(&self.walls, w);
        }
    }

    /// The tract about to be laid for `steps` steps.
    pub(super) fn stand(&mut self, model: &PassiveModel, steps: usize) {
        if steps > 1 {
            let (first, springs) = (model.fe_edges + model.walls.first, model.walls.acoustic);
            self.contents.clear();
            self.contents.extend(self.nodes.clone().map(|n| [model.mp[n], model.q[n]]));
            self.yielding.clear();
            self.yielding.extend(self.walls.clone().map(|w| [model.mu[first + w], model.pi[first + w], model.mp[springs + w], model.q[springs + w]]));
            self.ends = model.radiation.map(|e| [model.mu[e], model.pi[e]]);
            self.drops[0].clone_from(&model.join_c);
            self.drops[1].clone_from(&model.join_back);
        }
    }

    /**
        The tract laid: the way from where each passage stood to where it is laid, a step's share of it; and the momenta and
        the contents put back as they stood, and each step's share of what the laying did to them. A share of a factor G is
        1 + (G - 1) / n: n of them are G to the square of what G is from 1. */
    /*
        each element laid again: its air's velocity held, and so its momentum but for its stretch and what a contact left
        moving; one that was not among what moves held whole at once, and led from here on

        each node: its content held but for what its planes' own motion counted in or out at its own pressure
        (`count_again`) and what else came to it

        each wall's edge and each radiation's, by the flow it is left with; each wall's spring, by the pressure it is
        left with

        each join's loss, by even steps */
    pub(super) fn lay(&mut self, model: &mut PassiveModel, tree: &mut Tree, steps: usize, moved: &mut [f64]) {
        let (led, share) = (steps > 1 && model.started, 1.0 / steps as f64);
        let part = |factor: f64| 1.0 + (factor - 1.0) * share;
        self.slows[self.elements.clone()].fill(1.0);
        let stood = (self.nodes.clone(), self.walls.clone(), self.elements.clone());
        model.relined.fill(false);
        for el in 0..model.relaid.len() {
            if std::mem::take(&mut model.relaid[el]) {
                let [stretch, _, moving, kept] = model.held_by[el];
                if led && stood.2.contains(&el) {
                    tree.hold_air(el, 1.0, kept);
                    self.slows[el] = part(stretch * moving);
                } else {
                    tree.hold_air(el, stretch * moving, kept);
                    if model.started && !stood.2.contains(&el) {
                        self.reach(model, el);
                    }
                }
            }
        }
        for el in self.elements.clone() {
            let (laid, stands) = (Tree::laid(model, el), &tree.stands[el]);
            let goes = led && stood.2.contains(&el);
            self.ways[el] = [laid, std::array::from_fn(|i| if goes { (laid[i] - stands[i]) * share } else { 0.0 })];
        }
        self.displace(&mut model.moved, moved, if model.started { steps } else { 0 });
        self.steps = steps;
        self.thins.clear();
        self.gives.clear();
        for n in self.nodes.clone() {
            let (now, after) = (model.mp[n], model.q[n]);
            let [was, before] = if led && stood.0.contains(&n) { self.contents[n - stood.0.start] } else { [now, after] };
            let (mut thins, mut gives, mut widens) = (1.0, 0.0, 0.0);
            if was != now || before != after {
                let counted = 1.0 + counted_share(model.again[n], model.vol_stood[n], model.vol[n]);
                model.q[n] = before;
                (thins, gives, widens) = (part(counted), (after - before * counted) * share, (now - was) * share);
            }
            self.thins.push(thins);
            self.gives.push(gives);
            self.rooms[n] = [now, widens];
        }
        self.changing = led && (self.ways[self.elements.clone()].iter().any(|[_, gain]| gain.iter().any(|&by| by != 0.0))
            || self.rooms[self.nodes.clone()].iter().any(|&[_, by]| by != 0.0));
        self.turns.clear();
        if !led {
            self.turns.resize(self.walls.len(), [1.0; PAIR]);
            self.fades = [1.0; PAIR];
            self.drops.iter_mut().for_each(|by| by.fill(0.0));
            return;
        }
        let went = |[was, before]: [f64; PAIR], now: f64, after: &mut f64| -> f64 {
            let factor = if before != 0.0 { *after / before * (was / now) } else { was / now };
            *after = before * (now / was);
            part(factor)
        };
        let (first, springs) = (model.fe_edges + model.walls.first, model.walls.acoustic);
        for w in self.walls.clone() {
            let (e, to) = (first + w, springs + w);
            let [inertance, momentum, compliance, content] = if stood.1.contains(&w) { self.yielding[w - stood.1.start] } else { [model.mu[e], model.pi[e], model.mp[to], model.q[to]] };
            self.turns.push([went([inertance, momentum], model.mu[e], &mut model.pi[e]), went([compliance, content], model.mp[to], &mut model.q[to])]);
        }
        for (w, e) in model.radiation.into_iter().enumerate() {
            self.fades[w] = went(self.ends[w], model.mu[e], &mut model.pi[e]);
        }
        for (drops, now) in self.drops.iter_mut().zip([&mut model.join_c, &mut model.join_back]) {
            for (by, now) in drops.iter_mut().zip(now) {
                let stood = *by;
                *by = (*now - stood) * share;
                *now = stood;
            }
        }
    }

    /// The passages the glottis and the open air face laid as `laid`, led there from where the last laying left them where that one has `sounded`.
    pub(super) fn face(&mut self, laid: [[f64; PAIR]; PAIR], sounded: bool) {
        let share = if sounded { 1.0 / self.steps as f64 } else { 0.0 };
        self.faces = std::array::from_fn(|i| std::array::from_fn(|j| [laid[i][j], (laid[i][j] - self.faces[i][j][0]) * share]));
    }

    /// Those passages as wide as they are at this step.
    pub(super) fn facing(&self) -> [[f64; PAIR]; PAIR] {
        self.faces.map(|faces| faces.map(|[laid, gains]| laid - self.left as f64 * gains))
    }

    /**
        The air the walls displaced since the last laying (`displaced`, cm^3), as its steps are to displace it, `now` the first of
        them: a rate that goes on from the last laying's without a jump, by a parabola, and gives over its steps the
        whole of it. Its rate at their end is told from the two layings' mean rates, as a straight line through the
        middles of their steps gives it. Nothing where `steps` is none. Of the nodes that move: the others' walls stand. */
    fn displace(&mut self, displaced: &mut [f64], now: &mut [f64], steps: usize) {
        if steps == 0 {
            displaced.fill(0.0);
            now.fill(0.0);
            return;
        }
        let n = steps as f64;
        let (share, ahead) = (1.0 / n, n / (self.steps as f64 + n));
        let bulge = 1.0 / (n / SIX + share / (TWO * SIX));
        let nodes = self.nodes.clone();
        let rates = self.mean[nodes.clone()].iter_mut().zip(&mut self.end[nodes.clone()]).zip(self.more[nodes.clone()].iter_mut().zip(&mut self.bends[nodes.clone()]));
        for ((displaced, now), ((was, end), (more, bends))) in displaced[nodes.clone()].iter_mut().zip(&mut now[nodes]).zip(rates) {
            let displaced = std::mem::take(displaced);
            let mean = displaced * share;
            let (from, to) = (*end, mean + (mean - *was) * ahead);
            let bent = (displaced - n * HALF * (from + to)) * bulge;
            let (along, across) = ((to - from + bent) * share, -bent * share * share);
            *now = from + HALF * along + HALF * HALF * across;
            (*more, *bends) = (along + TWO * across, TWO * across);
            (*was, *end) = (mean, to);
        }
    }

    /**
        A step on from where the last one stood: its passages and its rooms as wide as they are at this one, and its share of
        what the laying it stands on did. `first` where it is the laying's own step. The answers stand between steps
        where neither the elements nor their nodes change. Each gather restores the joined nodes before adding to them. */
    pub(super) fn go_on(&mut self, model: &mut PassiveModel, tree: &mut Tree, moved: &mut [f64], first: bool) {
        self.left = if first { self.steps } else { self.left } - 1;
        if first || self.changing {
            let left = -(self.left as f64);
            let elements = self.elements.clone();
            for ((stands, mass), [laid, gains]) in tree.stands[elements.clone()].iter_mut().zip(&mut tree.mass[elements.clone()]).zip(&self.ways[elements.clone()]) {
                *stands = std::array::from_fn(|i| fused(left, gains[i], laid[i]));
                *mass = 1.0 / stands[0];
            }
            for (mp, &[laid, gains]) in model.mp[self.nodes.clone()].iter_mut().zip(&self.rooms[self.nodes.clone()]) {
                *mp = fused(left, gains, laid);
            }
            tree.answer(model, elements);
        }
        if self.steps == 1 {
            return;
        }
        let (edges, springs) = (model.fe_edges + model.walls.first, model.walls.acoustic);
        tree.slow(self.elements.clone(), &self.slows);
        for ((q, thins), gives) in model.q[self.nodes.clone()].iter_mut().zip(&self.thins).zip(&self.gives) {
            *q = *q * thins + gives;
        }
        let walls = model.pi[edges + self.walls.start..edges + self.walls.end].iter_mut().zip(&mut model.q[springs + self.walls.start..springs + self.walls.end]);
        for ((momentum, content), turns) in walls.zip(&self.turns) {
            (*momentum, *content) = (*momentum * turns[0], *content * turns[1]);
        }
        for (e, fades) in model.radiation.into_iter().zip(self.fades) {
            model.pi[e] *= fades;
        }
        for (drops, now) in self.drops.iter().zip([&mut model.join_c, &mut model.join_back]) {
            now.iter_mut().zip(drops).for_each(|(now, by)| *now += by);
        }
        if !first {
            let nodes = self.nodes.clone();
            for ((moved, more), bends) in moved[nodes.clone()].iter_mut().zip(&mut self.more[nodes.clone()]).zip(&self.bends[nodes]) {
                *moved += *more;
                *more += bends;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The answers left standing for still walls give every step of answering again, even across a move.
    #[test]
    fn still_walls_answer_once_between_moves() {
        use crate::v24::passive::frequency::tests::{still_tube, OPEN_GLOTTIS_CM2};
        for law in ["fitted", "zk", "2.4"] {
            let (mut model, mut k, _) = still_tube(law, "implicit", OPEN_GLOTTIS_CM2);
            model.set_rate(AUDIO_SAMPLING_RATE_HZ as f64);
            model.set_sampled(true);
            model.set_pressure_source(1e-6, tube::FIRST_TRACHEA_SECTION as i32);
            let mut again = model.clone();
            for i in 0..160 {
                k.stands = if i % 8 == 0 { 8 } else { 0 };
                if i == 32 || i == 80 {
                    k.area[tube::FIRST_MOUTH_SECTION] *= 1.1;
                }
                again.sampling.as_mut().unwrap().led.changing = true;
                let a = model.proceed_time_step_with(&k);
                let b = again.proceed_time_step_with(&k);
                let led = &model.sampling.as_ref().unwrap().led;
                assert_eq!(led.changing, (32..40).contains(&i) || (80..88).contains(&i));
                assert_eq!(a.total.to_bits(), b.total.to_bits());
                for (a, b) in [(&model.q, &again.q), (&model.pi, &again.pi), (&model.u, &again.u)] {
                    assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()), "{law} at {i}");
                }
            }
            assert!(model.u.iter().any(|&x| x != 0.0));
        }
    }

    /**
        The air the walls displace is given whole and without a jump: a volume that swells and shrinks as a frame's
        spline has it (a tenth of a second of 3 and of 11 cycles a second), laid as unevenly as a sentence's frames
        ask, one to four steps at a time. All its steps together give what it changed by, to rounding; and each of them,
        past the first layings, what it changes by over its own sample, within a thousandth of the most it ever does. */
    #[test]
    fn what_the_walls_displace_is_given_whole_and_without_a_jump() {
        const STEPS: usize = 4800;
        const WITHIN: f64 = 1e-3;
        let volume = |step: usize| {
            let t = step as f64 / AUDIO_SAMPLING_RATE_HZ as f64;
            (2.0 * PI * 3.0 * t).sin() + 0.2 * (2.0 * PI * 11.0 * t).cos()
        };
        let rate = vec![0.0];
        let (mut led, mut now) = (Led { nodes: 0..1, mean: rate.clone(), end: rate.clone(), more: rate.clone(), bends: rate, ..Led::default() }, [0.0]);
        let (mut step, mut whole, mut apart, mut most) = (0, 0.0, 0.0f64, 0.0f64);
        for steps in [4, 4, 1, 1, 3, 2, 4, 1, 4, 3].into_iter().cycle() {
            if step + steps > STEPS {
                break;
            }
            led.displace(&mut [volume(step + steps) - volume(step)], &mut now, steps);
            led.steps = steps;
            for within in 0..steps {
                if within > 0 {
                    now[0] += led.more[0];
                    led.more[0] += led.bends[0];
                }
                let asked = volume(step + within + 1) - volume(step + within);
                (whole, most) = (whole + now[0], most.max(asked.abs()));
                if step > 40 {
                    apart = apart.max((now[0] - asked).abs());
                }
            }
            step += steps;
        }
        let asked = volume(step) - volume(0);
        println!("the whole {:.1e} of itself off, a step {:.1e} of the most", (whole / asked - 1.0).abs(), apart / most);
        assert!((whole / asked - 1.0).abs() < 1e-11, "{whole} given of {asked}");
        assert!(apart < WITHIN * most, "a step {apart} from what it changes by, of {most} at the most");
    }
}
