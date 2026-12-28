/*
    VocalWind's network counted (research/VOCALWIND_REDUCTION_PLAN.md, "Stages" 1): its parts, those whose walls move as
    the tract speaks apart from those that stand, and the values each one's steps carry. */
use super::super::{duct_of, wall_moves, Kind, THERMAL_N};
use super::{PassiveModel, DIFFUSIVE_N, LUNGS};
use crate::v24::tube;
use musebots_registry::arithmetic::{PAIR, TRIPLE};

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
        self.pressures + self.flows + self.layers + PAIR * self.walls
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
        let viscous = if self.viscous_layer { PAIR * DIFFUSIVE_N } else { 0 };
        for (e, el) in self.elements.iter().enumerate() {
            let part = part_of(el.section);
            let thermal = if self.thermal_live() { (0..TRIPLE).filter(|m| self.ty[TRIPLE * e + m] != 0.0).count() * THERMAL_N } else { 0 };
            let fresh = taken(&mut of, &el.nodes, part);
            let count = counted(&mut parts, part);
            (count.elements, count.pressures, count.flows, count.layers) = (count.elements + 1, count.pressures + fresh, count.flows + PAIR, count.layers + viscous + thermal);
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
