/*
    A VocalTractLab 2.4 speaker file (JD2, M01, W02): its vocal tract (src/v24/tract.rs), its selected glottis, the
    "Geometric glottis 2025" (src/v24/glottis.rs), and its "Triangular glottis", the folds moved by the air
    (src/v24/masses.rs), where it has one -- 2019's not ported. */
use super::glottis::{Glottis2025, CHINK_AREA, FLUTTER, FREQUENCY, LOWER_END_X, PRESSURE, UPPER_END_X};
use super::masses::{Masses, NAMES, NUM_STATIC_PARAMS, TRIANGULAR_NEUTRAL_CHINK_CM2, TRIANGULAR_NEUTRAL_F0_HZ, TRIANGULAR_NEUTRAL_LOWER_REST_CM, TRIANGULAR_NEUTRAL_PRESSURE_DPA, TRIANGULAR_NEUTRAL_UPPER_REST_CM, TRIANGULAR_OWN_FLUTTER_PERCENT};
use super::tract::VocalTract;
use crate::xml::{self, Node};

/**
    The triangular glottis's control parameters in its shapes, in its order: f0, pressure, the lower and upper rest
    displacements, the arytenoid area, the aspiration strength. */
const TRIANGULAR_CONTROLS: usize = 6;
/**
    Where each of them goes among the geometric glottis's nine (None: the aspiration strength, which 2.4's acoustics
    never read). */
const INTO_NINE: [Option<usize>; TRIANGULAR_CONTROLS] = [Some(FREQUENCY), Some(PRESSURE), Some(LOWER_END_X), Some(UPPER_END_X), Some(CHINK_AREA), None];

/**
    A speaker file's "Triangular glottis": its masses, their static parameters the file's, and its shapes and its
    controls' neutral values laid into the geometric glottis's nine controls (`INTO_NINE`) -- the three the masses do
    not read (the phase lag, the relative amplitude, the pulse shape) at the geometric glottis's neutral values, the
    flutter at the triangular glottis's own (TRIANGULAR_OWN_FLUTTER_PERCENT). Its neutral values are the model's own
    (TRIANGULAR_NEUTRAL_F0_HZ to TRIANGULAR_NEUTRAL_CHINK_CM2, TriangularGlottis.cpp's), which 2.4 keeps whatever the
    file says, or a `default` the file gives, as the geometric glottis's are read (Glottis2025::from_xml); a shape
    starts from them where it leaves a control out, as 2.4's do. Its shapes rest the folds where its masses voice as
    their names say: its modal 0.0074 and 0.0067 cm apart, where on the masses the geometric glottis's modal 0.04 is a
    breathy voice; and its neutral 0.01 cm with no chink, where the geometric glottis's 0.02 and 0.03 cm2 breathe. */
#[derive(Clone, Debug)]
pub struct Triangular {
    pub masses: Masses,
    pub shapes: Vec<(String, Vec<f64>)>,
    pub neutral: Vec<f64>,
}

#[derive(Clone)]
pub struct Speaker {
    pub tract: VocalTract,
    pub glottis: Glottis2025,
    pub triangular: Option<Triangular>,
    pub root: Node,
}

impl Triangular {
    /// The block `node` read beside the geometric glottis `geometric` (whose neutral values the shapes start from).
    pub fn from_xml(node: &Node, geometric: &Glottis2025) -> Result<Triangular, String> {
        let masses = Masses::from_xml(node)?;
        let mut neutral: Vec<f64> = geometric.control.iter().map(|p| p.neutral).collect();
        neutral[FLUTTER] = TRIANGULAR_OWN_FLUTTER_PERCENT;
        for (k, v) in [(FREQUENCY, TRIANGULAR_NEUTRAL_F0_HZ), (PRESSURE, TRIANGULAR_NEUTRAL_PRESSURE_DPA), (LOWER_END_X, TRIANGULAR_NEUTRAL_LOWER_REST_CM), (UPPER_END_X, TRIANGULAR_NEUTRAL_UPPER_REST_CM), (CHINK_AREA, TRIANGULAR_NEUTRAL_CHINK_CM2)] {
            neutral[k] = v;
        }
        let into = |index: usize, what: &str| INTO_NINE.get(index).copied().ok_or_else(|| format!("the triangular glottis's {what}: its parameter {index} out of range"));
        if let Some(list) = node.child("control_params") {
            for p in list.children_named("param") {
                if let (Some(k), Some(_)) = (into(p.num("index")? as usize, "controls")?, p.attr("default")) {
                    neutral[k] = p.num("default")?;
                }
            }
        }
        let mut shapes = Vec::new();
        if let Some(list) = node.child("shapes") {
            for s in list.children_named("shape") {
                let name = s.attr("name").filter(|n| !n.is_empty()).ok_or("a triangular glottis's shape without a name")?;
                let mut values = neutral.clone();
                for c in s.children_named("control_param") {
                    if let Some(k) = into(c.num("index")? as usize, &format!("shape {name}"))? {
                        values[k] = c.num("value")?;
                    }
                }
                shapes.push((name.to_string(), values));
            }
        }
        Ok(Triangular { masses, shapes, neutral })
    }

    /**
        Laid on a geometric glottis: its masses attached (Glottis2025::attach_masses, which widens the controls' ranges
        to the triangular glottis's), its shapes in place of the glottis's own, and its controls at its neutral values. */
    pub fn lay_on(&self, glottis: &mut Glottis2025) {
        glottis.attach_masses(self.masses.clone());
        glottis.shapes = self.shapes.clone();
        for (p, &v) in glottis.control.iter_mut().zip(&self.neutral) {
            p.neutral = v;
            p.x = v;
        }
        glottis.calc_geometry();
    }
}

impl Speaker {
    pub fn parse(text: &str) -> Result<Speaker, String> {
        let root = xml::parse(text)?;
        if root.name != "speaker" {
            return Err(format!("<{}>: not a speaker file", root.name));
        }
        let tract = VocalTract::from_xml(root.child("vocal_tract_model").ok_or("no vocal tract")?)?;
        let models = root.child("glottis_models").ok_or("no glottis models")?;
        let selected = models.children.iter().find(|m| m.attr("selected").map(|s| s.trim() == "1").unwrap_or(false)).or_else(|| models.children.first()).ok_or("no glottis model")?;
        let kind = selected.attr("type").unwrap_or("");
        if kind != "Geometric glottis 2025" {
            return Err(format!("its selected glottis is the {kind}: only 2.4's Geometric glottis 2025 is ported"));
        }
        let glottis = Glottis2025::from_xml(selected)?;
        let triangular = match models.children.iter().find(|m| m.attr("type") == Some("Triangular glottis")) {
            Some(block) => Some(Triangular::from_xml(block, &glottis)?),
            None => None,
        };
        Ok(Speaker { tract, glottis, triangular, root })
    }

    pub fn read(path: &str) -> Result<Speaker, String> {
        Speaker::parse(&std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?)
    }
}

/// The short names, in a speaker file, of what the laid glottis has of its folds at rest: their length (cm), their F0 (Hz).
const FOLDS_AT_REST: [&str; 2] = ["rest_length", "rest_f0"];

fn set_value(param: &mut Node, value: f64) {
    let value = value.to_string();
    match param.attributes.iter_mut().find(|(k, _)| k == "value") {
        Some((_, v)) => *v = value,
        None => param.attributes.push(("value".into(), value)),
    }
}

/**
    A speaker file's folds at rest made a singer's (src/singers.rs `Chorister`): the length (cm) and the F0 (Hz) `rest`
    of each of its laid glottises. The folds the engine moves by the air take their size from that length
    (src/v24/setup.rs `lay_body`), so that a file without it sings on its speaker's folds. */
pub fn set_folds_at_rest(root: &mut Node, rest: [f64; FOLDS_AT_REST.len()]) -> Result<(), String> {
    let models = root.children.iter_mut().filter(|c| c.name == "glottis_models").flat_map(|m| &mut m.children);
    let lists = models.flat_map(|glottis| &mut glottis.children).filter(|c| c.name == "static_params");
    let mut given = 0;
    for param in lists.flat_map(|list| &mut list.children) {
        if let Some(k) = FOLDS_AT_REST.iter().position(|name| param.attr("abbr") == Some(name)) {
            set_value(param, rest[k]);
            given += 1;
        }
    }
    if given < rest.len() {
        return Err(format!("no glottis with the static parameters {}", FOLDS_AT_REST.join(" and ")));
    }
    Ok(())
}

/**
    A speaker file's "Triangular glottis" given the static parameters `statics` (each by its index, its name checked):
    a singer's masses (src/singers.rs `masses_statics`), carried in its file wherever the file goes. */
pub fn set_triangular_statics(root: &mut Node, statics: &[f64; NUM_STATIC_PARAMS]) -> Result<(), String> {
    let block = root
        .children
        .iter_mut()
        .find(|c| c.name == "glottis_models")
        .and_then(|m| m.children.iter_mut().find(|g| g.attr("type") == Some("Triangular glottis")))
        .ok_or("no Triangular glottis")?;
    let list = block.children.iter_mut().find(|c| c.name == "static_params").ok_or("a Triangular glottis without its static parameters")?;
    let mut given = [false; NUM_STATIC_PARAMS];
    for p in list.children.iter_mut().filter(|p| p.name == "param") {
        let index = p.num("index")? as usize;
        let (own, name) = (NAMES.get(index).ok_or_else(|| format!("the triangular glottis's static parameter {index} out of range"))?, p.attr("name").unwrap_or(""));
        if *own != name {
            return Err(format!("the triangular glottis's static parameter {index} is '{name}', not '{own}'"));
        }
        set_value(p, statics[index]);
        given[index] = true;
    }
    match given.iter().position(|g| !g) {
        Some(index) => Err(format!("the Triangular glottis's static parameters leave out {}", NAMES[index])),
        None => Ok(()),
    }
}
