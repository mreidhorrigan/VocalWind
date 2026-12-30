/*
    VocalTractLab 2.4's virtual EMA points (VocalTract.cpp: setDefaultEmaPoints, getEmaPointCoord,
    getEmaSurfaceVertexRange) and a gestural score's traces of them (Synthesizer.cpp: gesturalScoreToEmaTrajectories):
    the points electromagnetic articulography glues to a speaker's tongue, lips and jaw, read off the tract's surfaces,
    so that the tract's movements can be held to measured speakers'. 2.4 keeps its points in the tract, set when it is
    made and read from no file; the port keeps them beside it. Ported value for value
    (research/VOCALTRACTLAB_PORT_LEDGER.md, row 5; test/audio/vocaltract.test.mjs, the articulatory traces). */
use super::gestural::{params_at, Curves, GesturalScore};
use super::glottis::Glottis2025;
use super::synth_frequency::format_g;
use super::tract::{VocalTract, LOWER_COVER, LOWER_LIP, NUM_LIP_POINTS, NUM_LOWER_COVER_RIBS, TONGUE, UPPER_COVER, UPPER_LIP};
use crate::geometry::P3;
use std::io::{self, Write};

/// The surfaces an EMA point is read from, in the C++'s order (EmaSurface).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EmaSurface {
    Tongue,
    UpperCover,
    LowerCover,
    UpperLip,
    LowerLip,
}

/// Every surface, in that order.
pub const EMA_SURFACES: [EmaSurface; 5] = [EmaSurface::Tongue, EmaSurface::UpperCover, EmaSurface::LowerCover, EmaSurface::UpperLip, EmaSurface::LowerLip];

/// An EMA point: its name, its surface and its vertex there -- a rib of the tongue or of a cover, a rib point of a lip.
#[derive(Clone, Debug, PartialEq)]
pub struct EmaPoint {
    pub name: String,
    pub surface: EmaSurface,
    pub vertex_index: i32,
}

/**
    The rate a score's traces are read at (Hz) and the significant digits each value is written with (its stream's
    precision). */
pub const EMA_SAMPLING_RATE_HZ: f64 = 200.0;
const EMA_DIGITS: usize = 8;
/// The tongue's three points by their ribs: its back, its middle and its tip.
const TONGUE_POINTS: [(&str, i32); 3] = [("TB", 10), ("TM", 20), ("TT", 30)];

/**
    setDefaultEmaPoints: the tongue's three, the upper and the lower lip's front edges and the jaw (the lower cover's
    last rib). */
pub fn default_ema_points() -> Vec<EmaPoint> {
    let point = |name: &str, surface, vertex_index| EmaPoint { name: name.to_string(), surface, vertex_index };
    let mut points: Vec<EmaPoint> = TONGUE_POINTS.iter().map(|&(name, rib)| point(name, EmaSurface::Tongue, rib)).collect();
    points.push(point("UL", EmaSurface::UpperLip, NUM_LIP_POINTS as i32 - 1));
    points.push(point("LL", EmaSurface::LowerLip, NUM_LIP_POINTS as i32 - 1));
    points.push(point("JAW", EmaSurface::LowerCover, NUM_LOWER_COVER_RIBS as i32 - 1));
    points
}

include!(concat!(env!("OUT_DIR"), "/tract-ema.rs"));

/** The six places an articulograph follows, by plain names: on the tongue where its coils are glued (acoustics/tract.json
    `articulograph`), the lips and the jaw where 2.4 has them. */
pub fn coils() -> Vec<EmaPoint> {
    let named = |p: EmaPoint| {
        let (name, rib) = match p.name.as_str() {
            "TB" => ("tongue back", COIL_BACK_RIB),
            "TM" => ("tongue middle", COIL_MIDDLE_RIB),
            "TT" => ("tongue tip", COIL_TIP_RIB),
            "UL" => ("upper lip", p.vertex_index),
            "LL" => ("lower lip", p.vertex_index),
            _ => ("jaw", p.vertex_index),
        };
        EmaPoint { name: name.to_string(), vertex_index: rib, ..p }
    };
    default_ema_points().into_iter().map(named).collect()
}

/// An index held to a surface's count, as 2.4 holds it.
fn held(i: i32, count: usize) -> usize {
    i.clamp(0, count as i32 - 1) as usize
}

impl VocalTract {
    /**
        getEmaPointCoord: the point as the tract stands -- a tongue's or a cover's on its rib, at the middle point across
        it; a lip's on its middle rib, at its point -- its index held to the surface. 2.4 reads the covers and the lips
        on their two-sided surfaces, each the one-sided one and its mirror across the midsagittal plane (calcSurfaces);
        their middle is the one-sided surface's edge, written twice, the mirror's write, its z negated, the last. */
    pub fn ema_point_coord(&self, p: &EmaPoint) -> P3 {
        let edge_mirrored = |surface: usize, rib: usize, rib_point: usize| {
            let mut q = self.surface[surface].get(rib, rib_point);
            q.z = -q.z;
            q
        };
        match p.surface {
            EmaSurface::Tongue => {
                let s = &self.surface[TONGUE];
                s.get(held(p.vertex_index, s.num_ribs), s.num_rib_points / 2)
            }
            EmaSurface::UpperCover | EmaSurface::LowerCover => {
                let k = if p.surface == EmaSurface::UpperCover { UPPER_COVER } else { LOWER_COVER };
                let s = &self.surface[k];
                edge_mirrored(k, held(p.vertex_index, s.num_ribs), s.num_rib_points - 1)
            }
            EmaSurface::UpperLip | EmaSurface::LowerLip => {
                let k = if p.surface == EmaSurface::UpperLip { UPPER_LIP } else { LOWER_LIP };
                let s = &self.surface[k];
                edge_mirrored(k, s.num_ribs - 1, held(p.vertex_index, s.num_rib_points))
            }
        }
    }

    /**
        getEmaSurfaceVertexRange: the least and the greatest index a point on that surface takes (its ribs, or a lip's
        rib points). */
    pub fn ema_surface_vertex_range(&self, surface: EmaSurface) -> (i32, i32) {
        let s = &self.surface[match surface {
            EmaSurface::Tongue => TONGUE,
            EmaSurface::UpperCover => UPPER_COVER,
            EmaSurface::LowerCover => LOWER_COVER,
            EmaSurface::UpperLip => UPPER_LIP,
            EmaSurface::LowerLip => LOWER_LIP,
        }];
        let count = if matches!(surface, EmaSurface::UpperLip | EmaSurface::LowerLip) { s.num_rib_points } else { s.num_ribs };
        (0, count as i32 - 1)
    }
}

/**
    gesturalScoreToEmaTrajectories: the points' traces through the score, EMA_SAMPLING_RATE_HZ, each frame's time and
    each point's x and y (cm) on a line, after 2.4's header -- its curves read there, the tract laid -- written as 2.4
    writes them. The tract left as found (its parameters laid again). 2.4's word of having finished is not written. */
pub fn gestural_score_to_ema_trajectories(score: &GesturalScore, vt: &mut VocalTract, glottis: &Glottis2025, points: &[EmaPoint], out: &mut impl Write) -> io::Result<()> {
    let mut line = String::from("time[s] ");
    for p in points {
        line.push_str(&format!("{0}-x[cm] {0}-y[cm] ", p.name));
    }
    writeln!(out, "{line}")?;
    let curves = score.curves(vt, glottis);
    for (frame, places) in places(score, &curves, vt, points).iter().enumerate() {
        line.clear();
        line.push_str(&format_g(frame as f64 / EMA_SAMPLING_RATE_HZ, EMA_DIGITS));
        line.push(' ');
        for v in places {
            line.push_str(&format_g(*v, EMA_DIGITS));
            line.push(' ');
        }
        writeln!(out, "{line}")?;
    }
    Ok(())
}

/**
    Where the points are through a score as its curves move the tract, EMA_SAMPLING_RATE_HZ from its beginning: each
    frame every point's x (to the front) and y (up) in turn, cm. The tract left as found. */
pub fn places(score: &GesturalScore, curves: &Curves, tract: &mut VocalTract, points: &[EmaPoint]) -> Vec<Vec<f64>> {
    let old: Vec<f64> = tract.param.iter().map(|p| p.x).collect();
    let frames = (score.duration_s() * EMA_SAMPLING_RATE_HZ) as i64;
    let mut at = |frame: i64| {
        tract.calculate(&params_at(curves, frame as f64 / EMA_SAMPLING_RATE_HZ).0);
        points.iter().map(|p| tract.ema_point_coord(p)).flat_map(|q| [q.x, q.y]).collect()
    };
    let places = (0..frames.max(0)).map(&mut at).collect();
    tract.calculate(&old);
    places
}
