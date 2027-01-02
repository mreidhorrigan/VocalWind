/*
    The tract's exports: VocalTract.cpp's exportCrossSections, exportTractContourTxt, exportTractContourSvg (with
    addRibsSvg and addRibPointsSvg), getCutVector and saveAsObjFile (one-sided), and Surface.cpp's saveAsObjFile, in
    VocalTractLab 2.4's backend -- each file's text as the C++ writes it, byte for byte, handed back for its caller to
    write: a double as a C++ stream writes one at its default six significant digits (`format_g`), and sprintf's
    "%2.4f" where the drawing uses it. What they are for: the engine's tract handed to a solver of the field in three
    dimensions (research/VOCALWIND_DEEPER_MODELS.md, 3.2), its surfaces to any other as a mesh, and drawn
    (research/VOCALTRACTLAB_PORT_LEDGER.md, row 4). Its numbers: acoustics/tract.json `exports`. */
use super::sections::cross_section_of;
use super::synth_frequency::format_g;
use super::tract::{
    CenterLinePoint, VocalTract, EPIGLOTTIS, INVALID_PROFILE_SAMPLE, LEFT_COVER, LOWER_COVER, LOWER_LIP, LOWER_TEETH,
    NUM_CENTERLINE_POINTS, NUM_LARYNX_RIBS, NUM_PHARYNX_RIBS, NUM_PROFILE_SAMPLES, NUM_THROAT_RIBS, NUM_VELUM_RIBS,
    PROFILE_LENGTH, PROFILE_SAMPLE_LENGTH, TONGUE, UPPER_COVER, UPPER_LIP, UPPER_TEETH, UVULA,
};
use crate::geometry::{p2, P2, P3};
use crate::surface::{Normals, Surface, STANDARD_CREASE_ANGLE_DEGREE};
use std::fmt::Write;

include!(concat!(env!("OUT_DIR"), "/tract-v24-exports.rs"));

/// The digits a C++ stream writes a double with unless told otherwise.
const STREAM_DIGITS: usize = 6;
/// The drawing's decimals ("%2.4f").
const SVG_DECIMALS: usize = 4;
/// What the drawing holds (exportTractContourSvg's own choices): the teeth, and not every rib of the covers.
const INCLUDE_TEETH: bool = true;
const INCLUDE_RIBS: bool = false;
/**
    The tract's mesh as saveAsObjFile writes it one-sided (saveBothSides false): its surfaces in order, each one's group
    and material, the right cover none. */
const MESH_SURFACES: [(Option<usize>, &str, &str); 11] = [
    (Some(TONGUE), "TONGUE", "TONGUE_MTL"),
    (Some(UPPER_TEETH), "UPPER TEETH", "TEETH_MTL"),
    (Some(LOWER_TEETH), "LOWER TEETH", "TEETH_MTL"),
    (Some(UPPER_LIP), "UPPER LIP", "LIP_MTL"),
    (Some(LOWER_LIP), "LOWER LIP", "LIP_MTL"),
    (Some(UPPER_COVER), "UPPER COVER", "COVER_MTL"),
    (Some(LOWER_COVER), "LOWER COVER", "COVER_MTL"),
    (Some(LEFT_COVER), "LEFT COVER", "COVER_MTL"),
    (None, "RIGHT COVER", "COVER_MTL"),
    (Some(EPIGLOTTIS), "EPIGLOTTIS", "COVER_MTL"),
    (Some(UVULA), "UVULA", "COVER_MTL"),
];
/// The surfaces whose crease angles the tract sets (EXPORT_CREASE_ANGLES_DEG, in this order).
const CREASE_SURFACES: [usize; 10] = [UPPER_COVER, LOWER_COVER, UPPER_TEETH, LOWER_TEETH, UPPER_LIP, LOWER_LIP, TONGUE, LEFT_COVER, EPIGLOTTIS, UVULA];
/**
    The left cover's vertices that take the upper cover's normal where the velum meets it, and those that take the lower
    cover's at the throat's end (saveAsObjFile's "normals at the edge of the filling surfaces"), each a rib and a point. */
const FILL_EDGE_UPPER: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1)];
const FILL_EDGE_LOWER: [(usize, usize); 2] = [(1, 2), (1, 3)];
/// The materials' transparencies (transTeeth, transLip, transCover).
const TRANSPARENCY_TEETH: f64 = 0.5;
const TRANSPARENCY_LIP: f64 = 0.6;
const TRANSPARENCY_COVER: f64 = 0.4;
/// The material file's lines before each transparency, as the C++ writes them.
const MATERIALS: [(&str, Option<f64>); 4] = [
    ("newmtl TONGUE_MTL\nKa 1.0 0.5 0.5\nKd 1.0 0.5 0.5\nKs 1.0 1.0 1.0\nNs 50\nd 1.0\n", None),
    ("newmtl TEETH_MTL\nKa 1.0 1.0 1.0\nKd 0.9 0.9 0.9\nKs 1.0 1.0 1.0\nNs 50\n", Some(TRANSPARENCY_TEETH)),
    ("newmtl LIP_MTL\nKa 1.0 0.6 0.6\nKd 1.0 0.6 0.6\nKs 1.0 1.0 1.0\nNs 50\n", Some(TRANSPARENCY_LIP)),
    ("newmtl COVER_MTL\nKa 0.5 0.5 0.5\nKd 0.8 0.8 0.8\nKs 1.0 1.0 1.0\nNs 50\n", Some(TRANSPARENCY_COVER)),
];

/// A double as the C++'s stream writes it.
fn g(x: f64) -> String {
    format_g(x, STREAM_DIGITS)
}

/// Points of the drawing as addRibPointsSvg and addRibsSvg write them: "%2.4f %2.4f " of x and -y, scaled.
fn svg_point(out: &mut String, x: f64, y: f64) {
    write!(out, "{:2.*} {:2.*} ", SVG_DECIMALS, x * EXPORT_SVG_UNITS_PER_CM, SVG_DECIMALS, -y * EXPORT_SVG_UNITS_PER_CM)
        .expect("a string takes it");
}

/// addRibPointsSvg: one rib's points from the first to the last asked, either way; nothing where one is out of range.
fn add_rib_points_svg(out: &mut String, s: &Surface, rib: i32, first_rib_point: i32, last_rib_point: i32) {
    let (ribs, points) = (s.num_ribs as i32, s.num_rib_points as i32);
    if rib < 0 || rib >= ribs || first_rib_point < 0 || first_rib_point >= points || last_rib_point < 0 || last_rib_point >= points {
        return;
    }
    let order: Box<dyn Iterator<Item = i32>> = if last_rib_point >= first_rib_point {
        Box::new(first_rib_point..=last_rib_point)
    } else {
        Box::new((last_rib_point..=first_rib_point).rev())
    };
    for i in order {
        let p = s.get(rib as usize, i as usize);
        svg_point(out, p.x, p.y);
    }
}

/// addRibsSvg: one rib point's place on the ribs from the first to the last asked, either way.
fn add_ribs_svg(out: &mut String, s: &Surface, first_rib: i32, last_rib: i32, rib_point: i32) {
    let (ribs, points) = (s.num_ribs as i32, s.num_rib_points as i32);
    if rib_point < 0 || rib_point >= points || first_rib < 0 || first_rib >= ribs || last_rib < 0 || last_rib >= ribs {
        return;
    }
    let order: Box<dyn Iterator<Item = i32>> = if last_rib >= first_rib {
        Box::new(first_rib..=last_rib)
    } else {
        Box::new((last_rib..=first_rib).rev())
    };
    for i in order {
        let p = s.get(i as usize, rib_point as usize);
        svg_point(out, p.x, p.y);
    }
}

/// The vertices' lines of a mesh ("v  x  y  z"), then their normals' ("vn  x  y  z"), as both saveAsObjFiles write them.
fn mesh_vertices(out: &mut String, s: &Surface) {
    for p in &s.coord {
        writeln!(out, "v  {}  {}  {}", g(p.x), g(p.y), g(p.z)).expect("a string takes it");
    }
}
fn mesh_normals(out: &mut String, s: &Surface, normals: &Normals) {
    for i in 0..s.coord.len() {
        let n = normals.get(i / s.num_rib_points, i % s.num_rib_points);
        writeln!(out, "vn  {}  {}  {}", g(n.x), g(n.y), g(n.z)).expect("a string takes it");
    }
}
/// A mesh's triangles ("f  a//a  b//b  c//c"), each vertex numbered from the first given and its normal by the same.
fn mesh_faces(out: &mut String, s: &Surface, first: usize) {
    for t in 0..s.num_triangles() {
        let [a, b, c] = s.triangle(t).map(|v| first + v);
        writeln!(out, "f  {a}//{a}  {b}//{b}  {c}//{c}").expect("a string takes it");
    }
}

/**
    Surface.cpp's saveAsObjFile: a surface as a Wavefront .obj, with the normals given (calculateNormals', or as moved
    since): its vertices, their normals, its triangles numbered from 1, and an empty line. */
pub fn surface_mesh(s: &Surface, normals: &Normals) -> String {
    let mut out = String::new();
    mesh_vertices(&mut out, s);
    mesh_normals(&mut out, s, normals);
    mesh_faces(&mut out, s, 1);
    out.push('\n');
    out
}

/**
    The tract's mesh's material file, as saveAsObjFile writes it beside the mesh: the tongue opaque, the teeth, lips and
    covers each with its transparency. */
pub fn mesh_materials() -> String {
    let mut out = String::new();
    for (lines, transparency) in MATERIALS {
        out.push_str(lines);
        if let Some(t) = transparency {
            writeln!(out, "Tf {} {} {}", g(t), g(t), g(t)).expect("a string takes it");
        }
    }
    out
}

/**
    The material file's path and the name the mesh calls it by, for a mesh written to `file_name`, as saveAsObjFile
    makes them: the mesh's path with its last three letters "mtl", and its name after the last separator ('/', else
    '\\'); with no separator, the mesh's own path, unchanged (the C++'s). */
pub fn mesh_material_names(file_name: &str) -> (String, String) {
    let mut long = file_name.as_bytes().to_vec();
    let n = long.len();
    if n > 3 {
        long[n - 3..].copy_from_slice(b"mtl");
    }
    let long = String::from_utf8_lossy(&long).into_owned();
    let short = match long.rfind('/').or_else(|| long.rfind('\\')) {
        Some(l) => long[l + 1..].to_string(),
        None => file_name.to_string(),
    };
    (long, short)
}

/**
    A cross-section's contour as VocalTractLab3D's solver takes one (VocalTract::vtl3d_contours): the point and
    normal it is across, its polygon (cm: across the tract, and along the normal from the point), the area the
    profiles give the section before the polygon is made of them (cross_section_of), beside which the polygon's own is
    weighed, and the centre line's point it is at, where it is at one (not where laid between two). */
pub struct Vtl3dContour {
    pub point: P2,
    pub normal: P2,
    pub polygon: Vec<P2>,
    pub profile_area_cm2: f64,
    pub centre_line_point: Option<usize>,
}

/**
    The scaling written at each end of a section: none. The solver asked to scale each section toward the next by
    their areas (its driver's scaling=area) lays the area's change along the centre line as it does for its own tract. */
const VTL3D_FILE_SCALING: f64 = 1.0;

/// A polygon's area, positive where it runs counterclockwise.
pub fn signed_area(polygon: &[P2]) -> f64 {
    let n = polygon.len();
    0.5 * (0..n)
        .map(|k| {
            let (a, b) = (polygon[k], polygon[(k + 1) % n]);
            a.x * b.y - b.x * a.y
        })
        .sum::<f64>()
}

/** One of exportCrossSections' cutting planes in the tract's coordinates.
The two heights are distances in cm along the plane's normal. Keep
contacts and invalid samples distinct, even at a closed mouth. */
pub struct TractProfile {
    pub plane: CenterLinePoint,
    upper: [f64; NUM_PROFILE_SAMPLES],
    lower: [f64; NUM_PROFILE_SAMPLES],
}

fn across(i: usize) -> f64 {
    i as f64 * PROFILE_SAMPLE_LENGTH - PROFILE_LENGTH * musebots_registry::arithmetic::HALF
}

impl TractProfile {
    /** Opposing wall samples in cm, from left to right. Only pairs that
    exist in the original section belong to the measured aperture. */
    pub fn walls(&self) -> impl Iterator<Item = (P3, P3)> + '_ {
        let plane = self.plane;
        self.upper.iter().zip(&self.lower).enumerate().filter_map(move |(i, (&u, &l))| {
            let at = |height| {
                let p = plane.point + plane.normal * height;
                P3 { x: p.x, y: p.y, z: across(i) }
            };
            (u != INVALID_PROFILE_SAMPLE && l != INVALID_PROFILE_SAMPLE).then(|| (at(u), at(l)))
        })
    }
}

/**
    createUniqueContour (VocalTractLab3D 1.0.2, Acoustic3dSimulation.cpp), its surfaces' indexes left out (the
    solver's file has none): one polygon from a section's upper and lower profiles, clockwise, as the C++ makes it.
    From where the profiles first part to where they last meet, every sample outside marked invalid; between, where
    the two come closer than CONTOUR_LEAST_OPENING_CM, each moved half of it apart; then the upper profile from left
    to right and the lower back, a point at each sample and points added evenly where two are farther apart than
    CONTOUR_POINT_SPACING_SAMPLES samples' width. Refused where the C++'s would be no polygon or a wrong one: where
    the profiles never part or part only to stay open to the edge (its indexes unset, or no end found), where an
    invalid sample lies between the contour's ends or at its last (a vertex a million centimetres away), or where the
    profiles end more than once (the solver's file holds one polygon a section). */
fn unique_contour(up: &mut [f64; NUM_PROFILE_SAMPLES], lo: &mut [f64; NUM_PROFILE_SAMPLES]) -> Result<Vec<P2>, String> {
    const N: usize = NUM_PROFILE_SAMPLES;
    const INVALID: f64 = INVALID_PROFILE_SAMPLE;
    let d = PROFILE_SAMPLE_LENGTH;
    let (mut start, mut stop) = (None, None);
    for i in 1..N - 1 {
        let (closed_before, closed) = (up[i - 1] == lo[i - 1], up[i] == lo[i]);
        if closed_before && !closed && start.is_none() {
            start = Some(i - 1);
        }
        if !closed_before && closed {
            stop = Some(i);
        }
    }
    let (Some(start), Some(stop)) = (start, stop) else { return Err("its profiles never part and meet again".into()) };
    if stop <= start + 1 {
        return Err(format!("its profiles meet at {stop}, before they part after {start}"));
    }
    for i in 0..start {
        (up[i], lo[i]) = (INVALID, INVALID);
    }
    for i in stop + 1..N - 1 {
        (up[i], lo[i]) = (INVALID, INVALID);
    }
    for i in start + 1..stop {
        if up[i] == INVALID || lo[i] == INVALID {
            return Err(format!("an invalid sample, {i}, between its ends ({start} and {stop})"));
        }
        if (up[i] - lo[i]).abs() < CONTOUR_LEAST_OPENING_CM {
            up[i] += CONTOUR_LEAST_OPENING_CM / 2.0;
            lo[i] -= CONTOUR_LEAST_OPENING_CM / 2.0;
        }
    }
    let ends: Vec<usize> = (1..N)
        .filter(|&i| up[i - 1] != lo[i - 1] && up[i] == lo[i] && up[(i + 1).min(N - 1)] == lo[(i + 1).min(N - 1)])
        .collect();
    if ends != [stop] || up[stop] == INVALID {
        return Err(format!("its profiles end at {ends:?} where they last meet at {stop}"));
    }
    let big = (0..=stop).find(|&p| up[p] != INVALID).expect("the contour's last sample is valid");
    let spaced = |dist: f64| (dist / d / CONTOUR_POINT_SPACING_SAMPLES).floor() as usize + 1;
    let between = |poly: &mut Vec<P2>, next: P2, n: usize| {
        for k in 1..n {
            let alpha = 1.0 / (n - k + 1) as f64;
            let last = *poly.last().expect("a point before");
            poly.push(next * alpha + last * (1.0 - alpha));
        }
    };
    let mut poly = Vec::new();
    for pt in big..=stop {
        poly.push(p2(across(pt), up[pt]));
        if pt != N - 1 && pt < stop && up[pt + 1] != INVALID {
            let dist = ((up[pt] - up[pt + 1]).powi(2) + d.powi(2)).sqrt();
            between(&mut poly, p2(across(pt + 1), up[pt + 1]), spaced(dist));
        }
    }
    for p in (big + 1..stop).rev() {
        let next = p2(across(p), lo[p]);
        let dist = ((next.y - poly.last().expect("a point before").y).powi(2) + d.powi(2)).sqrt();
        between(&mut poly, next, spaced(dist));
        poly.push(next);
    }
    let next = p2(across(big), lo[big]);
    let dist = ((next.y - poly.last().expect("a point before").y).powi(2) + d.powi(2)).sqrt();
    between(&mut poly, next, spaced(dist));
    Ok(poly)
}

/**
    The contours as the solver's geometry file (Acoustic3dSimulation::extractContoursFromCsvFile reads it): two lines
    a section, their values parted by ';' -- the centre line's point's x, its normal's x, the section's scaling at its
    start, then its polygon's coordinates across the tract; the point's y, the normal's y, the scaling at its end,
    then the polygon's along the normal. Each number the shortest that reads back as the same double. */
pub fn vtl3d_geometry_text(contours: &[Vtl3dContour]) -> String {
    let mut out = String::new();
    for c in contours {
        let line = |head: [f64; 3], along: &dyn Fn(&P2) -> f64| {
            head.iter().copied().chain(c.polygon.iter().map(along)).map(|v| v.to_string()).collect::<Vec<_>>().join(";")
        };
        writeln!(out, "{}", line([c.point.x, c.normal.x, VTL3D_FILE_SCALING], &|q| q.x)).expect("a string takes it");
        writeln!(out, "{}", line([c.point.y, c.normal.y, VTL3D_FILE_SCALING], &|q| q.y)).expect("a string takes it");
    }
    out
}

impl VocalTract {
    /**
        A surface's normals as the tract has them calculated, at the crease angle it sets that surface (Surface.cpp's
        own where it sets none). */
    pub fn surface_normals(&self, k: usize) -> Normals {
        let crease = CREASE_SURFACES.iter().position(|&s| s == k).map_or(STANDARD_CREASE_ANGLE_DEGREE, |i| EXPORT_CREASE_ANGLES_DEG[i]);
        self.surface[k].normals(crease)
    }

    /** The one-sided tract surfaces with the joined normals used in the
    physical export. Other views take their geometry here too. */
    pub fn visible_surfaces(&self) -> Vec<(&Surface, Normals, &'static str, &'static str)> {
        let present: Vec<(usize, &str, &str)> = MESH_SURFACES.iter().filter_map(|&(k, group, material)| k.map(|k| (k, group, material))).collect();
        let mut normals: Vec<Normals> = present.iter().map(|&(k, _, _)| self.surface_normals(k)).collect();
        let place = |k: usize| present.iter().position(|&(s, _, _)| s == k).expect("a surface of the mesh");
        let (upper, lower, left) = (place(UPPER_COVER), place(LOWER_COVER), place(LEFT_COVER));
        for i in 0..NUM_LARYNX_RIBS + NUM_PHARYNX_RIBS {
            let mut p: P3 = normals[upper].get(i, 0) + normals[lower].get(i, 0);
            p.normalize();
            normals[upper].set(i, 0, p);
            normals[lower].set(i, 0, p);
        }
        let (first_rib, last_rib) = (NUM_LARYNX_RIBS + NUM_PHARYNX_RIBS - 1, NUM_LARYNX_RIBS + NUM_PHARYNX_RIBS + NUM_VELUM_RIBS - 1);
        let p = normals[upper].get(first_rib, 0);
        for i in first_rib..=last_rib {
            normals[upper].set(i, 0, p);
        }
        for (rib, point) in FILL_EDGE_UPPER {
            normals[left].set(rib, point, p);
        }
        let p = normals[lower].get(NUM_LARYNX_RIBS + NUM_THROAT_RIBS, 0);
        for (rib, point) in FILL_EDGE_LOWER {
            normals[left].set(rib, point, p);
        }
        present.into_iter().zip(normals).map(|((k, group, material), n)| (&self.surface[k], n, group, material)).collect()
    }

    /**
        VocalTract.cpp's saveAsObjFile, one-sided: the tract's surfaces as one Wavefront .obj naming its material file
        (`material`, as mesh_material_names gives it) -- each surface's normals calculated, those where the upper and lower
        covers meet made one, and the left cover's edge given the covers' -- its vertices, their normals and, surface by
        surface, its group, its material and its triangles, numbered through the whole; and an empty line. */
    /*
        (The surfaces the mesh has, in its order: the right cover, none, has no vertices to number.)

        The normals where the upper and lower covers meet, made one.

        The left cover's edge: the upper cover's normal along the velum, and the lower cover's at the throat's end. */
    pub fn tract_mesh(&self, material: &str) -> String {
        let surfaces = self.visible_surfaces();
        let mut out = format!("mtllib {material}\n");
        for (surface, _, _, _) in &surfaces {
            mesh_vertices(&mut out, surface);
        }
        for (surface, n, _, _) in &surfaces {
            mesh_normals(&mut out, surface, n);
        }
        let mut first = 1;
        for (surface, _, group, material) in surfaces {
            writeln!(out, "g {group}\nusemtl {material}").expect("a string takes it");
            mesh_faces(&mut out, surface, first);
            first += surface.coord.len();
        }
        out.push('\n');
        out
    }

    /** The same tongue-aware profiles used for the text export, without
    rounding positions or inventing a gap at a constriction. */
    pub fn export_profiles(&mut self) -> impl ExactSizeIterator<Item = TractProfile> + '_ {
        (0..NUM_CENTERLINE_POINTS).map(move |i| {
            let plane = self.center_line[i];
            let (mut upper, mut lower) = ([0.0; NUM_PROFILE_SAMPLES], [0.0; NUM_PROFILE_SAMPLES]);
            self.cross_profiles(plane.point, plane.normal, &mut upper, &mut lower, true);
            TractProfile { plane, upper, lower }
        })
    }

    /**
        exportCrossSections: for each point of the centre line, the point, its normal and the upper and lower profiles
        across it (cross_profiles, the tongue considered), as the C++'s file. */
    pub fn cross_sections_text(&mut self) -> String {
        let mut out = String::new();
        out.push_str("# x, y (coordinates of the point on the centerline in cm)\n");
        out.push_str("# n_x, n_y (coordinates of the normal of the point on the centerline in cm)\n");
        out.push_str("# u0, 01, ..., u95 (samples of the upper profile in cm; 1000000 means 'invalid')\n");
        out.push_str("# l0, l1, ..., l95 (samples of the lower profile in cm; 1000000 means 'invalid')\n");
        out.push_str("# There are 129 slices.\n");
        for TractProfile { plane, upper, lower } in self.export_profiles() {
            let (point, normal) = (plane.point, plane.normal);
            writeln!(out, "{} {}", g(point.x), g(point.y)).expect("a string takes it");
            writeln!(out, "{} {}", g(normal.x), g(normal.y)).expect("a string takes it");
            for profile in [&upper, &lower] {
                for x in profile.iter() {
                    write!(out, "{} ", g(*x)).expect("a string takes it");
                }
                out.push('\n');
            }
        }
        out
    }

    /**
        The tract as VocalTractLab3D 1.0.2's solver takes it (research/VOCALWIND_DEEPER_MODELS.md, 3.2): for each point
        of the centre line, its cross-section's contour, made from the upper and lower profiles across it
        (cross_profiles, the tongue considered) as the solver's own extractContours makes one from VocalTractLab's tract
        (`unique_contour`), but counterclockwise, as the solver's Boolean operations on polygons take them
        (reference/vtl3d/vtl3d-orientation.patch). `between` more contours are laid evenly between each two of the
        centre line's points, each across the point and the normal taken linearly between theirs (the normal made a
        unit again), so that the solver's segments, each its contour held from its point to the next, are that many
        times as short: a measure of what the steps between them add. A section the solver could make no one polygon of
        is refused, by its place on the centre line. */
    pub fn vtl3d_contours(&mut self, between: usize) -> Result<Vec<Vtl3dContour>, String> {
        let (mut upper, mut lower) = ([0.0; NUM_PROFILE_SAMPLES], [0.0; NUM_PROFILE_SAMPLES]);
        let mut out = Vec::with_capacity(NUM_CENTERLINE_POINTS + (NUM_CENTERLINE_POINTS - 1) * between);
        for i in 0..NUM_CENTERLINE_POINTS {
            let laid = if i + 1 < NUM_CENTERLINE_POINTS { between + 1 } else { 1 };
            for k in 0..laid {
                let (here, next) = (self.center_line[i], self.center_line[(i + 1).min(NUM_CENTERLINE_POINTS - 1)]);
                let (point, normal) = if k == 0 {
                    (here.point, here.normal)
                } else {
                    let t = k as f64 / (between + 1) as f64;
                    let n = here.normal * (1.0 - t) + next.normal * t;
                    (here.point * (1.0 - t) + next.point * t, n * (1.0 / n.x.hypot(n.y)))
                };
                self.cross_profiles(point, normal, &mut upper, &mut lower, true);
                let profile_area_cm2 = cross_section_of(&upper, &lower).0;
                let mut polygon = unique_contour(&mut upper, &mut lower)
                    .map_err(|e| format!("the centre line's point {i}, {k} of {} after it: {e}", between + 1))?;
                if signed_area(&polygon) < 0.0 {
                    polygon[1..].reverse();
                }
                let centre_line_point = (k == 0).then_some(i);
                out.push(Vtl3dContour { point, normal, polygon, profile_area_cm2, centre_line_point });
            }
        }
        Ok(out)
    }

    /**
        exportTractContourTxt: the midsagittal contour's points, x and y a line, from the upper lip's front along the
        upper and back walls, through the glottis, and along the front and lower walls to the lower lip's front. */
    /*
        The upper lip: its last rib, but for its first point.

        The upper incisors: the second rib from the last.

        The hard and soft palate.

        The uvula, there and back.

        The back walls of the pharynx and the larynx.

        The lower cover's laryngeal part.

        The epiglottis, there and back.

        The tongue's middle.

        The lower incisors: the second rib from the last.

        The lower lip: its last rib, but for its first point. */
    pub fn tract_contour_text(&self) -> String {
        let mut out = String::from("# X and Y coordinates of 106 midsagittal points for the vocal tract contour\n");
        let mut put = |s: &Surface, rib: usize, rib_point: usize| {
            let p = s.get(rib, rib_point);
            writeln!(out, "{} {}", g(p.x), g(p.y)).expect("a string takes it");
        };
        let s = &self.surface[UPPER_LIP];
        for i in (1..s.num_rib_points).rev() {
            put(s, s.num_ribs - 1, i);
        }
        let s = &self.surface[UPPER_TEETH];
        for i in (0..s.num_rib_points - 1).rev() {
            put(s, s.num_ribs - 2, i);
        }
        let s = &self.surface[UPPER_COVER];
        for i in (NUM_LARYNX_RIBS + NUM_PHARYNX_RIBS + 1..s.num_ribs).rev() {
            put(s, i, s.num_rib_points - 1);
        }
        let s = &self.surface[UVULA];
        for i in 0..s.num_ribs {
            put(s, i, 0);
        }
        for i in (0..s.num_ribs).rev() {
            put(s, i, s.num_rib_points - 1);
        }
        let s = &self.surface[UPPER_COVER];
        for i in (0..=NUM_LARYNX_RIBS + NUM_PHARYNX_RIBS).rev() {
            put(s, i, s.num_rib_points - 1);
        }
        let s = &self.surface[LOWER_COVER];
        for i in 0..NUM_LARYNX_RIBS - 1 {
            put(s, i, s.num_rib_points - 1);
        }
        let s = &self.surface[EPIGLOTTIS];
        for i in 0..s.num_ribs {
            put(s, i, s.num_rib_points - 1);
        }
        for i in (0..s.num_ribs).rev() {
            put(s, i, 0);
        }
        let s = &self.surface[TONGUE];
        for i in 0..s.num_ribs {
            put(s, i, s.num_rib_points / 2);
        }
        let s = &self.surface[LOWER_TEETH];
        for i in 0..s.num_rib_points - 1 {
            put(s, s.num_ribs - 2, i);
        }
        let s = &self.surface[LOWER_LIP];
        for i in 1..s.num_rib_points {
            put(s, s.num_ribs - 1, i);
        }
        out
    }

    /**
        exportTractContourSvg: the midsagittal contours as polylines, and where asked the centre line and the cuts
        across it (each centre line point's normal from its least to its most), as the C++'s file. */
    /*
        The upper contour: the upper cover's first part,

        the uvula,

        the upper cover's last part, the upper incisors and the upper lip.

        The lower cover's laryngeal part,

        the epiglottis,

        the rest of the lower cover, the lower incisors and the lower lip.

        The covers' ribs, and the border between them (not drawn: INCLUDE_RIBS).

        The tongue, on the midline and stippled off it.

        The teeth: each row's inner edge, outer edge and its hindmost rib whole.

        The centre line, and the cuts across it. */
    pub fn tract_contour_svg(&self, add_center_line: bool, add_cut_vectors: bool) -> String {
        const STANDARD: &str = "stroke=\"black\" stroke-width=\"1.5\" stroke-linecap=\"round\" stroke-linejoin=\"round\" fill=\"none\"";
        const STIPPLED: &str = "stroke-dasharray=\"4.158, 4.158\"";
        const INDENT_STEP: usize = 2;
        let mut out = String::new();
        let mut indent = 0;
        out.push_str("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n");
        out.push_str("<svg width=\"100%\" height=\"100%\" viewBox=\"-60 -90 300 500\" version=\"1.1\" xmlns=\"http://www.w3.org/2000/svg\">\n");
        indent += INDENT_STEP;
        writeln!(out, "{}<g>", " ".repeat(indent)).expect("a string takes it");
        indent += INDENT_STEP;
        let open = |out: &mut String, indent: usize, more: &str| {
            write!(out, "{}<polyline {STANDARD}{more} points=\"", " ".repeat(indent)).expect("a string takes it");
        };
        let close = |out: &mut String| out.push_str("\"/>\n");
        let surface = |k: usize| &self.surface[k];
        let (ribs, points) = (|s: &Surface| s.num_ribs as i32, |s: &Surface| s.num_rib_points as i32);
        let (larynx, pharynx, velum) = (NUM_LARYNX_RIBS as i32, NUM_PHARYNX_RIBS as i32, NUM_VELUM_RIBS as i32);

        open(&mut out, indent, "");
        let s = surface(UPPER_COVER);
        add_ribs_svg(&mut out, s, 0, larynx + pharynx, points(s) - 1);
        close(&mut out);
        open(&mut out, indent, "");
        let s = surface(UVULA);
        add_ribs_svg(&mut out, s, 0, ribs(s) - 1, points(s) - 1);
        add_ribs_svg(&mut out, s, ribs(s) - 1, 0, 0);
        close(&mut out);
        open(&mut out, indent, "");
        let s = surface(UPPER_COVER);
        add_ribs_svg(&mut out, s, larynx + pharynx + 1, ribs(s) - 1, points(s) - 1);
        let s = surface(UPPER_TEETH);
        add_rib_points_svg(&mut out, s, ribs(s) - 2, 0, 3);
        let s = surface(UPPER_LIP);
        add_rib_points_svg(&mut out, s, ribs(s) - 1, 1, points(s) - 1);
        close(&mut out);
        open(&mut out, indent, "");
        let s = surface(LOWER_COVER);
        add_ribs_svg(&mut out, s, 0, larynx - 1, points(s) - 1);
        close(&mut out);
        open(&mut out, indent, "");
        let s = surface(EPIGLOTTIS);
        add_ribs_svg(&mut out, s, 0, ribs(s) - 1, points(s) - 1);
        add_ribs_svg(&mut out, s, ribs(s) - 1, 0, 0);
        close(&mut out);
        open(&mut out, indent, "");
        let s = surface(LOWER_COVER);
        add_ribs_svg(&mut out, s, larynx, ribs(s) - 1, points(s) - 1);
        let s = surface(LOWER_TEETH);
        add_rib_points_svg(&mut out, s, ribs(s) - 2, 0, 3);
        let s = surface(LOWER_LIP);
        add_rib_points_svg(&mut out, s, ribs(s) - 1, 1, points(s) - 1);
        close(&mut out);
        if INCLUDE_RIBS {
            for k in [UPPER_COVER, LOWER_COVER] {
                let s = surface(k);
                for i in 0..ribs(s) {
                    open(&mut out, indent, "");
                    add_rib_points_svg(&mut out, s, i, 0, points(s) - 1);
                    close(&mut out);
                }
            }
            let s = surface(UPPER_COVER);
            open(&mut out, indent, "");
            add_ribs_svg(&mut out, s, 0, larynx + pharynx + velum - 1, 0);
            close(&mut out);
        }
        let s = surface(TONGUE);
        open(&mut out, indent, "");
        add_ribs_svg(&mut out, s, 0, ribs(s) - 1, points(s) / 2);
        close(&mut out);
        open(&mut out, indent, &format!(" {STIPPLED}"));
        add_ribs_svg(&mut out, s, 0, ribs(s) - 1, 1);
        close(&mut out);
        if INCLUDE_TEETH {
            for (k, outer_short_of) in [(UPPER_TEETH, 5), (LOWER_TEETH, 8)] {
                let s = surface(k);
                open(&mut out, indent, "");
                add_ribs_svg(&mut out, s, 0, ribs(s) - 1, 0);
                close(&mut out);
                open(&mut out, indent, "");
                add_ribs_svg(&mut out, s, 0, ribs(s) - outer_short_of, 2);
                close(&mut out);
                open(&mut out, indent, "");
                add_rib_points_svg(&mut out, s, 0, 0, 1);
                close(&mut out);
            }
        }
        let line = |out: &mut String, indent: usize, p0: P2, p1: P2, width: &str| {
            let u = EXPORT_SVG_UNITS_PER_CM;
            writeln!(
                out,
                "{}<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"rgb(0,0,0)\" stroke-width=\"{width}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"/>",
                " ".repeat(indent),
                g(u * p0.x),
                g(-u * p0.y),
                g(u * p1.x),
                g(-u * p1.y)
            )
            .expect("a string takes it");
        };
        let cl = &self.center_line;
        if add_center_line {
            writeln!(out, "{}<g>", " ".repeat(indent)).expect("a string takes it");
            for i in 0..NUM_CENTERLINE_POINTS - 1 {
                line(&mut out, indent + INDENT_STEP, cl[i].point, cl[i + 1].point, "2.0");
            }
            writeln!(out, "{}</g>", " ".repeat(indent)).expect("a string takes it");
        }
        if add_cut_vectors {
            writeln!(out, "{}<g>", " ".repeat(indent)).expect("a string takes it");
            for c in cl.iter() {
                line(&mut out, indent + INDENT_STEP, c.point + c.min * c.normal, c.point + c.max * c.normal, "1.0");
            }
            writeln!(out, "{}</g>", " ".repeat(indent)).expect("a string takes it");
        }
        indent -= INDENT_STEP;
        writeln!(out, "{}</g>", " ".repeat(indent)).expect("a string takes it");
        out.push_str("</svg>\n");
        out
    }

    /**
        getCutVector: the centre line's point at a distance along it and its normal there, each drawn straight between
        the two centre line points about it, the normal made a unit again. */
    pub fn cut_vector(&self, pos: f64) -> (P2, P2) {
        const N: i32 = NUM_CENTERLINE_POINTS as i32;
        let mut pos = pos;
        if pos < 0.0 {
            pos = 0.0;
        }
        if pos > self.center_line_length {
            pos = self.center_line_length;
        }
        let mut i = (N as f64 * (pos / self.center_line_length)) as i32;
        if i < 0 {
            i = 0;
        }
        if i >= N - 1 {
            i = N - 2;
        }
        while i < N - 2 && pos > self.center_line[(i + 1) as usize].pos {
            i += 1;
        }
        while i > 0 && pos < self.center_line[i as usize].pos {
            i -= 1;
        }
        let (a, b) = (self.center_line[i as usize], self.center_line[i as usize + 1]);
        let mut diff = b.pos - a.pos;
        if diff == 0.0 {
            diff = CUT_VECTOR_LEAST_SPAN_CM;
        }
        let t = (pos - a.pos) / diff;
        let p = (1.0 - t) * a.point + t * b.point;
        let mut v = (1.0 - t) * a.normal + t * b.normal;
        v.normalize();
        (p, v)
    }
}
