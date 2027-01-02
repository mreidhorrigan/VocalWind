/*
    A surface of the vocal tract (Surface.cpp): a grid of vertices (ribs by rib points), two triangles between each four,
    and the edges between them; its cuts by a plane through the z-axis; and its normals, as the mesh written out carries
    them (src/v24/exports.rs). What only drew it (the painting order) is left out. VocalTractLab's cut (`cut_by_tiles`) is
    kept to the bit, each expression in the C++'s order: its bounding box in the midsagittal (xy) plane tiled, each tile
    listing the triangles over it, so that a plane cuts only the triangles near its line. The voice's own (`cut`) takes
    the surface strip by strip between its ribs, those whose box the line passes by left out: the same cuts to a few
    roundings. */
use crate::geometry::{cross, dot3, p2, P2, P3};
use musebots_registry::arithmetic::{PAIR, QUADRUPLE, QUARTER, TRIPLE};

pub const MAX_TILES_X: usize = 15;
pub const MAX_TILES_Y: usize = 15;
pub const MAX_TILE_TRIANGLES: usize = 150000 / (MAX_TILES_X * MAX_TILES_Y);
pub const STANDARD_TILE_WIDTH: f64 = 0.5;
pub const STANDARD_TILE_HEIGHT: f64 = 0.5;
/// The cutting's tolerance (cm; prepareIntersection's EPSILON): a vertex nearer the cutting plane than this is on it.
pub const CUT_TOLERANCE_CM: f64 = 0.000001;

/// The corners of a triangle on the cutting plane that put an edge of it there (`Cut::along_an_edge`).
const CORNERS_OF_AN_EDGE: usize = 2;
/// A vertex's side of the cutting line: on it, left of it or right; two strictly on one side have a bit in common.
const ON: u32 = 0;
const LEFT: u32 = 1;
const RIGHT: u32 = 2;
/// Under a cut's number in `Surface::sided`, its vertex's side: the bits it takes, and the first number they leave no room for.
const SIDE_BITS: u32 = 2;
const SIDES: u32 = LEFT | RIGHT;
const MOST_CUTS: u32 = 1 << (u32::BITS - SIDE_BITS);
/// Further off a box than this (cm) the cutting line cuts nothing in it: the cutting's tolerance, and the roundings of telling it.
const BESIDE_CM: f64 = 2.0 * CUT_TOLERANCE_CM;
/// How far past an edge's ends, as a share of it, the cutting plane still crosses it (getTriangleIntersection's EPSILON).
const EDGE_TOLERANCE: f64 = 0.000001;
const HALF: f64 = 0.5;
/// The most tiles a cutting line passes: two a column, or two a row.
const MOST_TILES_CROSSED: usize = 2 * if MAX_TILES_X > MAX_TILES_Y { MAX_TILES_X } else { MAX_TILES_Y };
/**
    Two triangles at a vertex whose planes turn further apart than a surface's crease angle keep their own normals
    there, an edge seen sharp: this one where its owner sets none (STANDARD_CREASE_ANGLE_DEGREE). */
pub const STANDARD_CREASE_ANGLE_DEGREE: f64 = 70.0;
/// Pi as calculateNormals writes it in turning that angle into radians, and the degrees of a half-turn.
const CREASE_PI: f64 = 3.1415;
const DEGREES_A_HALF_TURN: f64 = 180.0;
/// A triangle's area over the length of its two sides' cross product.
const TRIANGLE_AREA_OF_CROSS: f64 = 0.5;

/**
    Whether a triangle's cut is a line: its two ends further apart than the cutting's
    tolerance. A triangle of no area -- two of a surface's points in one place -- or one that touches the plane at a
    corner is cut in a point, which has neither a direction to be sampled along nor a facing. VocalTractLab samples it
    all the same, a tenth of a millimetre each way along the direction its rounding leaves, facing as its rounding
    says (insertLowerProfileLine and its siblings); the voice's own cuts leave it out (`Surface::cut`). */
pub fn is_line(p0: P2, p1: P2) -> bool {
    (p1 - p0).square_magnitude() > CUT_TOLERANCE_CM * CUT_TOLERANCE_CM
}

/**
    A surface's normals as calculateNormals leaves them in its triangles (Surface.cpp): each triangle's corners'
    normals, and at each vertex the triangles that meet it and the corner each meets it at, in the triangles' order (the
    C++'s associatedTriangle and associatedCorner, which it makes again whenever the triangles are turned). */
#[derive(Clone, Debug, Default)]
pub struct Normals {
    rib_points: usize,
    corner: Vec<[P3; 3]>,
    associates: Vec<Vec<(usize, usize)>>,
}

impl Normals {
    /// getNormal: a vertex's normal, its corners' summed and made a unit.
    pub fn get(&self, rib: usize, rib_point: usize) -> P3 {
        let mut normal = P3::default();
        for &(t, c) in &self.associates[rib * self.rib_points + rib_point] {
            normal += self.corner[t][c];
        }
        normal.normalize();
        normal
    }
    /// setNormal: every corner at a vertex given the one normal.
    pub fn set(&mut self, rib: usize, rib_point: usize, normal: P3) {
        for &(t, c) in &self.associates[rib * self.rib_points + rib_point] {
            self.corner[t][c] = normal;
        }
    }
}

/**
    Where the cutting plane crosses a triangle, in the plane's coordinates: the cut's two ends, the triangle's normal
    there, and whether the plane meets it along an edge: two of its corners on the plane, within the cutting's tolerance.
    Such a cut is the edge itself -- a rib of the surface seen edge on, or a fold of it -- and which of the triangles at
    that edge report it is their rounding's to say. */
#[derive(Clone, Copy, Debug)]
pub struct Cut {
    pub p0: P2,
    pub p1: P2,
    pub n: P2,
    pub along_an_edge: bool,
}

/// The cutting line: a point of it, its direction, and a point of each of the two lines the cutting's tolerance off it.
#[derive(Clone, Copy, Debug, Default)]
pub struct Line {
    point: P2,
    along: P2,
    left: P2,
    right: P2,
}

impl Line {
    /// The line through `q` along `v`.
    pub fn along(q: P2, mut v: P2) -> Line {
        v.normalize();
        let n = p2(-v.y, v.x);
        Line { point: q, along: v, left: q + CUT_TOLERANCE_CM * n, right: q - CUT_TOLERANCE_CM * n }
    }

    /// How far right of the line a point of the midsagittal plane lies (cm).
    #[inline(always)]
    fn off(&self, x: f64, y: f64) -> f64 {
        (x - self.point.x) * self.along.y - (y - self.point.y) * self.along.x
    }

    /// Whether the line passes a box by, further off than the cutting's tolerance.
    #[inline(always)]
    fn passes(&self, at: &Bounds) -> bool {
        self.off(at.x, at.y).abs() > at.wide * self.along.y.abs() + at.high * self.along.x.abs() + BESIDE_CM
    }

    /// A point seen from the line.
    #[inline(always)]
    fn sees(&self, q: P3) -> Seen {
        let (x, y) = (q.x - self.point.x, q.y - self.point.y);
        Seen { off: x * self.along.y - y * self.along.x, along: x * self.along.x + y * self.along.y, across: q.z }
    }

    /// A rib's points seen from the line: which of them are right of it, a bit a point, and whether any is on it.
    #[inline(always)]
    fn rib(&self, points: &[P3], seen: &mut [Seen]) -> (u32, bool) {
        let (mut right, mut nearest) = (0, f64::INFINITY);
        for (j, (seen, &q)) in seen.iter_mut().zip(points).enumerate() {
            *seen = self.sees(q);
            right |= u32::from(seen.off > 0.0) << j;
            nearest = nearest.min(seen.off.abs());
        }
        (right, nearest <= CUT_TOLERANCE_CM)
    }

    /// Project the common cover and tongue ribs at their known widths. Other surfaces use the same loop.
    #[inline(never)]
    fn sees_all(&self, points: &[P3], seen: &mut [Seen]) -> (u32, bool) {
        use crate::v24::tract::{NUM_LOWER_COVER_POINTS, NUM_TONGUE_POINTS, NUM_UPPER_COVER_POINTS};
        match points.len() {
            NUM_LOWER_COVER_POINTS => self.rib(&points[..NUM_LOWER_COVER_POINTS], &mut seen[..NUM_LOWER_COVER_POINTS]),
            NUM_UPPER_COVER_POINTS => self.rib(&points[..NUM_UPPER_COVER_POINTS], &mut seen[..NUM_UPPER_COVER_POINTS]),
            NUM_TONGUE_POINTS => self.rib(&points[..NUM_TONGUE_POINTS], &mut seen[..NUM_TONGUE_POINTS]),
            _ => self.rib(points, seen),
        }
    }
}

/// A point as seen from the cutting line: how far right of it, how far along it and how far across the tract (cm).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Seen {
    off: f64,
    along: f64,
    across: f64,
}

impl Seen {
    fn side(&self) -> u32 {
        if self.off < -CUT_TOLERANCE_CM {
            LEFT
        } else if self.off > CUT_TOLERANCE_CM {
            RIGHT
        } else {
            ON
        }
    }

    /// Where the cutting plane crosses the edge to a point on its other side.
    #[inline(always)]
    fn crossed_to(&self, to: &Seen) -> P2 {
        self.at(self.off / (self.off - to.off), to)
    }

    /// Where the cutting plane crosses the edge to another point, if it does, either of them on the line or not.
    fn may_cross_to(&self, to: &Seen) -> Option<P2> {
        let share = self.off / (self.off - to.off);
        (share >= -EDGE_TOLERANCE && share < 1.0 + EDGE_TOLERANCE).then(|| self.at(share, to))
    }

    #[inline(always)]
    fn at(&self, share: f64, to: &Seen) -> P2 {
        p2(self.across + share * (to.across - self.across), self.along + share * (to.along - self.along))
    }

    #[inline(always)]
    fn from(&self, p: &Seen) -> Seen {
        Seen { off: self.off - p.off, along: self.along - p.along, across: self.across - p.across }
    }
}

/// A box about some of a surface's points in the midsagittal plane: its middle, and half its width and height (cm).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Bounds {
    x: f64,
    y: f64,
    wide: f64,
    high: f64,
}

impl Bounds {
    fn about(points: &[P3]) -> Bounds {
        let least_and_most = points.iter().fold([f64::INFINITY, -f64::INFINITY, f64::INFINITY, -f64::INFINITY], |[left, right, low, high], q| [left.min(q.x), right.max(q.x), low.min(q.y), high.max(q.y)]);
        let [left, right, low, high] = least_and_most;
        Bounds { x: HALF * (left + right), y: HALF * (low + high), wide: HALF * (right - left), high: HALF * (high - low) }
    }
}

/*
    `tested_at`: (The cut it was last tested for: the C++ clears a flag on every edge and vertex before each cut; a number that
    differs is the same as a cleared flag, without touching them all.) */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Edge {
    vertex: [u16; PAIR],
    is_intersected: bool,
    tested_at: u32,
    intersection: P2,
}

/*
    `cuts`: How many times it has been cut. `sided`: The cut each vertex was last tested for and, in the last bits, its side of
    that line; `listed`: the cut each triangle was last listed for.

    `tile`: The tiles: their triangles, row-major over (x, y).

    `turned`: Whether its triangles' vertices are named the other way about. `whole`: The box about all of it; `strips`: about
    each rib and the next; `bands`, about four neighbouring strips. `seen` holds the vertices as last seen from a cutting line. */
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Surface {
    pub num_ribs: usize,
    pub num_rib_points: usize,
    pub coord: Vec<P3>,
    triangle_vertex: Vec<[u16; TRIPLE]>,
    triangle_edge: Vec<[u16; TRIPLE]>,
    edge: Vec<Edge>,
    sided: Vec<u32>,
    listed: Vec<u32>,
    cuts: u32,
    tile: Vec<Vec<u16>>,
    left_border: f64,
    right_border: f64,
    top_border: f64,
    bottom_border: f64,
    tile_width: f64,
    tile_height: f64,
    num_tiles_x: usize,
    num_tiles_y: usize,
    turned: bool,
    whole: Bounds,
    strips: Vec<Bounds>,
    bands: Vec<Bounds>,
    seen: Vec<Seen>,
}

/// `at`'s side of the cutting line.
#[inline(always)]
fn side(at: P3, line: &Line) -> u32 {
    let lv = line.along;
    let mut r = ON;
    let (wx, wy) = (at.x - line.left.x, at.y - line.left.y);
    if wx * lv.y - wy * lv.x < 0.0 {
        r = LEFT;
    }
    let (wx, wy) = (at.x - line.right.x, at.y - line.right.y);
    if wx * lv.y - wy * lv.x > 0.0 {
        r = RIGHT;
    }
    r
}

/// Where the cutting line's plane crosses the edge from `p` to `to`, as the C++ has it.
#[inline(always)]
fn crossing(p: P3, to: P3, line: &Line) -> Option<P2> {
    let u = to - p;
    let lv = line.along;
    let (rx, ry, rz) = (p.x - line.point.x, p.y - line.point.y, p.z);
    let denominator = -u.x * lv.y + u.y * lv.x;
    if denominator == 0.0 {
        return None;
    }
    let d = (-lv.x * ry + lv.y * rx) / denominator;
    if !(d >= -EDGE_TOLERANCE && d < 1.0 + EDGE_TOLERANCE) {
        return None;
    }
    Some(p2((lv.x * (u.y * rz - u.z * ry) + lv.y * (u.z * rx - u.x * rz)) / denominator, (-u.x * ry + u.y * rx) / denominator))
}

impl Edge {
    /// Where the cutting line's plane crosses the edge, its two vertices' sides told.
    #[inline(always)]
    fn crossed(&mut self, cut: u32, sided: &[u32], coord: &[P3], line: &Line) -> Option<P2> {
        if self.tested_at != cut {
            let [v0, v1] = self.vertex.map(usize::from);
            let crossed = if sided[v0] & sided[v1] & SIDES == ON { crossing(coord[v0], coord[v1], line) } else { None };
            (self.tested_at, self.is_intersected, self.intersection) = (cut, crossed.is_some(), crossed.unwrap_or_default());
        }
        self.is_intersected.then_some(self.intersection)
    }
}

impl Surface {
    // (Edges: across the ribs, along them, then the diagonals.)
    pub fn new(ribs: usize, rib_points: usize) -> Surface {
        let mut s = Surface { num_ribs: ribs, num_rib_points: rib_points, ..Default::default() };
        if ribs == 0 || rib_points == 0 {
            return s;
        }
        let num_vertices = ribs * rib_points;
        assert!(TRIPLE * num_vertices <= u16::MAX as usize, "a surface's edges and triangles, no more than three a vertex, numbered in sixteen bits");
        assert!(rib_points <= u32::BITS as usize, "a rib's points, a bit each");
        s.coord = vec![P3::default(); num_vertices];
        s.sided = vec![ON; num_vertices];
        let (nr, np) = (ribs, rib_points);
        let small = |numbers: [usize; TRIPLE]| numbers.map(|n| n as u16);
        let edge = |from: usize, to: usize| Edge { vertex: [from as u16, to as u16], ..Edge::default() };
        for j in 0..np {
            for i in 0..nr - 1 {
                s.edge.push(edge(i * np + j, (i + 1) * np + j));
            }
        }
        for i in 0..nr {
            for j in 0..np - 1 {
                s.edge.push(edge(i * np + j, i * np + j + 1));
            }
        }
        for j in 0..np - 1 {
            for i in 0..nr - 1 {
                s.edge.push(edge(i * np + j, (i + 1) * np + j + 1));
            }
        }
        let a = np * (nr - 1);
        let b = a + (np - 1) * nr;
        for i in 0..nr - 1 {
            for j in 0..np - 1 {
                s.triangle_vertex.push(small([i * np + j, (i + 1) * np + j + 1, i * np + j + 1]));
                s.triangle_edge.push(small([b + j * (nr - 1) + i, (j + 1) * (nr - 1) + i, a + i * (np - 1) + j]));
                s.triangle_vertex.push(small([i * np + j, (i + 1) * np + j, (i + 1) * np + j + 1]));
                s.triangle_edge.push(small([b + j * (nr - 1) + i, j * (nr - 1) + i, a + (i + 1) * (np - 1) + j]));
            }
        }
        s.listed = vec![0; s.triangle_vertex.len()];
        s.tile = vec![Vec::with_capacity(MAX_TILE_TRIANGLES); MAX_TILES_X * MAX_TILES_Y];
        s
    }

    /// The triangles' vertex order reversed (their normals turned): it changes which edges a cut meets first.
    pub fn swap_triangle_orientation(&mut self) {
        self.turned = !self.turned;
        for t in self.triangle_vertex.iter_mut() {
            t.swap(0, 2);
        }
    }

    #[inline]
    pub fn set(&mut self, rib: usize, rib_point: usize, p: P3) {
        self.coord[rib * self.num_rib_points + rib_point] = p;
    }
    #[inline]
    pub fn get(&self, rib: usize, rib_point: usize) -> P3 {
        self.coord[rib * self.num_rib_points + rib_point]
    }
    /** What it sweeps from where its points were to where they are (cm3), each patch between four of them as far as its middle goes along the way it
    faces, the mean of then and now: more than nothing where it goes against the turn of its ribs over its points. */
    pub fn swept_cm3(&self, was: &[P3]) -> f64 {
        let at = |rib: usize, k: usize| rib * self.num_rib_points + k;
        let faces = |points: &[P3], patch: [usize; QUADRUPLE]| {
            let [a, b, c, d] = patch.map(|k| points[k]);
            HALF * cross(c - a, d - b)
        };
        let patches = (1..self.num_ribs).flat_map(|rib| (1..self.num_rib_points).map(move |k| [at(rib - 1, k - 1), at(rib, k - 1), at(rib, k), at(rib - 1, k)]));
        patches
            .map(|patch| {
                let way = patch.iter().fold(P3::default(), |sum, &k| sum + (self.coord[k] - was[k]));
                dot3(HALF * (faces(was, patch) + faces(&self.coord, patch)), QUARTER * way)
            })
            .sum()
    }

    pub fn num_triangles(&self) -> usize {
        self.triangle_vertex.len()
    }
    /// A triangle's three vertices, in the order its normal is turned by.
    pub fn triangle(&self, i: usize) -> [usize; 3] {
        self.triangle_vertex[i].map(usize::from)
    }

    /**
        calculateNormals: each triangle's plane normal and area; each of its corners' normals its plane's weighed by its
        area, with the plane of every other triangle at that vertex added, weighed by its own area, where the two planes
        turn apart by less than the surface's crease angle (creaseAngle_deg); each corner's made a unit. */
    pub fn normals(&self, crease_angle_deg: f64) -> Normals {
        let cos_crease_angle = (crease_angle_deg * CREASE_PI / DEGREES_A_HALF_TURN).cos();
        let n = self.triangle_vertex.len();
        let (mut plane, mut area, mut corner) = (vec![P3::default(); n], vec![0.0; n], vec![[P3::default(); 3]; n]);
        for (i, [p0, p1, p2]) in self.triangle_vertex.iter().map(|vertices| vertices.map(usize::from)).enumerate() {
            let v0 = self.coord[p1] - self.coord[p0];
            let v1 = self.coord[p2] - self.coord[p0];
            plane[i] = cross(v0, v1);
            let length = plane[i].magnitude();
            area[i] = TRIANGLE_AREA_OF_CROSS * length;
            plane[i].normalize();
            corner[i] = [area[i] * plane[i]; 3];
        }
        let mut associates = vec![Vec::new(); self.coord.len()];
        for (i, vertices) in self.triangle_vertex.iter().enumerate() {
            for (j, &k) in vertices.iter().enumerate() {
                associates[usize::from(k)].push((i, j));
            }
        }
        for at in &associates {
            for j in 0..at.len().saturating_sub(1) {
                let (tj, cj) = at[j];
                let (plane_normal0, area0) = (plane[tj], area[tj]);
                for &(tk, ck) in &at[j + 1..] {
                    let (plane_normal1, area1) = (plane[tk], area[tk]);
                    if dot3(plane_normal0, plane_normal1) > cos_crease_angle {
                        corner[tj][cj] += area1 * plane_normal1;
                        corner[tk][ck] += area0 * plane_normal0;
                    }
                }
            }
        }
        for c in corner.iter_mut().flatten() {
            c.normalize();
        }
        Normals { rib_points: self.num_rib_points, corner, associates }
    }

    /// Each triangle into every tile its bounding box (grown by 1 mm) overlaps.
    pub fn prepare_intersections(&mut self) {
        const EXTREME: f64 = 1000000.0;
        const EPSILON: f64 = 0.1;
        self.left_border = EXTREME;
        self.right_border = -EXTREME;
        self.bottom_border = EXTREME;
        self.top_border = -EXTREME;
        for q in &self.coord {
            if q.x < self.left_border {
                self.left_border = q.x;
            }
            if q.x > self.right_border {
                self.right_border = q.x;
            }
            if q.y < self.bottom_border {
                self.bottom_border = q.y;
            }
            if q.y > self.top_border {
                self.top_border = q.y;
            }
        }
        self.left_border -= EPSILON;
        self.bottom_border -= EPSILON;
        self.right_border += EPSILON;
        self.top_border += EPSILON;
        let mut nx = ((self.right_border - self.left_border) / STANDARD_TILE_WIDTH) as i32 + 1;
        let mut ny = ((self.top_border - self.bottom_border) / STANDARD_TILE_HEIGHT) as i32 + 1;
        nx = nx.clamp(1, MAX_TILES_X as i32);
        ny = ny.clamp(1, MAX_TILES_Y as i32);
        self.num_tiles_x = nx as usize;
        self.num_tiles_y = ny as usize;
        self.tile_width = (self.right_border - self.left_border) / nx as f64;
        self.tile_height = (self.top_border - self.bottom_border) / ny as f64;
        for t in self.tile.iter_mut() {
            t.clear();
        }
        for (i, tv) in self.triangle_vertex.iter().enumerate() {
            let (mut min_x, mut min_y, mut max_x, mut max_y) = (EXTREME, EXTREME, -EXTREME, -EXTREME);
            for &v in tv {
                let p = self.coord[usize::from(v)];
                if p.x < min_x {
                    min_x = p.x;
                }
                if p.x > max_x {
                    max_x = p.x;
                }
                if p.y < min_y {
                    min_y = p.y;
                }
                if p.y > max_y {
                    max_y = p.y;
                }
            }
            min_x -= EPSILON;
            max_x += EPSILON;
            min_y -= EPSILON;
            max_y += EPSILON;
            let clamp_x = |v: i32| v.max(0).min(nx - 1) as usize;
            let clamp_y = |v: i32| v.max(0).min(ny - 1) as usize;
            let left = clamp_x(((min_x - self.left_border) / self.tile_width) as i32);
            let right = clamp_x(((max_x - self.left_border) / self.tile_width) as i32);
            let bottom = clamp_y(((min_y - self.bottom_border) / self.tile_height) as i32);
            let top = clamp_y(((max_y - self.bottom_border) / self.tile_height) as i32);
            for x in left..=right {
                for y in bottom..=top {
                    let t = &mut self.tile[x * MAX_TILES_Y + y];
                    if t.len() < MAX_TILE_TRIANGLES {
                        t.push(i as u16);
                    }
                }
            }
        }
    }

    /// The surface made ready to be cut by its strips (`cut`): the boxes about it and about each of them laid.
    pub fn prepare(&mut self) {
        let np = self.num_rib_points;
        self.whole = Bounds::about(&self.coord);
        self.strips.clear();
        self.strips.extend((1..self.num_ribs).map(|rib| Bounds::about(&self.coord[(rib - 1) * np..(rib + 1) * np])));
        self.bands.clear();
        self.bands.extend((0..self.strips.len()).step_by(QUADRUPLE).map(|i| {
            let through = (i + QUADRUPLE + 1).min(self.num_ribs);
            Bounds::about(&self.coord[i * np..through * np])
        }));
        self.seen.resize(self.coord.len(), Seen::default());
    }

    /**
        Every triangle the plane through the line cuts in a line (`is_line`), given to `each` with its cut, strip by strip
        in the order they are numbered: `cut_by_tiles`'s cuts to a few roundings, their ends in either order, each point
        seen from the line once. */
    /*
        (four corners, a and b on one rib and c and d on the next, make two triangles, of a, d, b and of a, c, d; where all
        four are left of the line, or all right of it, neither is cut)

        (of a triangle the line passes through, one corner is alone on its side, and the cut's ends are on its two edges) */
    pub fn cut(&mut self, line: &Line, mut each: impl FnMut(Cut)) {
        let np = self.num_rib_points;
        let Surface { coord, whole, strips, bands, seen, turned, .. } = self;
        if line.passes(whole) {
            return;
        }
        let facing = if *turned { -1.0 } else { 1.0 };
        let see = |rib: usize, seen: &mut [Seen]| line.sees_all(&coord[rib * np..(rib + 1) * np], &mut seen[rib * np..(rib + 1) * np]);
        let mut last = None;
        let near = strips.chunks(QUADRUPLE).zip(bands.iter()).enumerate().filter(|(_, (_, bounds))| !line.passes(bounds));
        for (i, strip) in near.flat_map(|(k, (strips, _))| strips.iter().enumerate().map(move |(j, strip)| (k * QUADRUPLE + j, strip))) {
            if line.passes(strip) {
                continue;
            }
            let (right_under, on_under) = last.take().filter(|&(rib, _)| rib == i).map_or_else(|| see(i, seen), |(_, told)| told);
            let (right_over, on_over) = see(i + 1, seen);
            last = Some((i + 1, (right_over, on_over)));
            let (under, over) = seen[i * np..(i + PAIR) * np].split_at(np);
            if on_under || on_over {
                cut_through_a_point(under, over, facing, &mut each);
                continue;
            }
            let mut quads = ((right_under ^ right_over) | (right_under ^ right_under >> 1) | (right_over ^ right_over >> 1)) & ((1 << (np - 1)) - 1);
            while quads != 0 {
                let j = quads.trailing_zeros() as usize;
                quads &= quads - 1;
                let (a, b, c, d) = (&under[j], &under[j + 1], &over[j], &over[j + 1]);
                for [p, r, t] in [[a, d, b], [a, c, d]] {
                    let [on_p, on_r, on_t] = [p, r, t].map(|corner| corner.off > 0.0);
                    if on_p == on_r && on_r == on_t {
                        continue;
                    }
                    let (lone, one, other) = if on_r == on_t { (p, r, t) } else if on_p == on_t { (r, p, t) } else { (t, p, r) };
                    let (p0, p1) = (lone.crossed_to(one), lone.crossed_to(other));
                    if is_line(p0, p1) {
                        each(Cut { p0, p1, n: facing * normal_across(p, r, t), along_an_edge: false });
                    }
                }
            }
        }
    }

    /**
        Every triangle the plane through the line cuts, given to `each` with its cut, once each, in the order the tiles
        along the line first list them (prepareIntersection, getTriangleList and getTriangleIntersection). At
        most `max` listed, a triangle once a tile it overlaps: as in the C++ the walk stops at the first tile that would
        not fit. */
    /*
        (After MOST_CUTS cuts the numbers start again: every one cleared once.)

        (a triangle whose corners are all left of the line, or all right of it, is not cut) */
    pub fn cut_by_tiles(&mut self, line: &Line, max: usize, mut each: impl FnMut(Cut)) {
        self.cuts += 1;
        if self.cuts == MOST_CUTS {
            self.sided.fill(ON);
            self.listed.fill(0);
            self.edge.iter_mut().for_each(|e| e.tested_at = 0);
            self.cuts = 1;
        }
        let (path, tiles) = self.tiles_along(line);
        let Surface { coord, triangle_vertex, triangle_edge, edge, sided, listed, cuts, tile, .. } = self;
        let cut = *cuts;
        let mut entries = 0;
        for over in path[..tiles].iter().map(|&t| &tile[t]) {
            entries += over.len();
            if entries > max {
                return;
            }
            for &t in over {
                let t = usize::from(t);
                if listed[t] == cut {
                    continue;
                }
                listed[t] = cut;
                let corners = triangle_vertex[t].map(usize::from);
                let sides = corners.map(|v| {
                    if sided[v] >> SIDE_BITS != cut {
                        sided[v] = cut << SIDE_BITS | side(coord[v], line);
                    }
                    sided[v] & SIDES
                });
                if sides[0] & sides[1] & sides[2] != ON {
                    continue;
                }
                let (mut q, mut n) = ([P2::default(); TRIPLE], 0);
                for e in triangle_edge[t] {
                    if let Some(at) = edge[usize::from(e)].crossed(cut, sided, coord, line) {
                        q[n] = at;
                        n += 1;
                    }
                }
                if n < PAIR {
                    continue;
                }
                let [c0, c1, c2] = corners.map(|v| coord[v]);
                let normal = cross(c1 - c0, c2 - c0);
                let (p0, p1) = if n == PAIR { (q[0], q[1]) } else { longest(q) };
                each(Cut { p0, p1, n: p2(normal.z, normal.x * line.along.x + normal.y * line.along.y), along_an_edge: sides.iter().filter(|&&side| side == ON).count() >= CORNERS_OF_AN_EDGE });
            }
        }
    }

    /*
        (Rather horizontal: walk the columns.)

        (Rather vertical: walk the rows.) */
    fn tiles_along(&self, line: &Line) -> ([usize; MOST_TILES_CROSSED], usize) {
        let (mut path, mut n) = ([0; MOST_TILES_CROSSED], 0);
        let mut pass = |x: i32, y: i32| {
            if x >= 0 && (x as usize) < self.num_tiles_x && y >= 0 && (y as usize) < self.num_tiles_y {
                path[n] = x as usize * MAX_TILES_Y + y as usize;
                n += 1;
            }
        };
        let (q, mut v) = (line.point, line.along);
        let (nx, ny) = (self.num_tiles_x as i32, self.num_tiles_y as i32);
        if v.y.abs() <= v.x.abs() * self.tile_height / self.tile_width {
            if v.x < 0.0 {
                v.x = -v.x;
                v.y = -v.y;
            }
            let mut y = q.y + (self.left_border - q.x) * v.y / v.x;
            let delta_y = v.y * self.tile_width / v.x;
            let mut tile_y = ((y - self.bottom_border) / self.tile_height) as i32;
            if v.y > 0.0 {
                let mut next_border_y = self.bottom_border + (tile_y + 1) as f64 * self.tile_height;
                for tile_x in 0..nx {
                    pass(tile_x, tile_y);
                    if y + delta_y > next_border_y {
                        tile_y += 1;
                        next_border_y += self.tile_height;
                        pass(tile_x, tile_y);
                    }
                    y += delta_y;
                }
            } else {
                let mut next_border_y = self.bottom_border + tile_y as f64 * self.tile_height;
                for tile_x in 0..nx {
                    pass(tile_x, tile_y);
                    if y + delta_y < next_border_y {
                        tile_y -= 1;
                        next_border_y -= self.tile_height;
                        pass(tile_x, tile_y);
                    }
                    y += delta_y;
                }
            }
        } else {
            if v.y < 0.0 {
                v.x = -v.x;
                v.y = -v.y;
            }
            let mut x = q.x + (self.bottom_border - q.y) * v.x / v.y;
            let delta_x = v.x * self.tile_height / v.y;
            let mut tile_x = ((x - self.left_border) / self.tile_width) as i32;
            if v.x > 0.0 {
                let mut next_border_x = self.left_border + (tile_x + 1) as f64 * self.tile_width;
                for tile_y in 0..ny {
                    pass(tile_x, tile_y);
                    if x + delta_x > next_border_x {
                        tile_x += 1;
                        next_border_x += self.tile_width;
                        pass(tile_x, tile_y);
                    }
                    x += delta_x;
                }
            } else {
                let mut next_border_x = self.left_border + tile_x as f64 * self.tile_width;
                for tile_y in 0..ny {
                    pass(tile_x, tile_y);
                    if x + delta_x < next_border_x {
                        tile_x -= 1;
                        next_border_x -= self.tile_width;
                        pass(tile_x, tile_y);
                    }
                    x += delta_x;
                }
            }
        }
        (path, n)
    }
}

/// A triangle's normal across the tract and along the cutting line, from its corners as seen.
#[inline(always)]
fn normal_across(p: &Seen, r: &Seen, t: &Seen) -> P2 {
    let (r, t) = (r.from(p), t.from(p));
    p2(r.off * t.along - r.along * t.off, r.across * t.off - r.off * t.across)
}

/**
    `Surface::cut` on a strip with a point on the line, within the cutting's tolerance: every edge whose ends are not both on
    one side of it tested, as getTriangleIntersection tests it. */
#[inline(never)]
fn cut_through_a_point(under: &[Seen], over: &[Seen], facing: f64, each: &mut dyn FnMut(Cut)) {
    for (&[ref a, ref b], &[ref c, ref d]) in under.array_windows().zip(over.array_windows()) {
        for corners in [[a, d, b], [a, c, d]] {
            let on = corners.map(Seen::side);
            if on[0] & on[1] & on[2] != ON {
                continue;
            }
            let [p, r, t] = corners;
            let crossed = |from: usize, to: usize| if on[from] & on[to] == ON { corners[from].may_cross_to(corners[to]) } else { None };
            let (p0, p1) = match [crossed(0, 1), crossed(1, 2), crossed(2, 0)] {
                [Some(a), Some(b), None] | [Some(a), None, Some(b)] | [None, Some(a), Some(b)] => (a, b),
                [Some(a), Some(b), Some(c)] => longest([a, b, c]),
                _ => continue,
            };
            if is_line(p0, p1) {
                let along_an_edge = on.iter().filter(|&&side| side == ON).count() >= CORNERS_OF_AN_EDGE;
                each(Cut { p0, p1, n: facing * normal_across(p, r, t), along_an_edge });
            }
        }
    }
}

/// Of the three crossings of a triangle's edges, the two furthest apart.
fn longest(q: [P2; TRIPLE]) -> (P2, P2) {
    let l = [(q[0] - q[1]).square_magnitude(), (q[1] - q[2]).square_magnitude(), (q[2] - q[0]).square_magnitude()];
    if l[0] >= l[1] && l[0] >= l[2] {
        (q[0], q[1])
    } else if l[1] >= l[2] {
        (q[1], q[2])
    } else {
        (q[2], q[0])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A floor sunk by a centimetre sweeps its own area's worth, one raised takes it back, one slid along itself nothing, and one turned over sweeps the other way.
    #[test]
    fn a_surface_sweeps_what_it_passes() {
        let floor = |down: f64, along: f64, way: f64| -> Surface {
            let mut s = Surface::new(5, 4);
            (0..5).flat_map(|rib| (0..4).map(move |k| (rib, k))).for_each(|(rib, k)| s.set(rib, k, crate::geometry::p3(rib as f64 + along, -down, way * k as f64)));
            s
        };
        let was = floor(0.0, 0.0, 1.0).coord;
        for (down, along, swept) in [(1.0, 0.0, 12.0), (-0.5, 0.0, -6.0), (0.0, 0.3, 0.0), (0.2, 0.3, 2.4)] {
            assert!((floor(down, along, 1.0).swept_cm3(&was) - swept).abs() < 1e-9, "{down} {along}");
        }
        assert!((floor(1.0, 0.0, -1.0).swept_cm3(&floor(0.0, 0.0, -1.0).coord) + 12.0).abs() < 1e-9);
    }
    use crate::geometry::p3;

    /// The sides and projections of both even and odd ribs, including an exact hit and both tolerance edges.
    #[test]
    fn ribs_of_each_width_are_seen_as_one_point_at_a_time() {
        let line = Line::along(p2(0.0, 0.0), p2(0.0, 1.0));
        for count in 1..=u32::BITS as usize {
            for near in [-CUT_TOLERANCE_CM, 0.0, CUT_TOLERANCE_CM, 1.0] {
                let mut points: Vec<_> = (0..count).map(|i| p3(if i % 2 == 0 { 0.5 } else { -0.5 }, i as f64, 1.0)).collect();
                points[count - 1].x = near;
                let mut seen = vec![Seen::default(); count];
                let (right, touches) = line.sees_all(&points, &mut seen);
                let mut expected = 0;
                for (i, (&point, &at)) in points.iter().zip(&seen).enumerate() {
                    assert_eq!(at, line.sees(point));
                    expected |= u32::from(at.off > 0.0) << i;
                }
                assert_eq!(right, expected);
                assert_eq!(touches, near.abs() <= CUT_TOLERANCE_CM);
            }
        }
    }

    /**
        A cut in a point is no line. A strip between two ribs of three points each, cut half way between them: its
        triangles are cut in lines, but for the one between two points of a rib that are in one place to a few
        roundings -- a triangle of no area, whose two long sides the plane meets at one point. That cut's two ends are
        not the same to the bit, so VocalTractLab's own check (insertLowerProfileLine's P0.x == P1.x) lets it through. */
    #[test]
    fn a_cut_in_a_point_is_no_line() {
        const ROUNDINGS: f64 = 4.0;
        let mut strip = Surface::new(2, 3);
        let ribs = [[p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 1.0), p3(0.0, 0.0, 1.0 + ROUNDINGS * f64::EPSILON)], [p3(1.0, 0.0, 0.0), p3(1.0, 0.0, 1.0), p3(1.0, 0.0, 2.0)]];
        for (rib, points) in ribs.iter().enumerate() {
            for (point, at) in points.iter().enumerate() {
                strip.set(rib, point, *at);
            }
        }
        strip.prepare_intersections();
        strip.prepare();
        let line = Line::along(p2(0.5, -1.0), p2(0.0, 1.0));
        let (mut cuts, mut by_tiles): (Vec<(P2, P2)>, Vec<(P2, P2)>) = Default::default();
        strip.cut(&line, |cut| cuts.push((cut.p0, cut.p1)));
        strip.cut_by_tiles(&line, usize::MAX, |cut| by_tiles.push((cut.p0, cut.p1)));
        assert_eq!(by_tiles.len(), strip.num_triangles(), "every triangle of the strip is cut");
        let lines: Vec<bool> = by_tiles.iter().map(|(p0, p1)| is_line(*p0, *p1)).collect();
        assert_eq!(lines, [true, true, false, true], "the cuts: {by_tiles:?}");
        let (p0, p1) = by_tiles[2];
        assert!(p0 != p1, "the cut in a point has its two ends the same to the bit ({p0:?}): VocalTractLab's own check would have left it out");
        assert_eq!(cuts.len(), strip.num_triangles() - 1, "the voice's own cuts leave it out: {cuts:?}");
    }

    /**
        The strips' cuts are the tiles' that are lines, to a few roundings: a sheet folded over itself, its triangles named
        either way about, cut along lines at every slant through and beside it, some through its points and along its ribs. */
    #[test]
    fn the_strips_cuts_are_the_tiles() {
        const RIBS: usize = 19;
        const POINTS: usize = 7;
        const SLANTS: usize = 48;
        const APART_CM: f64 = 1e-9;
        let mut sheet = Surface::new(RIBS, POINTS);
        for rib in 0..RIBS {
            for point in 0..POINTS {
                let (along, across) = (rib as f64 / (RIBS - 1) as f64, point as f64 / (POINTS - 1) as f64);
                let turn = std::f64::consts::TAU * along;
                sheet.set(rib, point, p3(4.0 * along + turn.sin(), 1.0 + (2.0 * turn).cos() - across * across, 3.0 * across - 1.5));
            }
        }
        let there = |a: P2, b: P2| (a - b).magnitude() < APART_CM;
        let same = |a: &Cut, b: &Cut| a.along_an_edge == b.along_an_edge && there(a.n, b.n) && (there(a.p0, b.p0) && there(a.p1, b.p1) || there(a.p0, b.p1) && there(a.p1, b.p0));
        let (mut cuts, mut along_edges) = (0, 0);
        for _ in 0..2 {
            sheet.prepare_intersections();
            sheet.prepare();
            let mut flat = sheet.clone();
            flat.bands.fill(flat.whole);
            let through = [p2(2.0, 1.0), p2(9.0, 9.0), sheet.get(5, 3).to_p2(), sheet.get(12, 0).to_p2()];
            let slants = (0..SLANTS).map(|k| std::f64::consts::TAU * k as f64 / SLANTS as f64).map(|a| p2(a.cos(), a.sin()));
            for (q, v) in through.into_iter().flat_map(|q| slants.clone().map(move |v| (q, v))).chain([(sheet.get(5, 0).to_p2(), sheet.get(5, 6).to_p2() - sheet.get(5, 0).to_p2())]) {
                let (line, mut by_strips, mut by_tiles) = (Line::along(q, v), Vec::new(), Vec::new());
                sheet.cut(&line, |cut| by_strips.push(cut));
                let mut without_bands = by_strips.iter();
                flat.cut(&line, |cut| {
                    let with = without_bands.next().expect("a cut in the same order with band bounds");
                    assert_eq!((with.p0, with.p1, with.n, with.along_an_edge), (cut.p0, cut.p1, cut.n, cut.along_an_edge));
                });
                assert!(without_bands.next().is_none());
                sheet.cut_by_tiles(&line, usize::MAX, |cut| if is_line(cut.p0, cut.p1) { by_tiles.push(cut) });
                assert_eq!(by_strips.len(), by_tiles.len(), "through {q:?} along {v:?}");
                for cut in &by_strips {
                    let twin = by_tiles.iter().position(|other| same(cut, other)).unwrap_or_else(|| panic!("through {q:?} along {v:?}: {cut:?} is none of the tiles' cuts"));
                    by_tiles.swap_remove(twin);
                }
                cuts += by_strips.len();
                along_edges += by_strips.iter().filter(|cut| cut.along_an_edge).count();
            }
            sheet.swap_triangle_orientation();
        }
        assert!(cuts > 0 && along_edges > 0, "{cuts} cuts, {along_edges} along an edge");
    }
}
