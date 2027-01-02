/*
    From the surfaces to the tube (VocalTract.cpp calcCenterLine, calcCrossSections, getCrossProfiles,
    crossSectionsToTubeSections, getTube): a center line from glottis to lips (the "mu-line" around the tongue body,
    smoothed); at each of its 129 points the surfaces cut by the plane normal to it, the cuts sampled across the tract
    (96 samples over 5.5 cm) into an upper and a lower profile, the tongue merged in, the open part kept; the profile's
    area and perimeter; and those read into the 40 tube sections, their lengths growing along the mouth. Each expression
    in the C++'s order. */
use crate::geometry::{p2, P2, P3};
use crate::rules::rules24;
use crate::surface::{Cut, Line};
use crate::v24::passive::cubic_step;
use crate::v24::tissue::{self, Tissue};
use crate::v24::tract::*;
use crate::v24::tube::{Articulator, MIN_AREA_CM2};
use std::f64::consts::PI;
use std::ops::Range;
use musebots_registry::arithmetic::{HALF, PAIR, TWO};
use musebots_registry::units::DPA_PER_CM_H2O;

// (2.4's list: twice 2.3's, and its overflow said; still a bound, past which a tile is dropped.)
pub const MAX_LIST_ENTRIES: usize = 2048;

// The surfaces cut for the profiles, the upper-posterior ones first.
const PROFILE_SURFACES: [usize; 10] = [UPPER_COVER, UPPER_TEETH, UPPER_LIP, UVULA, LOWER_COVER, LOWER_TEETH, LOWER_LIP, EPIGLOTTIS, LEFT_COVER, RADIATION];

type Profile = [f64; NUM_PROFILE_SAMPLES];

/// The samples up to the midline: all that is laid of the covers, the teeth and the lips, a profile's other half their mirror.
const HALF_WAY: usize = NUM_PROFILE_SAMPLES / 2;

/// The surface each sample up to the midline is of.
type Owners = [u8; HALF_WAY];
const NOBODY: u8 = u8::MAX;
const _: () = assert!(NUM_SURFACES <= NOBODY as usize && EXTREME_PROFILE_VALUE == INVALID_PROFILE_SAMPLE, "a surface's number is an owner's, and an upper profile's sample nothing reaches is marked missing as it is");

/*
    A cut's line sampled across the tract into a profile (insertUpperProfileLine and its two siblings): its samples'
    heights at each whole sample after its start, from where its extended segment begins to where it ends; none past the
    midline (`HALF_WAY`). */
#[inline(always)]
fn sample_line<const MENDED: bool>(p0: P2, p1: P2, mut each: impl FnMut(usize, f64)) {
    sample_line_marked::<HALF_WAY, MENDED>(p0, p1, |i, y, _| each(i, y));
}

/**
    `sample_line` over a profile's first `SAMPLES`, each with whether it lies on the cut itself: the cut's line is run on a
    hundredth of a centimetre at either end before it is sampled (2.4's LENGTH_INC, which bridges the gaps between cuts),
    and a sample in that run-on is no crossing of the surface. `MENDED`, its heights from its own slope and its ends'
    samples by one multiplication, the same to a few roundings; else in the C++'s order, to the bit. */
/*
    (no sample even as far out as the whole run-on reaches: none) */
#[inline(always)]
fn sample_line_marked<const SAMPLES: usize, const MENDED: bool>(mut p0: P2, mut p1: P2, mut each: impl FnMut(usize, f64, bool)) {
    if p0.x == p1.x {
        return;
    }
    p0.x += 0.5 * PROFILE_LENGTH;
    p1.x += 0.5 * PROFILE_LENGTH;
    if p0.x > p1.x {
        std::mem::swap(&mut p0, &mut p1);
    }
    let (from, to) = (p0.x, p1.x);
    const LENGTH_INC: f64 = 0.01;
    if MENDED {
        const SAMPLES_A_CM: f64 = NUM_PROFILE_SAMPLES as f64 / PROFILE_LENGTH;
        let within = |run_on: f64| (((from - run_on) * SAMPLES_A_CM) as i32 + 1).max(0)..=(((to + run_on) * SAMPLES_A_CM) as i32).min(SAMPLES as i32 - 1);
        if within(LENGTH_INC).is_empty() {
            return;
        }
        let v = p1 - p0;
        let slope = v.y / v.x;
        for i in within(LENGTH_INC / (1.0 + slope * slope).sqrt()) {
            let x = i as f64 * PROFILE_SAMPLE_LENGTH;
            each(i as usize, p0.y + (x - from) * slope, x >= from && x <= to);
        }
        return;
    }
    let mut v = p1 - p0;
    v.normalize();
    p0 -= LENGTH_INC * v;
    p1 += LENGTH_INC * v;
    let first = (p0.x / PROFILE_SAMPLE_LENGTH) as i32;
    let last = (p1.x / PROFILE_SAMPLE_LENGTH) as i32;
    if first == last {
        return;
    }
    let dx = PROFILE_SAMPLE_LENGTH;
    let dy = (p1.y - p0.y) * dx / (p1.x - p0.x);
    let mut y = p0.y + ((first as f64 + 1.0) * dx - p0.x) * dy / dx;
    for i in first + 1..=last.min(SAMPLES as i32 - 1) {
        if i >= 0 {
            let x = i as f64 * dx;
            each(i as usize, y, x >= from && x <= to);
        }
        y += dy;
    }
}

/**
    A cut of the tongue met at a profile's sample (`VocalTract::wall_profiles`): the sample; whether the tongue's
    surface faces up the cutting line there; whether the sample lies on the cut itself, not in its line's run-on
    (`sample_line_marked`); and the height (cm).

    `edge_on`: Whether the cutting plane meets the cut's triangle along an edge (`Cut::along_an_edge`). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Crossing {
    sample: u8,
    up: bool,
    own: bool,
    edge_on: bool,
    height: f64,
}

/**
    How near over a crossing facing up one facing down may lie and be the same fold of the tongue's surface, met at
    its edge (cm): a hundred times the cutting's tolerance (`surface::CUT_TOLERANCE_CM`), within which a vertex is
    on the cutting plane and both sides of a fold through it are cut at its height. */
const FOLD_TIE_CM: f64 = 1e-4;

fn insert_upper<const MENDED: bool>(p0: P2, p1: P2, surface: usize, upper: &mut Profile, owner: &mut Owners) {
    sample_line::<MENDED>(p0, p1, |i, y| {
        if y <= upper[i] && y >= MIN_PROFILE_VALUE && y <= MAX_PROFILE_VALUE {
            upper[i] = y;
            owner[i] = surface as u8;
        }
    });
}

fn insert_lower<const MENDED: bool>(p0: P2, p1: P2, surface: usize, lower: &mut Profile, owner: &mut Owners) {
    sample_line::<MENDED>(p0, p1, |i, y| {
        if y >= lower[i] && y >= MIN_PROFILE_VALUE && y <= MAX_PROFILE_VALUE {
            lower[i] = y;
            owner[i] = surface as u8;
        }
    });
}

// The lower cover into the lower profile, and into the upper where nothing has defined it yet.
fn insert_lower_cover<const MENDED: bool>(p0: P2, p1: P2, surface: usize, upper: &mut Profile, upper_owner: &mut Owners, lower: &mut Profile, lower_owner: &mut Owners) {
    sample_line::<MENDED>(p0, p1, |i, y| {
        if y >= MIN_PROFILE_VALUE && y <= MAX_PROFILE_VALUE {
            if y >= lower[i] {
                lower[i] = y;
                lower_owner[i] = surface as u8;
            }
            if upper[i] == EXTREME_PROFILE_VALUE && y <= upper[i] {
                upper[i] = y;
                upper_owner[i] = surface as u8;
            }
        }
    });
}

/**
    The walls along a cutting line (`VocalTract::wall_profiles`): the articulator under the midline; the first and last
    samples their profiles reach; and whether air lies under the tongue's own top (`VocalTract::whole_lower`). */
pub(crate) struct Walls {
    articulator: Articulator,
    leftmost: usize,
    rightmost: usize,
    air_under_the_tongue: bool,
    lips: bool,
}

/**
    What the walls enclose along a cutting line (`cut_passage_over`; cm, cm^2): the passage's area and its perimeter, the
    whole area between the walls, which the passage's is where nothing is cut out of it, and of that the air under the
    tongue's own top; and as much of the passage as flesh that has met leaves open, how far shut it then holds it, and a lower
    lip's `across` (v24::tract::CrossSection). */
pub(crate) struct Passage {
    pub(crate) area: f64,
    pub(crate) circ: f64,
    pub(crate) whole: f64,
    pub(crate) under: f64,
    pub(crate) parted: f64,
    pub(crate) pressed: f64,
    pub(crate) across: f64,
}

/// What lies along a cutting line that may meet: the tongue considered, and both lips cut with no teeth between them.
#[derive(Clone, Copy)]
pub(crate) struct Between {
    tongue: bool,
    lips: bool,
}

impl VocalTract {
    /*
        (The anterior end at the lip rib point more posterior of the two: Lindblom 2007's spread lips.)

        (Each fails as the C++'s functions fail: at t 1e6, the point (0, 0).)

        (2.4: the lower contour, the tongue and the epiglottis each crossed farthest along the line.)

        The nu-line: the mu-line's centres smoothed over a 2-cm window. (Mended, no piece of it counts for longer than so
        many times the way along the tongue it spans: a gap that opens before the teeth is as deep at its first as ever, and
        its depth, told in the line's own length, would throw every plane beyond it.)

        Its ends on the glottis and the lips.

        (Mended, it is read beside every corner of the outlines too, on either side: what a corner bounds may be as narrow as it likes.)

        The normals turned, coarse to fine, so that no two neighbours cross. (Mended, by `keep_planes_apart`: 2.4's turning
        begins at once where a neighbour comes within a line's reach, and its reach changes at once where it passes an edge.)

        (2.4: a line turned has its reach found again at once, before the finer lines are checked against
        it; 2.3 found them all after.) */
    pub(crate) fn calc_center_line(&mut self) {
        const SKIPPED_LIP_POINTS: usize = 1;
        const N: usize = NUM_CENTERLINE_POINTS;
        let tc = p2(self.param[TCX].limited_x, self.param[TCY].limited_x);
        let (rx, ry) = (self.anatomy.tongue_center_radius_x_cm, self.anatomy.tongue_center_radius_y_cm);
        let mut min_y = self.upper_outline.control_point(0).y;
        let r = self.lower_outline.control_point(0);
        if r.y > min_y {
            min_y = r.y;
        }
        let mut max_x = self.upper_outline.control_point((self.upper_outline.num_points() - 1 - SKIPPED_LIP_POINTS) as i32).x;
        let r = self.lower_outline.control_point((self.lower_outline.num_points() - 1 - SKIPPED_LIP_POINTS) as i32);
        if r.x < max_x {
            max_x = r.x;
        }
        let mu = [tc.y - min_y, 0.5 * PI * 0.5 * (rx + ry), max_x - tc.x];
        let mu_length = mu[0] + mu[1] + mu[2];
        let read = |pos: f64| -> P2 {
            let (p, v) = if pos <= mu[0] {
                (p2(tc.x - rx, tc.y - mu[0] + pos), p2(-1.0, 0.0))
            } else if pos <= mu[0] + mu[1] {
                let angle = PI - 0.5 * PI * (pos - mu[0]) / mu[1];
                let (c, s) = (angle.cos(), angle.sin());
                let mut v = p2(rx * c, ry * s);
                v.normalize();
                (p2(tc.x + rx * c, tc.y + ry * s), v)
            } else {
                (p2(tc.x + pos - mu[0] - mu[1], tc.y + ry), p2(0.0, 1.0))
            };
            let none = (1000000.0, p2(0.0, 0.0));
            let r0 = self.upper_outline.special_intersection_v24(p, v);
            let r1 = self.lower_outline.intersection_with_greatest_t(p, v);
            let r2 = self.tongue_outline.intersection_with_greatest_t(p, v);
            let r3 = self.epiglottis_outline.intersection_with_greatest_t(p, v);
            let ok = [r0.is_some(), r1.is_some(), r2.is_some(), r3.is_some()];
            let t = [r0.unwrap_or(none).0, r1.unwrap_or(none).0, r2.unwrap_or(none).0, r3.unwrap_or(none).0];
            let s = [r0.unwrap_or(none).1, r1.unwrap_or(none).1, r2.unwrap_or(none).1, r3.unwrap_or(none).1];
            let top = 0;
            let mut bottom = 1;
            if ok[0] {
                let mut t_max = -1000000.0;
                if ok[1] && t[1] > t_max {
                    t_max = t[1];
                    bottom = 1;
                }
                if ok[2] && t[2] > t_max {
                    t_max = t[2];
                    bottom = 2;
                }
                if ok[3] && t[3] > t_max {
                    bottom = 3;
                }
            }
            HALF * (s[top] + s[bottom])
        };
        let mut nu_line = Vec::with_capacity(PAIR * N);
        nu_line.push(P2::default());
        let mut last = (0.0, read(0.0));
        nu_line.push(last.1);
        let mut ways = Vec::with_capacity(PAIR * N);
        ways.push(0.0);
        let mut read_at: Vec<f64> = (1..N).map(|i| mu_length * i as f64 / (N - 1) as f64).collect();
        if self.mended {
            let corners = [&self.upper_outline, &self.lower_outline, &self.tongue_outline, &self.epiglottis_outline];
            for corner in corners.iter().flat_map(|outline| (0..outline.num_points()).map(|k| outline.control_point(k as i32))) {
                let from = corner - tc;
                let at = if from.x >= 0.0 {
                    mu[0] + mu[1] + from.x
                } else if from.y <= 0.0 {
                    mu[0] + from.y
                } else {
                    mu[0] + mu[1] * (PI - (from.y / ry).atan2(from.x / rx)) / (0.5 * PI)
                };
                read_at.extend([at - BESIDE_CORNER_CM, at + BESIDE_CORNER_CM].into_iter().filter(|x| (0.0..mu_length).contains(x)));
            }
            read_at.sort_by(f64::total_cmp);
        }
        for pos in read_at {
            let next = (pos, read(pos));
            if self.mended {
                let mut found = Vec::new();
                edges(&last, &next, EDGE_HALVINGS, &mut |a, b| (HALF * (a.0 + b.0), read(HALF * (a.0 + b.0))), &|a, m, b| [((m.1 - HALF * (a.1 + b.1)).magnitude() / EDGE_CM, 0.0), (0.0, 0.0)], [Asks::Where, Asks::Nothing], &mut found);
                nu_line.extend(found.iter().map(|(x, _)| x.1));
                ways.extend(found.iter().map(|(x, _)| x.0));
            }
            nu_line.push(next.1);
            ways.push(next.0);
            last = next;
        }
        let points = nu_line.len() - 1;
        nu_line.push(P2::default());
        let mut nu_line_length = 0.0;
        let mut nu = vec![0.0; points + PAIR];
        for i in 1..points {
            nu[i] = nu_line_length;
            let length = (nu_line[i + 1] - nu_line[i]).magnitude();
            nu_line_length += if self.mended { length.min(STEEPEST * (ways[i] - ways[i - 1])) } else { length };
        }
        nu[points] = nu_line_length;
        const RANGE_LENGTH: f64 = 2.0;
        const HALF_RANGE_LENGTH: f64 = 0.5 * RANGE_LENGTH;
        nu_line[0] = nu_line[1] + p2(0.0, -HALF_RANGE_LENGTH);
        nu_line[points + 1] = nu_line[points] + p2(HALF_RANGE_LENGTH, 0.0);
        nu[0] = -HALF_RANGE_LENGTH;
        nu[points + 1] = nu[points] + HALF_RANGE_LENGTH;
        let mut range_index = [0usize; 2];
        let mut range_point = [P2::default(); 2];
        for i in 0..N {
            let rp0 = nu_line_length * i as f64 / (N - 1) as f64 - HALF_RANGE_LENGTH;
            let range_pos = [rp0, rp0 + RANGE_LENGTH];
            for k in 0..2 {
                while range_index[k] < points && range_pos[k] > nu[range_index[k] + 1] {
                    range_index[k] += 1;
                }
                let ri = range_index[k];
                let d = (range_pos[k] - nu[ri]) / (nu[ri + 1] - nu[ri]);
                range_point[k] = nu_line[ri] + d * (nu_line[ri + 1] - nu_line[ri]);
            }
            let mut c = p2(0.0, 0.0);
            let mut from = (range_pos[0], range_point[0]);
            for k in range_index[0] + 1..=range_index[1] + 1 {
                let to = if k > range_index[1] { (range_pos[1], range_point[1]) } else { (nu[k], nu_line[k]) };
                let length = if self.mended { to.0 - from.0 } else { (to.1 - from.1).magnitude() };
                c += length * HALF * (from.1 + to.1);
                from = to;
            }
            self.center_line[i].point = c / RANGE_LENGTH;
        }
        let q0 = self.upper_outline.control_point(0);
        let q1 = self.lower_outline.control_point(0);
        let x = self.center_line[0].point.x;
        let y = q0.y + (q1.y - q0.y) * (x - q0.x) / (q1.x - q0.x);
        self.center_line[0].point.y = y;
        for i in 0..4 {
            if self.center_line[i].point.y < y {
                self.center_line[i].point.y = y;
            }
        }
        self.center_line[0].normal = q0 - q1;
        self.center_line[0].normal.normalize();
        self.center_line[N - 1].normal = p2(0.0, 1.0);
        let x = self.center_line[N - 1].point.x;
        for i in N - 4..N {
            if self.center_line[i].point.x > x {
                self.center_line[i].point.x = x;
            }
        }
        self.center_line_length = 0.0;
        for i in 0..N - 1 {
            self.center_line[i].pos = self.center_line_length;
            let d = (self.center_line[i + 1].point - self.center_line[i].point).magnitude();
            self.center_line_length += d;
        }
        self.center_line[N - 1].pos = self.center_line_length;
        for i in 1..N - 1 {
            let a = self.center_line[i].point - self.center_line[i - 1].point;
            let b = self.center_line[i + 1].point - self.center_line[i].point;
            self.center_line[i].normal = p2(-a.y - b.y, a.x + b.x);
            self.center_line[i].normal.normalize();
        }
        if self.mended {
            self.keep_planes_apart();
            return;
        }
        for i in 0..N {
            self.center_line[i].reserved = 0.0;
            self.set_cut_limits(i, true);
        }
        for i in 0..NUM_CENTERLINE_POINTS_EXPONENT {
            let num_to_check = 1 << i;
            let distance = 1 << (NUM_CENTERLINE_POINTS_EXPONENT - i);
            let mut index = distance / 2;
            for _ in 0..num_to_check {
                self.verify_center_line_normal(index - distance / 2, index, index + distance / 2);
                if self.center_line[index].reserved != 0.0 {
                    self.center_line[index].reserved = 0.0;
                    self.set_cut_limits(index, false);
                }
                index += distance;
            }
        }
    }

    /**
        The planes across the middle line turned as little as keeps any two from crossing within `PLANES_REACH_CM` of it:
        none turns from the next by more than their way apart over that reach. Of all that keep to it, the mean of the
        least and the greatest that hold every plane where it was, on one side (McShane's extensions), so that each goes with the line
        as evenly as it moves; the glottis's and the lips' own stand. */
    fn keep_planes_apart(&mut self) {
        const N: usize = NUM_CENTERLINE_POINTS;
        let line = &mut self.center_line;
        let mut turned = [0.0f64; N];
        turned[0] = line[0].normal.y.atan2(line[0].normal.x);
        for i in 1..N {
            let (a, b) = (line[i - 1].normal, line[i].normal);
            turned[i] = turned[i - 1] + (a.x * b.y - a.y * b.x).atan2(a.x * b.x + a.y * b.y);
        }
        let most: [f64; N] = std::array::from_fn(|i| if i + 1 < N { (line[i + 1].pos - line[i].pos) / PLANES_REACH_CM } else { 0.0 });
        let (mut over, mut under) = (turned, turned);
        for i in 1..N {
            over[i] = over[i].max(over[i - 1] - most[i - 1]);
            under[i] = under[i].min(under[i - 1] + most[i - 1]);
        }
        for i in (0..N - 1).rev() {
            over[i] = over[i].max(over[i + 1] - most[i]);
            under[i] = under[i].min(under[i + 1] + most[i]);
        }
        let whole = line[N - 1].pos;
        for i in 1..N - 1 {
            let [from_first, from_last] = [line[i].pos, whole - line[i].pos].map(|way| way / PLANES_REACH_CM);
            let least = (turned[0] - from_first).max(turned[N - 1] - from_last);
            let greatest = (turned[0] + from_first).min(turned[N - 1] + from_last);
            let to = (HALF * (over[i] + under[i])).min(greatest).max(least);
            line[i].normal = p2(to.cos(), to.sin());
        }
    }

    // A cut line's reach up to the upper contour and down to the lower or the tongue, whichever is nearer.
    fn set_cut_limits(&mut self, i: usize, mark: bool) {
        let (p, n) = (self.center_line[i].point, self.center_line[i].normal);
        let r0 = self.upper_outline.special_intersection_v24(p, n);
        let r1 = self.lower_outline.intersection_with_greatest_t(p, n);
        let r2 = self.tongue_outline.intersection_with_greatest_t(p, n);
        let c = &mut self.center_line[i];
        match r0 {
            Some((t, _)) => c.max = t,
            None => {
                c.max = 3.0;
                if mark {
                    c.reserved = 1.0;
                }
            }
        }
        c.min = match (r1, r2) {
            (Some((t1, _)), Some((t2, _))) => {
                if t1 > t2 {
                    t1
                } else {
                    t2
                }
            }
            (None, Some((t2, _))) => t2,
            (Some((t1, _)), None) => t1,
            (None, None) => {
                if mark {
                    c.reserved = 1.0;
                }
                -3.0
            }
        };
    }

    // (2.4 reads the middle line again before the right neighbour, as the left's check left it; 2.3 kept it.)
    fn verify_center_line_normal(&mut self, l: usize, m: usize, r: usize) {
        for side in [l, r] {
            let p = self.center_line[m].point;
            let v = self.center_line[m].normal;
            let s_ = self.center_line[side];
            let rr = s_.point + s_.min * s_.normal;
            let w = s_.point + s_.max * s_.normal - rr;
            let q = p - rr;
            let denominator = v.x * w.y - v.y * w.x;
            if denominator != 0.0 {
                let s = (v.x * q.y - q.x * v.y) / denominator;
                if (0.0..=1.0).contains(&s) {
                    let t = (w.x * q.y - q.x * w.y) / denominator;
                    let c = &mut self.center_line[m];
                    if t <= 0.0 && t >= c.min {
                        c.normal = c.point - rr;
                        c.normal.normalize();
                        c.reserved = 1.0;
                    } else if t >= 0.0 && t <= c.max {
                        c.normal = rr + w - c.point;
                        c.normal.normalize();
                        c.reserved = 1.0;
                    }
                }
            }
        }
    }

    /*
        The velopharyngeal port: its area and where it is along the center line.
        (2.4: VO is the port's area itself.)

        The incisors' position along the center line (kept from the last frame where none is found, as the C++).

        Right of the tongue tip's front, a cut tongue is the mouth floor.

        Around the upper incisors never under 15 mm^2 (the gaps between the teeth: /f, v/, "th"), or over the lower lip and the
        tongue what the anatomy says they leave open there, a slit as wide as they lie under the teeth; or a tongue's groove,
        where that is wider.

        The tongue sides' bracing keeps a minimum area at the tongue back and at its tip.

        (the whole never under the passage: where the incisors' gaps or the tongue's sides keep the passage open
        beyond what the profiles show, the walls are where the passage has them)
        (and of what the whole holds beside the passage, never more under the tongue's top than there is) */
    pub(crate) fn calc_cross_sections(&mut self, with_tissue: bool) {
        let mut upper = [0.0; NUM_PROFILE_SAMPLES];
        let mut lower = [0.0; NUM_PROFILE_SAMPLES];
        let tip_radius = self.anatomy.tongue_tip_radius_cm;
        let cheek = self.cheek();
        for i in 0..NUM_CENTERLINE_POINTS {
            let (p, n) = (self.center_line[i].point, self.center_line[i].normal);
            let mut tissue = Tissue::default();
            let (articulator, Passage { area, circ, whole, under, parted, pressed, across }) = self.profile(p, n, &mut upper, &mut lower, true, with_tissue.then_some(&mut tissue));
            self.cross_section[i] = CrossSection { area, whole, under, parted, pressed, circ, across, pos: self.center_line[i].pos, articulator, read_for: [true; PAIR], tissue };
        }
        let (mut cuts, mut lines) = (Vec::with_capacity(PAIR * NUM_CENTERLINE_POINTS), Vec::with_capacity(PAIR * NUM_CENTERLINE_POINTS));
        let mut own = [0usize; NUM_CENTERLINE_POINTS];
        for i in 0..NUM_CENTERLINE_POINTS {
            own[i] = cuts.len();
            cuts.push(self.cross_section[i]);
            lines.push((self.center_line[i].point, self.center_line[i].normal));
            if i + 1 < NUM_CENTERLINE_POINTS && self.mended {
                let ends = [i, i + 1].map(|k| (self.cross_section[k], (self.center_line[k].point, self.center_line[k].normal)));
                let mut found = Vec::new();
                edges(
                    &ends[0],
                    &ends[1],
                    EDGE_HALVINGS,
                    &mut |a, b| {
                        let (p, mut v) = (HALF * (a.1 .0 + b.1 .0), a.1 .1 + b.1 .1);
                        let v = v.normalize();
                        let (articulator, Passage { area, circ, whole, under, parted, pressed, across }) = self.cross_profiles(p, v, &mut upper, &mut lower, true);
                        (CrossSection { area, whole, under, parted, pressed, circ, across, pos: HALF * (a.0.pos + b.0.pos), articulator, read_for: [true; PAIR], tissue: Tissue::default() }, (p, v))
                    },
                    &|a, m, b| {
                        let off = |get: fn(&CrossSection) -> f64| {
                            let [a, m, b] = [a, m, b].map(|cut| get(&cut.0));
                            ((m - HALF * (a + b)).abs() / EDGE_CM2, HALF * (a - b).abs() / EDGE_CM2)
                        };
                        [off(|cut| cut.area), off(|cut| cut.whole)]
                    },
                    [Asks::Where; PAIR],
                    &mut found,
                );
                for ((cut, line), read_for) in found {
                    cuts.push(CrossSection { read_for, ..cut });
                    lines.push(line);
                }
            }
        }
        if let Some(cheek) = cheek {
            for (cut, &(p, v)) in cuts.iter_mut().zip(&lines) {
                let (air, edge) = self.cheeks_air(&cheek, p, v);
                let open = if cut.whole > 0.0 { cut.area / cut.whole } else { 0.0 };
                (cut.area, cut.whole, cut.circ) = (cut.area + open * air, cut.whole + air, cut.circ + open * edge);
            }
        }
        self.nasal_port_area_cm2 = self.param[VO].x;
        if self.nasal_port_area_cm2 < 0.0 {
            self.nasal_port_area_cm2 = 0.0;
        }
        self.nasal_port_pos_cm = self.port_pos_cm();
        const EPSILON: f64 = 0.000001;
        let teeth_x = self.surface[UPPER_TEETH].get(NUM_TEETH_RIBS - 1, 2).x;
        self.incisor_found = false;
        for i in 0..NUM_CENTERLINE_POINTS - 1 {
            let (p, q) = (self.center_line[i].point, self.center_line[i + 1].point);
            if p.x < teeth_x && q.x >= teeth_x {
                let mut t = q.x - p.x;
                if t < EPSILON {
                    t = EPSILON;
                }
                self.incisor_pos_cm = self.center_line[i].pos + ((teeth_x - p.x) / t) * (q - p).magnitude();
                self.incisor_found = true;
            }
        }
        let (ttx, tty, tcx) = (self.param[TTX].limited_x, self.param[TTY].limited_x, self.param[TCX].limited_x);
        for (cut, &(p, w)) in cuts.iter_mut().zip(&lines) {
            let r = p2(ttx, tty) - p;
            if r.y * w.x - r.x * w.y > tip_radius && p.x > tcx && cut.articulator == Articulator::Tongue {
                cut.articulator = Articulator::Other;
            }
        }
        const LEFT_INCISOR_MARGIN_CM: f64 = 0.5;
        const RIGHT_INCISOR_MARGIN_CM: f64 = 0.3;
        const MIN_INCISOR_AREA_CM2: f64 = 0.15;
        let on_teeth = self.anatomy.on_teeth_cm2;
        for cs in cuts.iter_mut() {
            let gaps = on_teeth.filter(|_| matches!(cs.articulator, Articulator::LowerLip | Articulator::Tongue)).unwrap_or(MIN_INCISOR_AREA_CM2);
            if cs.pos >= self.incisor_pos_cm - LEFT_INCISOR_MARGIN_CM && cs.pos <= self.incisor_pos_cm + RIGHT_INCISOR_MARGIN_CM {
                if cs.area < gaps {
                    cs.area = gaps;
                    cs.circ = if cs.across * cs.across > gaps { TWO * (cs.across + gaps / cs.across) } else { TWO * (gaps * PI).sqrt() };
                }
                cs.parted = cs.parted.max_c(gaps).min_c(cs.area);
            }
        }
        let mut min_area = [0.0; 2];
        min_area[0] = self.sides_channel_cm2(TS2);
        min_area[1] = self.sides_channel_cm2(TS3);
        let min_circ = [2.0 * (min_area[0] * PI).sqrt(), 2.0 * (min_area[1] * PI).sqrt()];
        let grooved_cm2 = min_area[1] * (1.0 - on_teeth.map_or(0.0, |_| crate::hisses::WITHIN));
        let mut tongue_tip_right_cm = 0.0;
        let mut lower_lip_left_cm = 1000000.0;
        for cs in cuts.iter() {
            if cs.articulator == Articulator::Tongue {
                tongue_tip_right_cm = cs.pos;
            }
            if cs.articulator == Articulator::LowerLip && cs.pos < lower_lip_left_cm {
                lower_lip_left_cm = cs.pos;
            }
        }
        let tongue_tip_left_cm = tongue_tip_right_cm - 2.0;
        for cs in cuts.iter_mut() {
            if cs.pos <= tongue_tip_left_cm {
                if cs.area < min_area[0] {
                    cs.area = min_area[0];
                }
                cs.parted = cs.parted.max_c(min_area[0]).min_c(cs.area);
                if cs.circ < min_circ[0] {
                    cs.circ = min_circ[0];
                }
            }
            if cs.pos >= tongue_tip_left_cm && cs.pos <= lower_lip_left_cm {
                if cs.area < grooved_cm2 {
                    cs.area = min_area[1];
                    cs.circ = if on_teeth.is_some() { min_circ[1] } else { cs.circ };
                }
                cs.parted = cs.parted.max_c(min_area[1]).min_c(cs.area);
                if cs.circ < min_circ[1] {
                    cs.circ = min_circ[1];
                }
            }
        }
        for cs in cuts.iter_mut() {
            cs.whole = cs.whole.max_c(cs.area);
            cs.under = cs.under.min_c(cs.whole - cs.area);
        }
        for (cs, &at) in self.cross_section.iter_mut().zip(&own) {
            *cs = cuts[at];
        }
        self.cuts = cuts;
    }

    /**
        Where the velopharyngeal port is along the centre line as it now lies (cm): the pharynx's sections end
        there and the mouth's begin (`cross_sections_to_tube_sections`). */
    pub(crate) fn port_pos_cm(&self) -> f64 {
        let port_rib = NUM_LARYNX_RIBS + NUM_PHARYNX_RIBS;
        let s = &self.surface[UPPER_COVER];
        let port = s.get(port_rib, s.num_rib_points / 2).to_p2();
        self.center_line_pos(port).0
    }

    /**
        The cut through the tract along the line p + t v: its upper and lower profiles across the tract (96 samples over
        7 cm, INVALID where closed), the articulator under the midline (getCrossProfiles), and what the two enclose. */
    pub(crate) fn cross_profiles(&mut self, p: P2, v: P2, upper: &mut Profile, lower: &mut Profile, consider_tongue: bool) -> (Articulator, Passage) {
        self.profile(p, v, upper, lower, consider_tongue, None)
    }

    /**
        Only the current centre line supplies tissue to the tube. Intermediate cuts locate edges and the previous
        planes supply lengths and areas. Neither contributes a wall length to the tissue average. */
    fn profile(&mut self, p: P2, v: P2, upper: &mut Profile, lower: &mut Profile, consider_tongue: bool, tissue: Option<&mut Tissue>) -> (Articulator, Passage) {
        let Walls { articulator, leftmost, rightmost, air_under_the_tongue, lips } = self.wall_profiles(p, v, upper, lower, consider_tongue, tissue);
        let on_the_teeth = matches!(articulator, Articulator::LowerLip | Articulator::Tongue) && self.anatomy.on_teeth_cm2.is_some();
        let both = |i: &usize| upper[*i] != INVALID_PROFILE_SAMPLE && lower[*i] != INVALID_PROFILE_SAMPLE;
        let across = if on_the_teeth { (leftmost..=rightmost).filter(both).count() as f64 * PROFILE_SAMPLE_LENGTH } else { 0.0 };
        let passage = cut_passage_over(upper, lower, air_under_the_tongue.then_some(&self.whole_lower), (leftmost, rightmost), Between { tongue: consider_tongue, lips }, self.mended);
        (articulator, Passage { across, ..passage })
    }

    /// A surface's cuts by the plane through a line, the surface made ready where it has not been since it was laid; unmended, as the C++ lists them.
    #[inline(always)]
    fn cut_surface<const MENDED: bool>(&mut self, g: usize, line: &Line, each: impl FnMut(Cut)) {
        let (s, ready) = (&mut self.surface[g], std::mem::replace(&mut self.intersections_prepared[g], true));
        if MENDED {
            if !ready {
                s.prepare();
            }
            s.cut(line, each);
        } else {
            if !ready {
                s.prepare_intersections();
            }
            s.cut_by_tiles(line, MAX_LIST_ENTRIES, each);
        }
    }

    /**
        The walls' profiles along the line p + t v, before any passage is cut out of them (getCrossProfiles' first
        part): the covers', teeth's and lips' surfaces above and below, and the tongue laid over the lower where it is
        considered. Left in `whole_lower`, where air lies under the tongue's own top (`air_under_the_tongue`): the lower
        profile less that air, which the whole between the walls is taken over (`cut_passage_over`). */
    /*
        (Mended: a cut in a point is no line of a profile -- `surface::is_line`.)

        (2.4 tests P0 against the lower bound, as 2.3 did not.)

        How the teeth and lips were cut.

        (The fill and the radiation surface, upper or lower by their normal, but not where the cut line
        points into the lower pharynx.)

        Lateral of the teeth, no higher than their lower edge (and the lower likewise), median to lateral.

        (2.4: the side that begins first copied into the other, sample for sample.)

        Lips both cut and closed at the midline: the whole profile closed.

        (2.4: the tongue's cuts that face up the cutting line make its profile, the highest at each
        sample; those that face down it -- an underside's -- are kept beside them for the whole.)

        (2.4: a cut of the tongue more than 1.5 cm under its highest dropped, as stray.)

        (no air lies under a tongue whose cuts all face up, none of them along an edge, and whose outermost is not its tip's)

        The lower wall the whole is taken from: the profile's own lower, less the air under the tongue's top,
        never under the floor the tongue lies over -- and the profile's own, to the bit, wherever no part of the
        tongue overhangs.

        The articulator under the midline: the two most median samples' owners. */
    pub(crate) fn wall_profiles(&mut self, p: P2, v: P2, upper: &mut Profile, lower: &mut Profile, consider_tongue: bool, tissue: Option<&mut Tissue>) -> Walls {
        if self.mended {
            self.walls::<true>(p, v, upper, lower, consider_tongue, tissue)
        } else {
            self.walls::<false>(p, v, upper, lower, consider_tongue, tissue)
        }
    }

    /// `wall_profiles`, mended or VocalTractLab's own to the bit.
    fn walls<const MENDED: bool>(&mut self, p: P2, v: P2, upper: &mut Profile, lower: &mut Profile, consider_tongue: bool, tissue: Option<&mut Tissue>) -> Walls {
        let cut = crate::tally::cut();
        let measured = crate::tally::Bracket::at(cut);
        let mut of_the_tongue = [false; NUM_PROFILE_SAMPLES];
        const MIN_SQUARED_NORMAL_LENGTH: f64 = 0.0000001;
        const INVALID: f64 = INVALID_PROFILE_SAMPLE;
        const N: usize = NUM_PROFILE_SAMPLES;
        const N2: usize = HALF_WAY;
        let (mut upper_owner, mut lower_owner): (Owners, Owners) = ([NOBODY; N2], [NOBODY; N2]);
        upper.fill(EXTREME_PROFILE_VALUE);
        lower.fill(-EXTREME_PROFILE_VALUE);
        let line = Line::along(p, v);
        let within = |y: f64| y < MAX_PROFILE_VALUE && y > MIN_PROFILE_VALUE;
        let right_orientation = !(v.x < 0.0 && v.y < 0.0);
        let mut upper_teeth_max_y = -EXTREME_PROFILE_VALUE;
        let mut lower_teeth_min_y = EXTREME_PROFILE_VALUE;
        let mut upper_lip_min_y = EXTREME_PROFILE_VALUE;
        let mut lower_lip_max_y = -EXTREME_PROFILE_VALUE;
        for &g in PROFILE_SURFACES.iter().filter(|&&g| consider_tongue || (g != UVULA && g != EPIGLOTTIS)) {
            self.cut_surface::<MENDED>(g, &line, |Cut { p0, p1, n, .. }| {
                if !within(p0.y) || !within(p1.y) {
                    return;
                }
                let (y0, y1) = (p0.y, p1.y);
                match g {
                    UPPER_TEETH => upper_teeth_max_y = upper_teeth_max_y.max_c(y0).max_c(y1),
                    LOWER_TEETH => lower_teeth_min_y = lower_teeth_min_y.min_c(y0).min_c(y1),
                    UPPER_LIP => upper_lip_min_y = upper_lip_min_y.min_c(y0).min_c(y1),
                    LOWER_LIP => lower_lip_max_y = lower_lip_max_y.max_c(y0).max_c(y1),
                    _ => {}
                }
                match g {
                    UPPER_COVER | UPPER_TEETH | UPPER_LIP | UVULA => {
                        if n.y < 0.0 {
                            insert_upper::<MENDED>(p0, p1, g, upper, &mut upper_owner);
                        }
                    }
                    LOWER_COVER => {
                        if n.y > 0.0 {
                            insert_lower_cover::<MENDED>(p0, p1, g, upper, &mut upper_owner, lower, &mut lower_owner);
                        }
                    }
                    LOWER_TEETH | LOWER_LIP | EPIGLOTTIS => {
                        if n.y > 0.0 {
                            insert_lower::<MENDED>(p0, p1, g, lower, &mut lower_owner);
                        }
                    }
                    _ => {
                        if n.x * n.x + n.y * n.y > MIN_SQUARED_NORMAL_LENGTH && right_orientation {
                            if n.y <= 0.0 {
                                insert_upper::<MENDED>(p0, p1, g, upper, &mut upper_owner);
                            } else if n.y >= 0.0 {
                                insert_lower::<MENDED>(p0, p1, g, lower, &mut lower_owner);
                            }
                        }
                    }
                }
            });
        }
        measured.end(crate::tally::Piece::Covers, 0);
        let measured = crate::tally::Bracket::at(cut);
        let both_teeth_cut = upper_teeth_max_y > lower_teeth_min_y;
        let both_lips_cut = upper_lip_min_y != EXTREME_PROFILE_VALUE && lower_lip_max_y != -EXTREME_PROFILE_VALUE;
        let any_teeth_cut = upper_teeth_max_y != -EXTREME_PROFILE_VALUE || lower_teeth_min_y != EXTREME_PROFILE_VALUE;
        let ((up, up_beyond), (low, low_beyond)) = (upper.split_at_mut(N2), lower.split_at_mut(N2));
        for x in low.iter_mut() {
            *x = if *x == -EXTREME_PROFILE_VALUE { INVALID } else { *x };
        }
        if any_teeth_cut {
            let (mut upper_limit, mut lower_limit) = (EXTREME_PROFILE_VALUE, -EXTREME_PROFILE_VALUE);
            for i in (0..N2).rev() {
                if up[i] != INVALID {
                    if upper_owner[i] == UPPER_TEETH as u8 {
                        upper_limit = upper_limit.min_c(up[i]);
                    }
                    up[i] = up[i].min_c(upper_limit);
                }
                if low[i] != INVALID {
                    if lower_owner[i] == LOWER_TEETH as u8 {
                        lower_limit = lower_limit.max_c(low[i]);
                    }
                    low[i] = low[i].max_c(lower_limit);
                }
            }
        }
        let there = |x: &f64| *x != INVALID;
        let mut last = INVALID;
        for x in up.iter_mut() {
            if there(x) {
                last = *x;
            } else {
                *x = last;
            }
        }
        let first_to_miss = low.iter().rposition(there).map_or_else(|| up.iter().position(there).unwrap_or(0), |last| last + 1);
        low[first_to_miss..].fill(MIN_PROFILE_VALUE);
        bridge(low);
        for (l, &u) in low.iter_mut().zip(up.iter()) {
            *l = if *l != INVALID && *l > u { u } else { *l };
        }
        let [upper_left, lower_left] = [&*up, &*low].map(|side| side.iter().position(there).unwrap_or(N2 - 1));
        let leftmost = upper_left.min(lower_left);
        if upper_left < lower_left {
            low[upper_left..lower_left].copy_from_slice(&up[upper_left..lower_left]);
        } else {
            up[lower_left..upper_left].copy_from_slice(&low[lower_left..upper_left]);
        }
        if both_lips_cut && !both_teeth_cut && up[N2 - 1] == low[N2 - 1] {
            for (u, l) in up.iter_mut().zip(low.iter_mut()) {
                if there(u) && there(l) {
                    let d = HALF * (*l + *u);
                    (*u, *l) = (d, d);
                }
            }
        }
        for (side, beyond) in [(&*up, up_beyond), (&*low, low_beyond)] {
            for (mirrored, &x) in beyond.iter_mut().rev().zip(side) {
                *mirrored = x;
            }
        }
        let rightmost = N - 1 - leftmost;
        const CHECK_RANGE_CM: f64 = 0.5;
        const CHECKED: usize = (CHECK_RANGE_CM / PROFILE_SAMPLE_LENGTH) as usize - 1;
        let checked = N2 - CHECKED..N2;
        measured.end(crate::tally::Piece::Margins, 0);
        let measured = crate::tally::Bracket::at(cut);
        let mut air_under_the_tongue = false;
        if consider_tongue {
            let mut tongue: Profile = [-EXTREME_PROFILE_VALUE; N];
            let mut crossings = std::mem::take(&mut self.scratch_crossings);
            crossings.clear();
            let (mut highest, mut one_sheet) = (-EXTREME_PROFILE_VALUE, true);
            self.cut_surface::<MENDED>(TONGUE, &line, |Cut { p0, p1, n, along_an_edge }| {
                let up = n.y >= 0.0;
                one_sheet &= up && !along_an_edge;
                sample_line_marked::<N, MENDED>(p0, p1, |i, y, own| {
                    if y >= MIN_PROFILE_VALUE && y <= MAX_PROFILE_VALUE {
                        if up && y >= tongue[i] {
                            tongue[i] = y;
                            highest = highest.max_c(y);
                        }
                        crossings.push(Crossing { sample: i as u8, up, own, edge_on: along_an_edge, height: y });
                    }
                });
            });
            if !crossings.is_empty() || !one_sheet {
                const MAX_RANGE_CM: f64 = 1.5;
                let met: [bool; CHECKED] = std::array::from_fn(|i| tongue[checked.start + i] != -EXTREME_PROFILE_VALUE);
                for x in tongue.iter_mut() {
                    *x = if *x == -EXTREME_PROFILE_VALUE || *x < highest - MAX_RANGE_CM { INVALID } else { *x };
                }
                let tip = Tip::of(&self.surface[TONGUE], p, v);
                let ends = tongue.iter().position(there).zip(tongue.iter().rposition(there));
                let ends_in_the_tip = ends.is_some_and(|(first, last)| tip.holds(tongue[first]) || tip.holds(tongue[last]));
                let under = (!one_sheet || ends_in_the_tip).then(|| air_under_the_tongue_of(&tongue, lower, &mut crossings, &tip));
                fill_gaps(&mut tongue, ends);
                for i in checked.clone().filter(|&i| i >= leftmost && there(&tongue[i]) && there(&lower[i]) && tongue[i] > lower[i]) {
                    lower_owner[i] = if met[i - checked.start] { TONGUE as u8 } else { NOBODY };
                }
                let floor = under.is_some().then_some(*lower);
                for ((l, &t), on) in lower[leftmost..=rightmost].iter_mut().zip(&tongue[leftmost..=rightmost]).zip(&mut of_the_tongue[leftmost..=rightmost]) {
                    *on = t != INVALID && t > *l;
                    *l = if *on { t } else { *l };
                }
                if let (Some(under), Some(floor)) = (under, floor) {
                    air_under_the_tongue = true;
                    self.whole_lower = *lower;
                    for i in leftmost..=rightmost {
                        if lower[i] != INVALID && under[i] != INVALID && under[i] > 0.0 {
                            self.whole_lower[i] = (lower[i] - under[i]).max_c(floor[i]);
                        }
                    }
                }
            }
            self.scratch_crossings = crossings;
        }
        measured.end(crate::tally::Piece::Tongue, 0);
        let measured = crate::tally::Bracket::at(cut);
        if let Some(tissue) = tissue {
            let over = upper[N2 - 1];
            let roof = p.x + v.x * if over == INVALID { 0.0 } else { over };
            let palate = tissue::palate(roof - self.surface[UPPER_COVER].get(NUM_UPPER_COVER_RIBS - NUM_PALATE_RIBS, NUM_UPPER_COVER_POINTS - 1).x);
            *tissue = outline(upper, lower, leftmost..rightmost, |i| {
                let side = i.min(N - 1 - i);
                let above = if upper_owner[side] == UPPER_TEETH as u8 { 1.0 } else if upper_owner[side] == UPPER_COVER as u8 { palate } else { 0.0 };
                (above, of_the_tongue[i], if lower_owner[side] == LOWER_TEETH as u8 { 1.0 } else { 0.0 })
            }).shares();
        }
        measured.end(crate::tally::Piece::Tissue, 0);
        let checked = &lower_owner[checked];
        let owned_by = |surfaces: &[usize]| checked.iter().any(|&owner| surfaces.iter().any(|&g| owner == g as u8));
        let articulator = if owned_by(&[LOWER_TEETH]) {
            Articulator::LowerIncisors
        } else if owned_by(&[LOWER_LIP, RADIATION]) {
            Articulator::LowerLip
        } else if owned_by(&[TONGUE]) {
            Articulator::Tongue
        } else {
            Articulator::Other
        };
        Walls { articulator, leftmost, rightmost, air_under_the_tongue, lips: both_lips_cut && !both_teeth_cut }
    }

    /*
        (2.4: the pharynx's sections and the mouth's each of one length; 2.3 graded the mouth's by a cubic.)

        (Its articulator the narrowest cross-section's within it.)

        (the whole between the walls, over the section as the passage's is: the same sums on the
        cross-sections' wholes, so that it is the passage's to the bit where nothing in the section is cut; the least,
        or, mended, its span's mean, `span_means`)

        (and the whole without the air under the tongue's own top, the least likewise: what the first holds
        beyond it is that air's, `TubeSection::under` -- nothing, to the bit, where no plane has any) */
    pub(crate) fn cross_sections_to_tube_sections(&mut self) {
        const EPSILON: f64 = 0.000001;
        const N: usize = NUM_CENTERLINE_POINTS;
        let length = self.nasal_port_pos_cm / NUM_PHARYNX_SECTIONS as f64;
        for i in 0..NUM_PHARYNX_SECTIONS {
            self.tube_section[i].pos = i as f64 * length;
            self.tube_section[i].length = length;
        }
        const NUM_MOUTH: usize = NUM_TUBE_SECTIONS - NUM_PHARYNX_SECTIONS;
        let length = (self.center_line_length - self.nasal_port_pos_cm) / NUM_MOUTH as f64;
        for i in 0..NUM_MOUTH {
            self.tube_section[NUM_PHARYNX_SECTIONS + i].pos = self.nasal_port_pos_cm + i as f64 * length;
            self.tube_section[NUM_PHARYNX_SECTIONS + i].length = length;
        }
        const EXTREME: f64 = 1000000.0;
        let cs = &self.cross_section;
        let (mut li, mut ri) = (0usize, 0usize);
        for i in 0..NUM_TUBE_SECTIONS {
            let left_x = self.tube_section[i].pos;
            let right_x = left_x + self.tube_section[i].length;
            while cs[li].pos > left_x && li > 0 {
                li -= 1;
            }
            while cs[li + 1].pos < left_x && li < N - 2 {
                li += 1;
            }
            while cs[ri].pos > right_x && ri > 0 {
                ri -= 1;
            }
            while cs[ri + 1].pos < right_x && ri < N - 2 {
                ri += 1;
            }
            let articulator = if li == ri {
                cs[li].articulator
            } else {
                let mut m = li + 1;
                for k in li + 1..=ri {
                    if cs[k].area < cs[m].area {
                        m = k;
                    }
                }
                cs[m].articulator
            };
            let (mut area, mut circ) = (EXTREME, EXTREME);
            let mut whole = EXTREME;
            let mut walls = EXTREME;
            let without = |c: &CrossSection| c.whole - c.under;
            for k in li..=ri {
                if k == li && k == ri {
                    let mut length = cs[li + 1].pos - cs[li].pos;
                    if length < EPSILON {
                        length = EPSILON;
                    }
                    let d = cs[li + 1].area - cs[li].area;
                    area = area.min_c(cs[li].area + d * (left_x - cs[li].pos) / length).min_c(cs[li].area + d * (right_x - cs[li].pos) / length);
                    let d = cs[li + 1].whole - cs[li].whole;
                    whole = whole.min_c(cs[li].whole + d * (left_x - cs[li].pos) / length).min_c(cs[li].whole + d * (right_x - cs[li].pos) / length);
                    let d = without(&cs[li + 1]) - without(&cs[li]);
                    walls = walls.min_c(without(&cs[li]) + d * (left_x - cs[li].pos) / length).min_c(without(&cs[li]) + d * (right_x - cs[li].pos) / length);
                    let d = cs[li + 1].circ - cs[li].circ;
                    circ = circ.min_c(cs[li].circ + d * (left_x - cs[li].pos) / length).min_c(cs[li].circ + d * (right_x - cs[li].pos) / length);
                } else if k == li {
                    let mut length = cs[li + 1].pos - cs[li].pos;
                    if length < EPSILON {
                        length = EPSILON;
                    }
                    let d = cs[li + 1].area - cs[li].area;
                    area = area.min_c(cs[li].area + d * (left_x - cs[li].pos) / length).min_c(cs[li + 1].area);
                    let d = cs[li + 1].whole - cs[li].whole;
                    whole = whole.min_c(cs[li].whole + d * (left_x - cs[li].pos) / length).min_c(cs[li + 1].whole);
                    let d = without(&cs[li + 1]) - without(&cs[li]);
                    walls = walls.min_c(without(&cs[li]) + d * (left_x - cs[li].pos) / length).min_c(without(&cs[li + 1]));
                    let d = cs[li + 1].circ - cs[li].circ;
                    circ = circ.min_c(cs[li].circ + d * (left_x - cs[li].pos) / length).min_c(cs[li + 1].circ);
                } else if k == ri {
                    let mut length = cs[ri + 1].pos - cs[ri].pos;
                    if length < EPSILON {
                        length = EPSILON;
                    }
                    let d = cs[ri + 1].area - cs[ri].area;
                    area = area.min_c(cs[ri].area).min_c(cs[ri].area + d * (right_x - cs[ri].pos) / length);
                    let d = cs[ri + 1].whole - cs[ri].whole;
                    whole = whole.min_c(cs[ri].whole).min_c(cs[ri].whole + d * (right_x - cs[ri].pos) / length);
                    let d = without(&cs[ri + 1]) - without(&cs[ri]);
                    walls = walls.min_c(without(&cs[ri])).min_c(without(&cs[ri]) + d * (right_x - cs[ri].pos) / length);
                    let d = cs[ri + 1].circ - cs[ri].circ;
                    circ = circ.min_c(cs[ri].circ).min_c(cs[ri].circ + d * (right_x - cs[ri].pos) / length);
                } else {
                    area = area.min_c(cs[k].area).min_c(cs[k + 1].area);
                    whole = whole.min_c(cs[k].whole).min_c(cs[k + 1].whole);
                    walls = walls.min_c(without(&cs[k])).min_c(without(&cs[k + 1]));
                    circ = circ.min_c(cs[k].circ).min_c(cs[k + 1].circ);
                }
            }
            let (mut pressed, mut clings) = (0.0, 0.0);
            if self.mended {
                (area, circ, whole, walls) = span_means(&self.cuts, left_x, right_x);
                let (parted, held) = (span_mean(&self.cuts, 0, |c| c.parted, left_x, right_x).0, most_pressed(&self.cuts, left_x, right_x));
                let opening = area - SETTLES * held;
                (area, pressed, clings) = (opening.max(0.0), (-opening).max(0.0), (opening - (parted - held)).max(0.0));
            }
            let tissue = if self.tense.is_some() { tissue_of(&self.cross_section[..], left_x, right_x) } else { Tissue::default() };
            let ts = &mut self.tube_section[i];
            ts.tissue = tissue;
            ts.articulator = articulator;
            ts.area = area;
            ts.pressed = pressed;
            ts.clings = clings;
            ts.cut_off = (whole - area).max_c(0.0);
            ts.under = (whole - walls).max_c(0.0).min_c(ts.cut_off);
            ts.circ = circ;
        }
    }

    /**
        The sections a click's muscles draw out, before the tongue's back, where that shuts the mouth or comes nearest to: as
        far as what shuts it in front, a passage the tongue's sides alone open held as if it were shut; or, once that is let
        go, to the tongue's end. They draw on as they did: had they stopped as the front opened, the walls would spring back
        and fill the thinned air themselves, and none would be drawn in to be heard. */
    fn drawn_out(&self) -> Range<usize> {
        let some = &self.tube_section;
        let (mouth, sides) = (NUM_PHARYNX_SECTIONS..NUM_TUBE_SECTIONS, self.sides_channel_cm2(TS3));
        let tongue = |i: &usize| some[*i].articulator == Articulator::Tongue;
        let Some(tip) = mouth.clone().rev().find(tongue) else { return 0..0 };
        let tip_cm = some[tip].pos + some[tip].length - rules24().closing.tongue_tip_region_cm;
        let in_front = |i: &usize| !tongue(i) || some[*i].pos + HALF * some[*i].length > tip_cm;
        let shut = |i: &usize| some[*i].area <= if tongue(i) && in_front(i) { sides.max(MIN_AREA_CM2) } else { MIN_AREA_CM2 };
        let front = mouth.clone().rev().find(shut).filter(in_front);
        let until = front.map_or(tip + 1, |front| (mouth.start..front).rev().find(|i| !shut(i)).map_or(mouth.start, |i| i + 1));
        let mut behind = (mouth.start..until).filter(|i| !in_front(i));
        let narrowest = behind.clone().min_by(|a, b| (some[*a].area - some[*a].pressed).total_cmp(&(some[*b].area - some[*b].pressed)));
        behind.rfind(shut).or(narrowest).map_or(0..0, |back| back + 1..until)
    }

    /// How hard each section's muscles press its wall in on its air (dPa): the throat's, the mouth's, and those that draw out what lies before the tongue's back.
    fn pressed_in_dpa(&self) -> [f64; NUM_TUBE_SECTIONS] {
        let [throat, mouth, between] = self.presses_cm_h2o.map(|by| by * DPA_PER_CM_H2O);
        let pocket = if between != 0.0 { self.drawn_out() } else { 0..0 };
        let mut at = std::array::from_fn(|i| if pocket.contains(&i) { between } else if i < NUM_PHARYNX_SECTIONS { throat } else { mouth });
        let first = crate::technique::FoldSite::Ventricular.first() - super::tube::FIRST_PHARYNX_SECTION;
        for (p, local) in at[first..].iter_mut().zip(self.inlet_load_cm_h2o) {
            *p += local * DPA_PER_CM_H2O;
        }
        at
    }

    /// The tube this frame's geometry makes (VocalTract::getTube).
    pub fn tube(&self) -> TractTube {
        let mut t = TractTube {
            length_cm: [0.0; NUM_TUBE_SECTIONS],
            area_cm2: [0.0; NUM_TUBE_SECTIONS],
            cut_off_cm2: [0.0; NUM_TUBE_SECTIONS],
            under_cm2: [0.0; NUM_TUBE_SECTIONS],
            pressed_cm2: [0.0; NUM_TUBE_SECTIONS],
            clings_cm2: [0.0; NUM_TUBE_SECTIONS],
            gives_more: [0.0; NUM_TUBE_SECTIONS],
            pressed_in_dpa: self.pressed_in_dpa(),
            articulator: [Articulator::Other; NUM_TUBE_SECTIONS],
            shape: self.section_shapes(),
            incisor_pos_cm: self.incisor_pos_cm,
            incisor_found: self.incisor_found,
            tongue_tip_side_elevation: self.param[TS3].x,
            velum_opening_cm2: self.nasal_port_area_cm2,
            nasal_areas_cm2: self.nasal_areas_cm2,
            fossae: self.anatomy.fossae,
            subglottal_length_cm: self.anatomy.subglottal_cavity_length_cm,
            nasal_length_cm: self.anatomy.nasal_cavity_length_cm,
            ventricle_cm3: self.anatomy.ventricle_cm3,
            epilarynx_widened: self.anatomy.epilarynx_widened,
            airways: self.anatomy.airways,
            held: self.held.clone(),
        };
        for (i, ts) in self.tube_section.iter().enumerate() {
            t.length_cm[i] = ts.length;
            t.area_cm2[i] = ts.area;
            t.cut_off_cm2[i] = ts.cut_off;
            t.under_cm2[i] = ts.under;
            t.pressed_cm2[i] = ts.pressed;
            t.clings_cm2[i] = ts.clings;
            t.gives_more[i] = self.tense.map_or(0.0, |tense| tissue::separate(ts.tissue, i < NUM_PHARYNX_SECTIONS, tense, self.cheek_tension.unwrap_or(tense)));
            t.articulator[i] = ts.articulator;
        }
        t
    }

    /**
        Each tube section's wall against its equal-area circle's: the mean over the section's length of its
        cross-sections' circumference over 2 sqrt(pi area), each taken linearly between the centre line's points -- how
        many times a circle's wall the section has, for the boundary layer's losses, which are the wall's (research/
        VOCALWIND_BOUNDARY_LAYER.md, "The losses on each section's own circumference"; Rucz et al. 2025,
        doi:10.1051/aacus/2024084). Not 2.4's: its sections keep the least circumference within them, and its
        acoustics take each as a circle. An area under the tube's least is taken as the least, as the tube takes it (a
        closing passage a slit, its wall many times a circle's); never under 1, a circle having the least wall. */
    pub fn section_shapes(&self) -> [f64; NUM_TUBE_SECTIONS] {
        let cs = &self.cross_section;
        let against_circle = |k: usize| (cs[k].circ / (2.0 * (PI * cs[k].area.max(crate::v24::tube::MIN_AREA_CM2)).sqrt())).max(1.0);
        let mut shapes = [1.0; NUM_TUBE_SECTIONS];
        for (i, ts) in self.tube_section.iter().enumerate() {
            let (left, right) = (ts.pos, ts.pos + ts.length);
            let (mut sum, mut covered) = (0.0, 0.0);
            for k in 0..NUM_CENTERLINE_POINTS - 1 {
                let (a, b) = (cs[k].pos.max(left), cs[k + 1].pos.min(right));
                let span = cs[k + 1].pos - cs[k].pos;
                if b > a && span > 0.0 {
                    let at = |x: f64| against_circle(k) + (against_circle(k + 1) - against_circle(k)) * (x - cs[k].pos) / span;
                    sum += 0.5 * (at(a) + at(b)) * (b - a);
                    covered += b - a;
                }
            }
            if covered > 0.0 {
                shapes[i] = sum / covered;
            }
        }
        shapes
    }

    /// The position along the center line nearest q, with the segment and parameter found (getCenterLinePos).
    pub fn center_line_pos(&self, q: P2) -> (f64, usize, f64) {
        const EPSILON: f64 = 0.000001;
        const N: usize = NUM_CENTERLINE_POINTS;
        let mut min_dist = 1000000.0;
        let mut best_index: i32 = -1;
        let mut best_t = 0.0;
        for i in 0..N - 1 {
            let mut p0 = self.center_line[i].point;
            let n0 = self.center_line[i].normal;
            let mut p1 = self.center_line[i + 1].point;
            let n1 = self.center_line[i + 1].normal;
            let v = (p1 - p0) * EPSILON;
            p0 -= v;
            p1 += v;
            if (q.x - p0.x) * n0.y - n0.x * (q.y - p0.y) >= 0.0 && (q.x - p1.x) * n1.y - n1.x * (q.y - p1.y) <= 0.0 {
                let v = p1 - p0;
                let r = q - p0;
                let m = n1 - n0;
                let mut denominator = v.y * m.x - v.x * m.y;
                if denominator == 0.0 {
                    denominator = EPSILON;
                }
                let p = (r.x * m.y - r.y * m.x + v.y * n0.x - v.x * n0.y) / denominator;
                let mut qq = (r.x * n0.y - r.y * n0.x) / denominator;
                qq = 0.25 * p * p - qq;
                if qq < 0.0 {
                    qq = 0.0;
                }
                qq = qq.sqrt();
                let t0 = -0.5 * p + qq;
                let t1 = -0.5 * p - qq;
                let t = if t0 > -EPSILON && t0 < 1.0 + EPSILON { t0 } else { t1 };
                let r = p0 + v * t;
                let dist = (q - r).magnitude();
                if dist < min_dist {
                    min_dist = dist;
                    best_index = i as i32;
                    best_t = t;
                }
            }
        }
        if best_index == -1 {
            best_index = 0;
            for i in 0..N {
                let dist = (self.center_line[i].point - q).magnitude();
                if dist < min_dist {
                    min_dist = dist;
                    best_index = i as i32;
                    best_t = 0.0;
                }
            }
        }
        let mut bi = best_index as usize;
        if bi == N - 1 {
            bi = N - 2;
            best_t = 1.0;
        }
        (self.center_line[bi].pos + best_t * (self.center_line[bi + 1].pos - self.center_line[bi].pos), bi, best_t)
    }
}

/**
    The passage cut out of the walls' profiles (getCrossProfiles' second part), the profiles left as the passage's,
    and the whole area between the walls returned (cm^2). Two rules cut: with the tongue considered, the profiles'
    ends are dropped from the outside inward as far as they are under a millimetre open (`PROFILE_GAP_CM`), and the
    lower is held at the upper where the tongue would pass it; then the passage is kept from the midline outward to
    the first opening wider than a millimetre, and beyond it only as long as it stays a tenth of a millimetre open.
    Either drops all that lies beyond the place it cuts, at once: a pure function of the walls' profiles, so that
    what it does as they move is known (`walls_that_barely_move_barely_move_the_whole`). The whole is what the walls
    enclose beside a passage, and with none there is nothing beside it: where the rules shut the passage altogether
    -- no place of it a millimetre open -- the whole is nil with it. What the profiles still hold there is the
    closing gap's last air, which leaves along the tract as the gap shuts (a wall's motion, and taken as one), not a
    pocket a contact has cut off. (The tests' own: the engine cuts with the air under the tongue's tip kept,
    `cut_passage_over`.) */
#[cfg(test)]
pub(crate) fn cut_passage(upper: &mut Profile, lower: &mut Profile, leftmost: usize, rightmost: usize, tongue: bool) -> f64 {
    cut_passage_over(upper, lower, None, (leftmost, rightmost), Between { tongue, lips: false }, true).whole
}

/**
    `cut_passage`, the whole taken over `whole_lower` where air lies under the tongue's own top: the lower profile, and
    under it where that air is (`VocalTract::wall_profiles`). That air is between the walls whatever the passage does: it
    stays the whole's where the passage shuts altogether over it, as under a tip held to the palate. */
/*
    (what lies between the walls, before anything is cut out of it)

    From the middle outward to the first opening wider than 1 mm, then only as long as it stays open: VocalTractLab's
    rule, by which a passage is shut from the moment it is nowhere a millimetre high, and all its air gone in it.
    `mended`, what the walls leave open and what flesh that has met does are told apart (research/VOCALWIND_DEEPER_MODELS.md,
    7, *The walls are moved, not laid*): the area is the walls' own, a tongue's by that rule, and between two lips, which
    nothing keeps from each other, all that lies between them down to their touching; and `parted` is as much of it as walls
    that have met leave open, none until the passage is somewhere a millimetre high and all of it SQUEEZED_CM over that.
    Which of the two is heard is the moving walls' to say (v24::flesh). */
pub(crate) fn cut_passage_over(upper: &mut Profile, lower: &mut Profile, whole_lower: Option<&Profile>, (mut leftmost, mut rightmost): (usize, usize), between: Between, mended: bool) -> Passage {
    const INVALID: f64 = INVALID_PROFILE_SAMPLE;
    const N: usize = NUM_PROFILE_SAMPLES;
    const N2: usize = HALF_WAY;
    const OPEN_THRESHOLD: f64 = 0.1;
    let whole = whole_area(upper, lower, leftmost, rightmost);
    let under = whole_lower.map_or(0.0, |lower| (whole_area(upper, lower, leftmost, rightmost) - whole).max_c(0.0));
    let squeezed = |upper: &Profile, lower: &Profile, between: std::ops::Range<usize>| {
        let i = highest(upper, lower, between);
        cubic_step(((upper[i] - lower[i] - OPEN_THRESHOLD) / SQUEEZED_CM).clamp(0.0, 1.0))
    };
    let left_of_whole = if between.lips && mended && leftmost <= rightmost { squeezed(upper, lower, leftmost..rightmost + 1) } else { 1.0 };
    let pressed = if mended && leftmost <= rightmost { pressed_shut(upper, lower, leftmost..rightmost + 1, OPEN_THRESHOLD) } else { 0.0 };
    if between.tongue {
        while leftmost < N2 && lower[leftmost] > upper[leftmost] - PROFILE_GAP_CM {
            leftmost += 1;
        }
        while rightmost > N2 && lower[rightmost] > upper[rightmost] - PROFILE_GAP_CM {
            rightmost -= 1;
        }
        enclose(upper, lower, leftmost, rightmost);
    }
    const CUTOFF_THRESHOLD: f64 = 0.01;
    let cutoff = if mended { FILM_CM } else { CUTOFF_THRESHOLD };
    let mut i = N2 - 1;
    while upper[i] - lower[i] < OPEN_THRESHOLD && i > 0 {
        i -= 1;
    }
    while upper[i] - lower[i] >= cutoff && i > 0 {
        i -= 1;
    }
    let left = i;
    let mut i = N2 - 1;
    while upper[i] - lower[i] < OPEN_THRESHOLD && i < N - 1 {
        i += 1;
    }
    while upper[i] - lower[i] >= cutoff && i < N - 1 {
        i += 1;
    }
    upper[..=left].fill(INVALID);
    lower[..=left].fill(INVALID);
    upper[i..].fill(INVALID);
    lower[i..].fill(INVALID);
    let (first, last) = close_ends(upper, lower);
    let (own, circ) = cross_section_between(upper, lower, first, last);
    let parted = if mended && left + 1 < i { squeezed(upper, lower, left + 1..i) * own } else { own };
    let area = own + (1.0 - left_of_whole) * (whole - own);
    Passage { area, circ, whole: if area > 0.0 { whole + under } else { under }, under, parted, pressed: if parted > 0.0 { 0.0 } else { pressed }, across: 0.0 }
}

/**
    How far shut a passage is (cm^2; v24::tract::CrossSection): what its highest place wants of the height it opens at,
    over as much of its width as stands within a millimetre of that place, which is what opens with it. */
fn pressed_shut(upper: &Profile, lower: &Profile, samples: std::ops::Range<usize>, opens_at: f64) -> f64 {
    let i = highest(upper, lower, samples.clone());
    let most = upper[i] - lower[i];
    let wide = samples.filter(|&k| upper[k] - lower[k] > most - PROFILE_GAP_CM).count();
    (opens_at - most).max_c(0.0) * wide as f64 * PROFILE_SAMPLE_LENGTH
}

/// Where of these samples a passage is the highest: the first of those that are.
fn highest(upper: &Profile, lower: &Profile, samples: impl Iterator<Item = usize>) -> usize {
    let gap = |i: usize| upper[i] - lower[i];
    samples.reduce(|best, i| if gap(i) > gap(best) { i } else { best }).unwrap_or(0)
}

/// A profile's samples missing between two that are there laid on the line between them.
fn bridge(profile: &mut [f64]) {
    let mut last = None;
    for i in 0..profile.len() {
        if profile[i] == INVALID_PROFILE_SAMPLE {
            continue;
        }
        if let Some(left) = last.replace(i).filter(|&left| left + 1 < i) {
            let (from, to) = (profile[left], profile[i]);
            for (k, x) in profile[left..i].iter_mut().enumerate().skip(1) {
                *x = from + k as f64 * (to - from) / (i - left) as f64;
            }
        }
    }
}

/**
    A profile's missing samples filled (getCrossProfiles): between two samples that are there, the line between them;
    beyond the outermost, that one held. */
fn fill_gaps(profile: &mut Profile, ends: Option<(usize, usize)>) {
    if let Some((first, last)) = ends {
        bridge(&mut profile[first..=last]);
        let (before, after) = (profile[first], profile[last]);
        profile[..first].fill(before);
        profile[last + 1..].fill(after);
    }
}

/**
    The rib that is the top of the tongue tip's wall, counted from the tongue's last (`calc_tongue`: the three most
    anterior ribs -- the wall's top, its foot, and the mouth's floor). */
const RIBS_FROM_THE_WALLS_TOP: usize = 3;

/**
    The tongue's tip against a cutting line, for the whole between the walls (`VocalTract::wall_profiles`).
    VocalTractLab ends the tongue in a tip that overhangs: from the foot of its end an underside runs back and down
    to the top of a wall, and the wall stands on the mouth's floor (`calc_tongue`). The tongue's body is what lies
    behind the wall's plane; the tip is what lies in front of it, with air under it. A cutting line that leans
    forward as it rises leaves the body at the wall's plane -- into the air under the tip where it passes under the
    wall's top, into the tip's own tissue where it passes over it -- so that under any point of the line on the tip
    the body ends at the height the line passes that plane. Beside the tongue's own cut VocalTractLab holds the cut's
    outermost height out to the walls as tissue; where that height is the tip's, a plane a hair further on has the
    wall's for it, and all the air between is given up or taken at once. The whole takes the body's level beside the
    tip throughout, which is the wall's own where the wall is cut.

    `point`: A point of the cutting line and the line's direction, in the midsagittal plane (cm).

    `wall`: Where the wall's plane stands along the tract (cm).

    `body_level`: The height along the cutting line at which the body ends under the tip (cm): where the line passes the
    wall's plane, if it leans forward as it rises; under every profile otherwise -- the line then goes down
    through the tip to the mouth's floor and meets no body.

    `passes`: How high in the tract the line passes the wall's plane (cm), where it does (`body_level`).

    `wall_top`: The wall's top across the tongue: each of its points' place across the tract and its height (cm). */
struct Tip<'a> {
    point: P2,
    along: P2,
    wall: f64,
    body_level: f64,
    passes: Option<f64>,
    wall_top: &'a [P3],
}

impl<'a> Tip<'a> {
    fn of(tongue: &'a crate::surface::Surface, point: P2, along: P2) -> Tip<'a> {
        let rib = NUM_TONGUE_RIBS - RIBS_FROM_THE_WALLS_TOP;
        let start = rib * tongue.num_rib_points;
        let wall_top = &tongue.coord[start..start + NUM_TONGUE_POINTS];
        let wall = wall_top[NUM_TONGUE_POINTS / 2].x;
        let passes_at = if along.x > 0.0 { Some((wall - point.x) / along.x) } else { None };
        Tip {
            point,
            along,
            wall,
            body_level: passes_at.map_or(MIN_PROFILE_VALUE, |t| t.max_c(MIN_PROFILE_VALUE)),
            passes: passes_at.map(|t| point.y + t * along.y),
            wall_top,
        }
    }

    /**
        Whether the cutting line leans forward as it rises, and so passes the wall's plane from the body into what
        lies in front of it. */
    fn leans_forward(&self) -> bool {
        self.passes.is_some()
    }

    /**
        Whether the cutting line's point at a height along it lies on the tip: in front of the wall's plane by more
        than a fold's tie (`FOLD_TIE_CM`), so that the wall's own cut is the body's. */
    fn holds(&self, height: f64) -> bool {
        self.point.x + height * self.along.x > self.wall + FOLD_TIE_CM
    }

    /**
        Whether, at a sample, the cutting line passes the wall's plane over the wall's top: through the tip's own
        tissue into the body, with no air under it. Beyond the wall's top's ends its outermost height is held. */
    fn tissue_under(&self, sample: usize) -> bool {
        let Some(passes) = self.passes else {
            return false;
        };
        let across = sample as f64 * PROFILE_SAMPLE_LENGTH - PROFILE_LENGTH / HALVES;
        let top = self.wall_top;
        let last = top.len() - 1;
        let height = if across <= top[0].z {
            top[0].y
        } else if across >= top[last].z {
            top[last].y
        } else {
            let k = (1..=last).find(|&k| across <= top[k].z).unwrap_or(last);
            let (a, b) = (top[k - 1], top[k]);
            if b.z > a.z { a.y + (across - a.z) * (b.y - a.y) / (b.z - a.z) } else { b.y }
        };
        passes >= height
    }
}

/// A profile's two halves, either side of the midline.
const HALVES: f64 = 2.0;

/**
    The tongue along each sample's cutting line (`tongue_stacks`).

    `body`: The tongue's body: the highest crossing facing up under which none faces down (cm; invalid where there is none).

    `tissue`: The tissue over the body, in length of line (cm): from each crossing facing down -- an underside -- to the
    highest facing up over it.

    `folded`: Whether the sample's crossings show an underside under its top: a part of the tongue that overhangs. */
struct Stacks {
    body: Profile,
    tissue: Profile,
    folded: [bool; NUM_PROFILE_SAMPLES],
}

/**
    The tongue along each sample's cutting line, from its cuts' crossings there (`VocalTract::wall_profiles`; sorted
    here). VocalTractLab takes the highest crossing facing up for the tongue's top and all under it for tongue. Where
    a part overhangs -- the tip, over the air under it -- a crossing facing down, the part's underside, lies under
    the top, and under that the tongue's body or the mouth's floor: so the air under the tip is told from the tip.
    VocalTractLab's profile gives that air up at once where a cutting plane first meets the tip's end; the whole
    between the walls keeps it (`cut_passage_over`). A crossing facing down with none facing up over it closes
    nothing and is left out, as the highest-facing-up rule leaves it -- but where it lies on the last one facing up
    (`FOLD_TIE_CM`), or both are in their lines' run-on: there the two are one fold of the surface met at its edge,
    tissue of no thickness whichever comes first, and neither is the body's top. A crossing facing down in its cut's
    run-on alone is the cut's line carried past the surface's edge, and shows no underside. Nor is a top the plane meets along
    its triangle's edge (`Crossing::edge_on`): the tip's end seen edge on, which the triangles on either side of
    the edge report or not as their rounding has it -- tissue of no thickness over whatever lies under it. What the
    cuts do not show -- the surface is an open sheet, each rib of its own width, and its edges are ragged -- the
    tip's own shape gives (`Tip`). */
/*
    (of two at one height the one facing down over the one facing up, and the surface's own over its neighbour's run-on:
    what is read there is then the surface's, not the order its triangles came in)

    (the crossings facing down over the last facing up taken off; and that one with them where the lowest of
    them is the same fold as it)

    (tissue of no thickness over what is left of the stack; over nothing, a top with no underside under it)

    (a crossing facing down in its cut's run-on is the cut's line carried past the surface's edge: no underside) */
fn tongue_stacks(crossings: &mut [Crossing]) -> Stacks {
    let mut stacks = Stacks {
        body: [INVALID_PROFILE_SAMPLE; NUM_PROFILE_SAMPLES],
        tissue: [0.0; NUM_PROFILE_SAMPLES],
        folded: [false; NUM_PROFILE_SAMPLES],
    };
    crossings.sort_unstable_by(|a, b| a.sample.cmp(&b.sample).then(a.height.total_cmp(&b.height)).then(b.up.cmp(&a.up)).then(a.own.cmp(&b.own)).then(a.edge_on.cmp(&b.edge_on)));
    let mut k = 0;
    while k < crossings.len() {
        let i = crossings[k].sample as usize;
        let mut end = k;
        while end < crossings.len() && crossings[end].sample as usize == i {
            end += 1;
        }
        let mut n = end - k;
        let mut thin = false;
        loop {
            let mut last_up = n;
            while last_up > 0 && !crossings[k + last_up - 1].up {
                last_up -= 1;
            }
            if last_up == 0 {
                n = 0;
                break;
            }
            let up = crossings[k + last_up - 1];
            let fold = last_up < n && {
                let down = crossings[k + last_up];
                (!up.own && !down.own) || down.height - up.height <= FOLD_TIE_CM
            };
            if fold || up.edge_on {
                thin = true;
                n = last_up - 1;
            } else {
                n = last_up;
                break;
            }
        }
        stacks.folded[i] = thin && n > 0;
        let stack = &crossings[k..k + n];
        let passed = |c: &Crossing| c.up || !c.own;
        let mut j = 0;
        while j < stack.len() && passed(&stack[j]) {
            if stack[j].up {
                stacks.body[i] = stack[j].height;
            }
            j += 1;
        }
        while j < stack.len() {
            let from = stack[j].height;
            while j < stack.len() && !stack[j].up {
                j += 1;
            }
            let mut to = None;
            while j < stack.len() && passed(&stack[j]) {
                if stack[j].up {
                    to = Some(stack[j].height);
                }
                j += 1;
            }
            if let Some(to) = to {
                stacks.tissue[i] += to - from;
                stacks.folded[i] = true;
            }
        }
        k = end;
    }
    stacks
}

/**
    The air under the tongue's own top at each sample, for the whole between the walls (cm of the cutting line; invalid
    where nothing tells it), from the tongue's own top there and the floor it lies over (`tongue_stacks`, `Tip`). At a
    sample whose cuts show an underside: the top's height over the body's and the tissue between -- the body the tongue's
    own cut under the underside, or where the plane cuts none there (the tip's wall narrower than the tip) the body's level
    behind the wall -- the floor itself up a line that leans back, which goes down through the air in front of the wall
    --, and never under the floor. At a sample with no underside under its top: nil -- but under a top of the tip's whose
    line passes the wall's plane under the wall's top: an underside is wanting there only because the surface's edge is
    ragged, and the air is taken as the samples beside it have it, down to the body's level at the most. Beside the
    tongue's own cut VocalTractLab holds the cut's outermost height out to the walls, as tissue. Where that height is the
    tip's, the whole takes the body's level instead: the tip overhangs, and what is held out beside it is given up as air
    the instant a plane has the wall for the tongue's edge. */
/*
    (no floor laid here; or an underside under the wall's own cut or the body's, up a line that leans forward: the
    surface's ragged edge, and no air) */
fn air_under_the_tongue_of(tongue: &Profile, floor: &Profile, crossings: &mut [Crossing], tip: &Tip<'_>) -> Profile {
    const INVALID: f64 = INVALID_PROFILE_SAMPLE;
    let stacks = tongue_stacks(crossings);
    let mut under: Profile = [INVALID; NUM_PROFILE_SAMPLES];
    let own = |i: &usize| tongue[*i] != INVALID;
    for i in (0..NUM_PROFILE_SAMPLES).filter(own) {
        let top = tongue[i];
        if stacks.folded[i] {
            let body = stacks.body[i];
            let base = if body != INVALID {
                if floor[i] != INVALID && floor[i] > body { floor[i] } else { body }
            } else if floor[i] != INVALID && (tip.holds(top) || !tip.leans_forward()) {
                let level = if tip.holds(top) { tip.body_level } else { MIN_PROFILE_VALUE };
                if floor[i] > level { floor[i] } else { level }
            } else {
                top - stacks.tissue[i]
            };
            under[i] = (top - (base + stacks.tissue[i])).max_c(0.0);
        } else if !tip.holds(top) || tip.tissue_under(i) {
            under[i] = 0.0;
        }
    }
    let there = |x: &f64| *x != INVALID;
    let ends = under.iter().position(there).zip(under.iter().rposition(there));
    fill_gaps(&mut under, ends);
    for i in (0..NUM_PROFILE_SAMPLES).filter(own) {
        if !stacks.folded[i] && under[i] != INVALID && tip.holds(tongue[i]) {
            under[i] = under[i].min_c((tongue[i] - tip.body_level).max_c(0.0));
        }
    }
    if let (Some(first), Some(last)) = ((0..NUM_PROFILE_SAMPLES).find(own), (0..NUM_PROFILE_SAMPLES).rfind(own)) {
        for (edge, beside) in [(first, 0..first), (last, last + 1..NUM_PROFILE_SAMPLES)] {
            under[beside].fill(if tip.holds(tongue[edge]) { (tongue[edge] - tip.body_level).max_c(0.0) } else { 0.0 });
        }
    }
    under
}

/**
    The profiles kept from one sample to another and marked invalid beyond, the lower held at the upper where it
    would pass it (the tongue against the palate: no opening, never less than none). */
fn enclose(upper: &mut Profile, lower: &mut Profile, leftmost: usize, rightmost: usize) {
    for (l, &u) in lower[leftmost..=rightmost].iter_mut().zip(&upper[leftmost..=rightmost]) {
        *l = if *l > u { u } else { *l };
    }
    for profile in [upper, lower] {
        profile[..leftmost].fill(INVALID_PROFILE_SAMPLE);
        profile[rightmost + 1..].fill(INVALID_PROFILE_SAMPLE);
    }
}

/**
    A profile's outermost samples closed (getCrossProfiles' end): the first and the last at which both walls are laid,
    sought from either end as far as the middle, and each wall brought there to the middle between the two. Those two samples. */
fn close_ends(upper: &mut Profile, lower: &mut Profile) -> (usize, usize) {
    const INVALID: f64 = INVALID_PROFILE_SAMPLE;
    const N: usize = NUM_PROFILE_SAMPLES;
    const N2: usize = HALF_WAY;
    let mut leftmost = 0;
    while (upper[leftmost] == INVALID || lower[leftmost] == INVALID) && leftmost < N2 - 1 {
        leftmost += 1;
    }
    let mut rightmost = N - 1;
    while (upper[rightmost] == INVALID || lower[rightmost] == INVALID) && rightmost > N2 {
        rightmost -= 1;
    }
    for end in [leftmost, rightmost] {
        if upper[end] != INVALID && lower[end] != INVALID {
            let m = 0.5 * (upper[end] + lower[end]);
            upper[end] = m;
            lower[end] = m;
        }
    }
    (leftmost, rightmost)
}

/**
    A cross-section's whole area between its walls (cm^2), from its profiles before any passage is cut out of them
    (`cut_passage`): all that the walls enclose, a contact across it or none. What a contact cuts off is still air
    between the same walls -- the tongue's side has moved a hundredth of a millimetre, not across a third of a square
    centimetre -- so the walls displace air by this area and sound travels in the passage's
    (research/VOCALWIND_DEEPER_MODELS.md, 7, *what a contact cuts off is the passage laid out anew, not a wall's
    motion*). Summed as the passage's is, over the samples the profiles reach, the lower held at the upper where it would
    pass it (`enclose`), its outermost samples closed as the passage's are (`close_ends`) and the grid's two ends left out
    as the rule leaves them, so that where nothing is cut it is the passage's area to the bit. */
fn whole_area(upper: &Profile, lower: &Profile, leftmost: usize, rightmost: usize) -> f64 {
    const N: usize = NUM_PROFILE_SAMPLES;
    let laid = |i: usize| upper[i] != INVALID_PROFILE_SAMPLE;
    let (mut first, mut last) = (leftmost.max(1), rightmost.min(N - PAIR));
    while !laid(first) && first < HALF_WAY - 1 {
        first += 1;
    }
    while !laid(last) && last > HALF_WAY {
        last -= 1;
    }
    let mut gap = [0.0; N];
    for i in first + 1..last {
        gap[i] = if lower[i] > upper[i] { 0.0 } else { upper[i] - lower[i] };
    }
    let mut area = 0.0;
    for i in first..last {
        if laid(i) && laid(i + 1) {
            area += HALF * (gap[i] + gap[i + 1]) * PROFILE_SAMPLE_LENGTH;
        }
    }
    area
}

/// A cross-section's area and perimeter from its profiles (getCrossSection).
pub(crate) fn cross_section_of(upper: &Profile, lower: &Profile) -> (f64, f64) {
    cross_section_between(upper, lower, 0, NUM_PROFILE_SAMPLES - 1)
}

/// `cross_section_of`, from one of the profiles' samples to another.
fn cross_section_between(upper: &Profile, lower: &Profile, first: usize, last: usize) -> (f64, f64) {
    const INVALID: f64 = INVALID_PROFILE_SAMPLE;
    let d2 = PROFILE_SAMPLE_LENGTH * PROFILE_SAMPLE_LENGTH;
    let (mut area, mut circ) = (0.0, 0.0);
    for (upper, lower) in upper[first..=last].array_windows().zip(lower[first..=last].array_windows()) {
        let (&[u0, u1], &[l0, l1]) = (upper, lower);
        if u0 != INVALID && u1 != INVALID && l0 != INVALID && l1 != INVALID {
            area += HALF * ((u0 - l0) + (u1 - l1)) * PROFILE_SAMPLE_LENGTH;
            let (a, b) = (u1 - u0, l1 - l0);
            circ += (a * a + d2).sqrt() + (b * b + d2).sqrt();
        }
    }
    (area, circ)
}

/// The C++'s `if (y < m) m = y;` and `if (y > m) m = y;` (f64::min and max treat NaN otherwise).
pub(crate) trait CMinMax {
    fn min_c(self, y: f64) -> f64;
    fn max_c(self, y: f64) -> f64;
}
impl CMinMax for f64 {
    #[inline]
    fn min_c(self, y: f64) -> f64 {
        if y < self {
            y
        } else {
            self
        }
    }
    #[inline]
    fn max_c(self, y: f64) -> f64 {
        if y > self {
            y
        } else {
            self
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::blend::{synthesis_home, voices_file, Voices};
    use crate::v24::speaker::Speaker;
    use crate::v24::tract::{VocalTract, NUM_CENTERLINE_POINTS};

    /// The previous planes need the same passage with or without the tissue measurements of the current ones.
    #[test]
    fn measuring_tissue_leaves_all_cuts_in_place() {
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let mut tract = Speaker::read(&file).unwrap().tract;
        tract.mended = true;
        let mut params = tract.shape("a").unwrap().to_vec();
        params.push(0.5);
        tract.calculate(&params);
        let tube = tract.tube();
        let measured = tract.cuts.clone();
        assert!(measured.len() > NUM_CENTERLINE_POINTS);
        assert!(measured.iter().any(|s| s.tissue.tongue > 0.0));
        assert!(measured.iter().any(|s| s.tissue.bone > 0.0));
        tract.calc_cross_sections(false);
        tract.cross_sections_to_tube_sections();
        assert_eq!(measured.len(), tract.cuts.len());
        for (a, b) in measured.iter().zip(&tract.cuts) {
            assert_eq!(b.tissue, super::Tissue::default());
            let geometry = |cut: &super::CrossSection| [cut.area, cut.whole, cut.under, cut.parted, cut.pressed, cut.circ, cut.across, cut.pos].map(f64::to_bits);
            assert_eq!(geometry(a), geometry(b));
            assert_eq!((a.articulator, a.read_for), (b.articulator, b.read_for));
        }
        let held = tract.tube();
        assert_eq!(held.length_cm, tube.length_cm);
        assert_eq!(held.area_cm2, tube.area_cm2);
        assert_eq!(held.cut_off_cm2, tube.cut_off_cm2);
        tract.calculate(&params);
        assert_eq!(tract.tube().gives_more, tube.gives_more);
    }

    /**
        Postures a rounding apart lay one tract, mended: over JD2's stored postures and eight steps between each two
        that follow one another, a posture and the same one with each parameter a few roundings up or down have every
        cross-section's area the same to a billionth of a cm2. Unmended they do not: VocalTractLab samples a cut in a
        point (`surface::is_line`) along the direction its rounding leaves, and where that reaches a sample of the
        profile the cross-section is one area or another -- found 4 December 2026 in a held [s], one cross-section
        behind the incisors 1.73 or 1.38 cm2 from frame to frame (research/VOCALWIND_DEEPER_MODELS.md, 1.10, *A cut in
        a point*). */
    // (how many postures have a cross-section further from itself than that, a rounding apart, and the furthest)
    #[test]
    fn postures_a_rounding_apart_lay_one_tract() {
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        const STEPS: usize = 8;
        const ROUNDINGS: f64 = 4.0;
        const WAYS: usize = 4;
        const SAME_CM2: f64 = 1e-9;
        let areas = |tract: &mut VocalTract, params: &[f64]| -> Vec<f64> {
            tract.calculate(params);
            (0..NUM_CENTERLINE_POINTS).map(|k| tract.cross_section[k].area).collect()
        };
        let apart = |mended: bool| -> (usize, f64) {
            let mut tract = speaker.tract.clone();
            tract.mended = mended;
            let shapes = tract.shapes.clone();
            let (mut postures, mut furthest) = (0, 0.0f64);
            for pair in shapes.windows(2) {
                for step in 0..STEPS {
                    let share = step as f64 / STEPS as f64;
                    let params: Vec<f64> = pair[0].1.iter().zip(&pair[1].1).map(|(a, b)| a + share * (b - a)).collect();
                    let own = areas(&mut tract, &params);
                    let mut most = 0.0f64;
                    for way in 0..WAYS {
                        let moved: Vec<f64> = params.iter().enumerate().map(|(j, p)| p * (1.0 + if (j >> way) & 1 == 0 { ROUNDINGS } else { -ROUNDINGS } * f64::EPSILON)).collect();
                        for (a, b) in own.iter().zip(areas(&mut tract, &moved)) {
                            most = most.max((a - b).abs());
                        }
                    }
                    if most > SAME_CM2 {
                        postures += 1;
                    }
                    furthest = furthest.max(most);
                }
            }
            (postures, furthest)
        };
        let (own, own_furthest) = apart(false);
        let (mended, mended_furthest) = apart(true);
        assert!(own > 0, "VocalTractLab's own geometry was to differ at postures a rounding apart, and does at none (the furthest {own_furthest:e} cm2)");
        assert_eq!(mended, 0, "mended, {mended} postures differ from themselves a rounding apart, by up to {mended_furthest:e} cm2 (unmended {own}, {own_furthest:e})");
    }

    /**
        The planes' own motion is told from the walls' (research/VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and
        the tissue stands*). A posture laid after itself has no plane moved: its sections on the planes before are
        its own, to the bit, and its tube tells none. And JD2's stored postures are taken each to the next in 128
        steps, finer than any frame, so that walls move a section's whole by little in one and a leap keeps its
        size: each step's tissue is laid on the planes of the step before (`VocalTract::calculate_after`) and on
        its own, which is `calculate`'s to the bit, and the walls' part of each section's change is taken as the
        stepper takes it (`tube::planes_part`). On the frame's own planes a section's whole leaps by a tenth of a
        cm2 or more in a step 2,036 times, by up to 2.32 cm2: in the mouth above all, its planes moving over the
        tongue's tip and the teeth. The same tissue on the planes before leaps oftener, 5,387 times -- 3,456 of
        them the first section's, whose plane the centre line carries with the larynx's end, and 1,173 in the
        pharynx's sixth, seventh and eighth --, which is why that account alone is not the walls' (asserted: the
        case is one where it must fail). The walls' part, the middle of the two and nothing, leaps
        616 times, by up to 1.03 cm2, and never where the whole does not: under a third of the leaps are left, an
        edge and a plane crossing on both rulers at once.

        The steps a posture is taken to the next in; a leap of a section's whole in one (cm2); and a rounding's
        room in an area's difference (cm2).

        How many times the whole's leaps the walls' part's are to go into.

        Every which step a tract that does not stand on the frame before lays it too. */
    /*
        (the whole's change on the frame's own planes, the same tissue's on the planes before, and the walls'
        part: each one's leaps, its furthest, and the volume it swept in all, cm3; the leaps by section)

        (a tract that does not stand on the frame before -- a worker of several's -- lays that frame's
        planes from its parameters and tells the same, where both layings found their incisors) */
    #[test]
    fn the_planes_motion_is_told_from_the_walls() {
        use crate::v24::tract::NUM_TUBE_SECTIONS;
        use crate::v24::tube::{planes_part, Tube, FIRST_PHARYNX_SECTION, NUM_PHARYNX_MOUTH_SECTIONS};
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        const STEPS: usize = 128;
        const LEAP_CM2: f64 = 0.1;
        const ROUNDING_CM2: f64 = 1e-12;
        const MOST_LEFT: f64 = 3.0;
        const COLD: usize = 16;
        let mut colds = 0;
        let sections = FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS;
        let tube_of = |t: &crate::v24::tract::TractTube| {
            let mut tube = Tube::new();
            tube.set_from_tract(t);
            tube
        };
        let mut tract = speaker.tract.clone();
        let shapes = tract.shapes.clone();
        for (name, params) in &shapes {
            tract.calculate_after(params, params);
            let t = tract.tube();
            let h = t.held.as_ref().unwrap();
            assert!((0..NUM_TUBE_SECTIONS).all(|s| h.area_cm2[s] == t.area_cm2[s] && h.cut_off_cm2[s] == t.cut_off_cm2[s] && h.length_cm[s] == t.length_cm[s]), "{name} after itself: its sections on the planes before are not its own");
            assert!(tube_of(&t).section.iter().all(|s| s.anew_cm2 == 0.0), "{name} after itself: a plane told moved");
        }
        let (mut leaps, mut furthest, mut swept) = ([0usize; 3], [0.0f64; 3], [0.0f64; 3]);
        let mut by_section = vec![[0usize; 3]; NUM_PHARYNX_MOUTH_SECTIONS];
        let mut steps = 0;
        for pair in shapes.windows(2) {
            let at = |k: usize| -> Vec<f64> { pair[0].1.iter().zip(&pair[1].1).map(|(a, b)| a + (b - a) * k as f64 / STEPS as f64).collect() };
            tract.calculate(&at(0));
            let mut was = tube_of(&tract.tube());
            for k in 1..=STEPS {
                let mut alone = tract.clone();
                alone.calculate(&at(k));
                tract.calculate_after(&at(k - 1), &at(k));
                let (t, own) = (tract.tube(), alone.tube());
                if k % COLD == 0 {
                    let mut cold = speaker.tract.clone();
                    cold.calculate_after(&at(k - 1), &at(k));
                    let (h, c) = (t.held.as_ref().unwrap(), cold.tube().held.unwrap());
                    if h.incisor_found && c.incisor_found {
                        assert!(h.area_cm2 == c.area_cm2 && h.cut_off_cm2 == c.cut_off_cm2 && h.length_cm == c.length_cm, "{} to {}, step {k}: a tract not standing on the frame before lays its tissue on other planes", pair[0].0, pair[1].0);
                        colds += 1;
                    }
                }
                assert!(t.area_cm2 == own.area_cm2 && t.cut_off_cm2 == own.cut_off_cm2 && t.length_cm == own.length_cm && t.incisor_pos_cm == own.incisor_pos_cm, "{} to {}, step {k}: the frame's own sections are not `calculate`'s", pair[0].0, pair[1].0);
                let tube = tube_of(&t);
                for s in sections.clone() {
                    let (before, now) = (&was.section[s], &tube.section[s]);
                    let whole = (now.area_cm2 + now.cut_off_cm2) - (before.area_cm2 + before.cut_off_cm2);
                    let walls = whole - planes_part(before, now);
                    assert!(walls.abs() <= whole.abs() + ROUNDING_CM2 && walls * whole >= 0.0, "{} to {}, step {k}, section {s}: the walls' part {walls} cm2 of a whole's change of {whole}", pair[0].0, pair[1].0);
                    for (i, change) in [whole, whole - now.anew_cm2, walls].into_iter().enumerate() {
                        if change.abs() > LEAP_CM2 {
                            leaps[i] += 1;
                            by_section[s - FIRST_PHARYNX_SECTION][i] += 1;
                        }
                        furthest[i] = furthest[i].max(change.abs());
                        swept[i] += change.abs() * now.length_cm;
                    }
                }
                was = tube;
                steps += 1;
            }
        }
        assert!(colds > steps / (2 * COLD), "a tract not standing on the frame before was to be compared at most steps: {colds} of {steps}");
        assert!(by_section.iter().all(|n| n[2] <= n[0]), "the walls' part leapt in a section oftener than its whole");
        assert!(leaps[1] > leaps[0], "the tissue on the planes before was to leap oftener than the whole: {} and {}", leaps[1], leaps[0]);
        assert!(MOST_LEFT * leaps[2] as f64 <= leaps[0] as f64 && furthest[2] <= furthest[0], "the walls' part leapt {} times, by up to {} cm2, where the whole did {} times, by up to {}", leaps[2], furthest[2], leaps[0], furthest[0]);
        eprintln!("{} postures, {steps} steps: {} leaps of a section's whole by {LEAP_CM2} cm2 or more in a step (the furthest {:.2} cm2), {} of the same tissue's on the planes before (the furthest {:.2}), {} of the walls' part (the furthest {:.2}); swept in all {:.1} cm3 by the whole, {:.1} on the planes before, {:.1} by the walls' part", shapes.len(), leaps[0], furthest[0], leaps[1], furthest[1], leaps[2], furthest[2], swept[0], swept[1], swept[2]);
    }

    /**
        What the tongue's tip displaces goes in front of it, on JD2's own postures (research/
        VOCALWIND_DEEPER_MODELS.md, 7, under that name). Each stored posture is taken to the next in eight steps,
        each step's tube read by one reader all the way, its planes' own motion summed along the steps as a
        stepper sums it (`tube::planes_part`). No section's air under the tongue's top is more than its air beside
        its passage, and beside a shut passage it is all of that air. No section is sent anything while it stands
        shut; and what the core's law has fall on the tongue's air (`passive::vented_area`, by how much of the air
        beside each passage is the tongue's) is what is sent, but for what passes the mouth's last section.
        Counted: the tubes with such air, the most of it in one, the sections it lies in and those sent what its
        walls displace, how much that came to in all and how much of it passed the mouth's last section, and the
        most air beside the passages that is not the tongue's (what a contact cuts off). Each stored closure says
        how much air lies under its tongue and how far it is from the lips.

        The steps a posture is taken to the next in; a rounding's room in an area (cm2); and the most of what
        falls on the tongue's air that may pass the mouth's last section. */
    /*
        (the reader, one all the way, and what it has sent; the frame before as the tract gave it, the planes'
        sums, and the tube read before)

        (the tubes read and those with air under the tongue; the most of it in one, and the most beside the
        passages that is not the tongue's; the sections it lies in and those sent its walls' motion, first and
        last; what fell on it of its walls' motion, what was sent and what passed the mouth's end, each reading's
        whichever its sign; the sections shut over such air) */
    #[test]
    fn what_the_tongues_tip_displaces_goes_in_front_of_it_between_the_postures() {
        use crate::v24::passive::vented_area;
        use crate::v24::tds::{TdsModel, TubeCoefficients, MIN_AREA_CM2};
        use crate::v24::tube::{planes_part, Tube, FIRST_PHARYNX_SECTION, NUM_PHARYNX_MOUTH_SECTIONS};
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        const STEPS: usize = 8;
        const ROUNDING_CM2: f64 = 1e-12;
        const PASSED: f64 = 1e-6;
        let mut tract = speaker.tract.clone();
        let shapes = tract.shapes.clone();
        let sections = FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS;
        let mut core = TdsModel::new();
        let mut k = TubeCoefficients::default();
        let mut sent_before = k.sent;
        let (mut frame_before, mut read_before): (Option<Tube>, Option<Tube>) = (None, None);
        let mut planes = vec![0.0; NUM_PHARYNX_MOUTH_SECTIONS];
        let (mut tubes, mut with_air, mut most, mut most_other) = (0usize, 0usize, 0.0f64, 0.0f64);
        let (mut lies, mut sent_to, mut shut_over) = ((usize::MAX, 0usize), (usize::MAX, 0usize), 0usize);
        let (mut displaced, mut sent, mut passed) = (0.0f64, 0.0f64, 0.0f64);
        for pair in shapes.windows(2) {
            for step in 0..STEPS {
                let params: Vec<f64> = pair[0].1.iter().zip(&pair[1].1).map(|(a, b)| a + (b - a) * step as f64 / STEPS as f64).collect();
                tract.calculate(&params);
                let mut frame = Tube::new();
                frame.set_from_tract(&tract.tube());
                let mut tube = frame.clone();
                for s in sections.clone() {
                    if let Some(before) = &frame_before {
                        planes[s - FIRST_PHARYNX_SECTION] += planes_part(&before.section[s], &frame.section[s]);
                    }
                    tube.section[s].anew_cm2 = planes[s - FIRST_PHARYNX_SECTION];
                }
                core.set_tube(&tube, false);
                core.tube_coefficients(&mut k);
                let (mut under, mut other, mut fell, mut went) = (0.0, 0.0, 0.0, 0.0);
                for s in sections.clone() {
                    let now = &tube.section[s];
                    let (u, cut) = (now.under_cm2, now.cut_off_cm2);
                    assert!(u >= 0.0 && u <= cut, "{} to {}, step {step}, section {s}: {u} cm2 under the tongue of {cut} beside the passage", pair[0].0, pair[1].0);
                    let came = k.sent[s] - sent_before[s];
                    if now.area_cm2 <= MIN_AREA_CM2 {
                        assert!((u - cut).abs() <= ROUNDING_CM2, "{} to {}, step {step}, section {s}: beside a shut passage {cut} cm2, {u} of it under the tongue", pair[0].0, pair[1].0);
                        assert_eq!(came, 0.0, "{} to {}, step {step}, section {s}: a shut section was sent {came} cm3", pair[0].0, pair[1].0);
                        shut_over += (u > 0.0) as usize;
                    }
                    under += u * now.length_cm;
                    other += (cut - u) * now.length_cm;
                    if u > 0.0 {
                        lies = (lies.0.min(s), lies.1.max(s));
                    }
                    if came != 0.0 {
                        sent_to = (sent_to.0.min(s), sent_to.1.max(s));
                    }
                    went += came;
                    if let Some(before) = &read_before {
                        let was = &before.section[s];
                        if was.under_cm2 + u != 0.0 {
                            let (walls, _) = vented_area(was.area_cm2.max(MIN_AREA_CM2), now.area_cm2.max(MIN_AREA_CM2), was.cut_off_cm2, cut, now.anew_cm2 - was.anew_cm2);
                            fell += walls * (was.under_cm2 + u) / (was.cut_off_cm2 + cut) * now.length_cm;
                        }
                    }
                }
                displaced += fell.abs();
                sent += went.abs();
                passed += (fell - went).abs();
                sent_before = k.sent;
                tubes += 1;
                with_air += (under > 0.0) as usize;
                most = most.max(under);
                most_other = most_other.max(other);
                let shut: Vec<usize> = sections.clone().filter(|&s| tube.section[s].area_cm2 <= MIN_AREA_CM2).map(|s| s - FIRST_PHARYNX_SECTION).collect();
                if step == 0 && !shut.is_empty() && under > 0.0 {
                    let front = (FIRST_PHARYNX_SECTION + shut[shut.len() - 1] + 1..sections.end).map(|s| tube.section[s].length_cm).sum::<f64>().abs();
                    let airs: Vec<(usize, f64)> = sections.clone().filter(|&s| tube.section[s].under_cm2 > 0.0).map(|s| (s - FIRST_PHARYNX_SECTION, (1e3 * tube.section[s].under_cm2).round() / 1e3)).collect();
                    eprintln!("{}: shut at sections {shut:?}, {front:.2} cm from the lips; {under:.3} cm3 under the tongue (section, cm2): {airs:?}", pair[0].0);
                }
                frame_before = Some(frame);
                read_before = Some(tube);
            }
        }
        eprintln!("{tubes} tubes between {} postures: {with_air} with air under the tongue's top, {most:.3} cm3 at the most, in sections {} to {} of the tongue's tube's {NUM_PHARYNX_MOUTH_SECTIONS}; of its walls' motion {displaced:.2} cm3 fell on it in all, {sent:.2} sent, to sections {} to {}, {:.2e} of it passing the mouth's last section; {shut_over} sections shut over such air; {most_other:.3} cm3 at the most beside the passages that is not the tongue's", shapes.len(), lies.0.wrapping_sub(FIRST_PHARYNX_SECTION), lies.1.wrapping_sub(FIRST_PHARYNX_SECTION), sent_to.0.wrapping_sub(FIRST_PHARYNX_SECTION), sent_to.1.wrapping_sub(FIRST_PHARYNX_SECTION), passed / displaced);
        assert!(with_air > 0 && shut_over > 0 && displaced > 0.0, "no air under the tongue's top in {tubes} tubes ({shut_over} sections shut over it)");
        assert!(passed <= PASSED * displaced, "{passed} cm3 passed the mouth's last section of {displaced} that fell on the tongue's air");
    }

    /**
        Lips that have met, drawn apart evenly, open as people's were filmed to (research/VOCALWIND_DEEPER_MODELS.md, 7, *A
        passage closes by degrees*): a slit as wide as a mouth's, its middle the highest, is shut until it is a millimetre high
        there, then opens at several times the speed its walls alone would open it at, as the breath blows lips apart,
        and past two millimetres is what lies between its walls. It never goes by more than its two edges, a place across
        the tract each, where they come to be a millimetre high themselves. Coming together, they leave open what lies between
        them until they touch. */
    // (the slit's width and how much lower it is at its edges; the walls' step; all cm)
    #[test]
    fn lips_drawn_apart_part_faster_than_they_are_drawn() {
        use super::Profile;
        use crate::v24::tract::{NUM_PROFILE_SAMPLES, PROFILE_GAP_CM, PROFILE_SAMPLE_LENGTH};
        const WIDE: f64 = 2.5;
        const LENS: f64 = 0.05;
        const STEP_CM: f64 = 0.0005;
        const EDGES_CM2: f64 = 2.0 * PROFILE_SAMPLE_LENGTH * PROFILE_GAP_CM;
        const ROUNDING_CM2: f64 = 1e-12;
        let slit = |height: f64| {
            let (mut upper, mut lower): (Profile, Profile) = ([0.0; NUM_PROFILE_SAMPLES], [0.0; NUM_PROFILE_SAMPLES]);
            let across = |i: usize| (i as f64 - 0.5 * (NUM_PROFILE_SAMPLES - 1) as f64) * PROFILE_SAMPLE_LENGTH / (0.5 * WIDE);
            let within: Vec<usize> = (0..NUM_PROFILE_SAMPLES).filter(|&i| across(i).abs() <= 1.0).collect();
            within.iter().for_each(|&i| upper[i] = height - LENS * across(i) * across(i));
            let between = super::whole_area(&upper, &lower, within[0], within[within.len() - 1]);
            let cut = super::cut_passage_over(&mut upper, &mut lower, None, (within[0], within[within.len() - 1]), super::Between { tongue: true, lips: true }, true);
            (cut.parted, cut.area, between)
        };
        let slits: Vec<(f64, f64, f64)> = (0..600).map(|k| slit(k as f64 * STEP_CM)).collect();
        let areas: Vec<f64> = slits.iter().map(|s| s.0).collect();
        let speed = |from: f64, to: f64| (areas[(to / STEP_CM) as usize] - areas[(from / STEP_CM) as usize]) / (to - from);
        let (parting, parted) = (speed(0.1, 0.2), speed(0.22, 0.29));
        let most = areas.windows(2).fold(0.0f64, |most, w| most.max(w[1] - w[0]));
        println!("parting {parting:.2} cm2 a cm, parted {parted:.2}; the most in a step {most:.5} cm2");
        assert!(areas[..(0.1 / STEP_CM) as usize].iter().all(|a| *a == 0.0), "shut to a millimetre");
        assert!(parting > 1.5 * parted && parted > 0.9 * WIDE, "parting {parting} cm2 a cm, parted {parted}");
        assert!(areas.windows(2).all(|w| w[1] >= w[0]) && most < EDGES_CM2, "a leap of {most} cm2 in a step");
        assert!(slits[..(0.1 / STEP_CM) as usize].iter().all(|(_, area, between)| (area - between).abs() < ROUNDING_CM2), "lips under a millimetre apart that have not met, open by what lies between them");
        assert!(slits.windows(2).all(|w| w[1].1 >= w[0].1 && w[1].1 - w[0].1 < EDGES_CM2) && slits.iter().all(|(parted, area, _)| parted <= area), "they come together by degrees, never less open than where they had met");
    }

    /**
        Walls that barely move barely move the whole, however the passage leaps (research/VOCALWIND_DEEPER_MODELS.md,
        7, *What a contact cuts off*). The walls' profiles at every cutting plane of some of JD2's postures -- vowels,
        a lateral, fricatives, a closure -- have their lower raised five thousandths of a millimetre at a time, whole
        or by its sides alone, and the passage is cut out of each (`cut_passage`). The passage leaps: the two rules that
        cut it drop all that lies beyond a contact, or beyond a profile's end under a millimetre open, at once. The
        whole between the walls never moves by more than the profile's width times the walls' step, which is all a
        wall that far moved can sweep: so it is by the whole that walls displace air. Nothing cut off is less than
        nothing. One step is left out of that bound, a passage's shutting altogether: the whole goes with it, and
        what goes is a gap nowhere a millimetre open -- under the profile's width times that millimetre.

        The walls' step (cm: five thousandths of a millimetre, a twentieth of the least opening the rules keep);
        how far they are raised in all (cm); a passage's leap (cm2: over ten times what the widest wall sweeps in
        a step, 0.0035 cm2); and a rounding's room in an area's sum (cm2). */
    // (the lower raised whole, then by its sides alone, the midline standing)
    #[test]
    fn walls_that_barely_move_barely_move_the_whole() {
        use super::Profile;
        use crate::v24::tract::{INVALID_PROFILE_SAMPLE, NUM_PROFILE_SAMPLES, PROFILE_GAP_CM, PROFILE_LENGTH};
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        const STEP_CM: f64 = 0.0005;
        const RISE_CM: f64 = 0.4;
        const LEAP_CM2: f64 = 0.05;
        const ROUNDING_CM2: f64 = 1e-12;
        const POSTURES: [&str; 8] = ["a", "i", "u", "tt-alveolar-lateral(a)", "tt-alveolar-fricative(i)", "tt-postalveolar-fricative(u)", "tb-velar-closure(a)", "ll-labial-closure(i)"];
        let mut tract = speaker.tract.clone();
        let shapes = tract.shapes.clone();
        let (mut leaps, mut furthest, mut most_swept, mut cut, mut profiles) = (0, 0.0f64, 0.0f64, 0.0f64, 0);
        let (mut shuttings, mut most_shut) = (0, 0.0f64);
        for name in POSTURES {
            let params = &shapes.iter().find(|s| s.0 == name).unwrap_or_else(|| panic!("JD2 has no posture {name}")).1;
            tract.calculate(params);
            for k in 0..NUM_CENTERLINE_POINTS {
                let (p, n) = (tract.center_line[k].point, tract.center_line[k].normal);
                let (mut upper, mut lower): (Profile, Profile) = ([0.0; NUM_PROFILE_SAMPLES], [0.0; NUM_PROFILE_SAMPLES]);
                let super::Walls { leftmost, rightmost, .. } = tract.wall_profiles(p, n, &mut upper, &mut lower, true, None);
                profiles += 1;
                for sides in [false, true] {
                    let mut was: Option<(f64, f64)> = None;
                    for step in 0..=(RISE_CM / STEP_CM) as usize {
                        let (mut passage, mut raised) = (upper, lower);
                        for (i, x) in raised.iter_mut().enumerate() {
                            if *x != INVALID_PROFILE_SAMPLE {
                                let share = if sides { (i as f64 - 0.5 * (NUM_PROFILE_SAMPLES - 1) as f64).abs() / (0.5 * (NUM_PROFILE_SAMPLES - 1) as f64) } else { 1.0 };
                                *x += step as f64 * STEP_CM * share;
                            }
                        }
                        let whole = super::cut_passage(&mut passage, &mut raised, leftmost, rightmost, true);
                        let area = super::cross_section_of(&passage, &raised).0;
                        assert!(whole >= area - ROUNDING_CM2, "{name}, plane {k}, step {step}: the whole {whole} cm2 under the passage's {area}");
                        cut = cut.max(whole - area);
                        if let Some((whole_was, area_was)) = was {
                            let swept = (whole - whole_was).abs();
                            if (area > 0.0) != (area_was > 0.0) {
                                shuttings += 1;
                                most_shut = most_shut.max(swept);
                                assert!(swept <= PROFILE_LENGTH * (PROFILE_GAP_CM + STEP_CM), "{name}, plane {k}, step {step}: a passage shutting took {swept} cm2 of the whole with it");
                            } else {
                                most_swept = most_swept.max(swept);
                                assert!(swept <= PROFILE_LENGTH * STEP_CM + ROUNDING_CM2, "{name}, plane {k}, step {step}: walls moved {STEP_CM} cm moved the whole {swept} cm2");
                            }
                            if (area - area_was).abs() > LEAP_CM2 {
                                leaps += 1;
                                furthest = furthest.max((area - area_was).abs());
                            }
                        }
                        was = Some((whole, area));
                    }
                }
            }
        }
        eprintln!("{profiles} profiles: {leaps} leaps of a passage, the furthest {furthest:.3} cm2, the most cut off {cut:.3} cm2; the whole moved {most_swept:.5} cm2 at most in a step of {STEP_CM} cm (the bound {:.5}); {shuttings} shuttings, the most gone with one {most_shut:.3} cm2 (the bound {:.3})", PROFILE_LENGTH * STEP_CM, PROFILE_LENGTH * (PROFILE_GAP_CM + STEP_CM));
        assert!(shuttings > 0, "a passage was to shut altogether somewhere as the walls closed");
        assert!(leaps > 0, "a rule was to cut a passage somewhere as the walls closed, and none leapt by {LEAP_CM2} cm2");
    }

    /**
        What a contact cuts off is still between the walls, on the tract as VocalTractLab lays it
        (research/VOCALWIND_DEEPER_MODELS.md, 7, *What a contact cuts off*). Under each of JD2's stored postures the
        tongue's sides alone are taken through their range: the centre line's cutting planes all but stand (they move
        by under a tenth of a millimetre over the whole range, the tongue's outline shifting a little with its sides).
        Where a section's passage changes by more than walls move it in a step, the step is halved toward the change
        twelve times: a leap keeps its size, and a wall's motion dwindles with the step. Each leap is then one of
        three things. Where the walls' own profiles stand across it and a cutting plane's passage shuts altogether or
        opens from shut, the whole goes or comes with it, by no more than a gap under a millimetre open. Where they
        stand and none does, a rule has cut the passage -- a contact, or a profile's end under a millimetre open --
        and the whole between the walls stands with them. Where the walls'
        profiles themselves leap, the tongue's own cut has leapt, no contact's cut: a cutting plane has met the tip's
        end, whose top VocalTractLab takes for the tongue's over all the air under it (the whole keeps that air:
        `the_air_under_the_tongues_tip_is_still_between_the_walls`); or the tongue's outermost cut, which is held out
        to the walls, has passed from one part of the tongue to another; or a rib's width has stepped by a sample.
        Counted here, the last two listed as a gap (research/RESEARCH_BACKLOG.md, *VocalTractLab lays the tongue's
        edges by leaps*).

        The steps of the tongue's sides across their range; how often a step with a leap in it is halved; a
        passage's leap (cm2: hundreds of times what the tongue's sides move it in the last of the halvings); how
        far a wall's profile may differ across a leap and be said to stand (cm: the tongue's sides' own motion in
        the last of the halvings, a thousand times over); and the furthest the tongue's sides may move a cutting
        plane across their whole range (cm, and of a turn's direction; measured, 0.02 mm at most). */
    /*
        (each section's passage and its whole, and the cutting planes, with the tongue's sides at a share of their range)

        (the walls' profiles at the cutting planes a section's area is taken from, with the tongue's sides at a share)

        (how far the walls' profiles differ between two lays of the same planes: a sample there in one and not in the other is a leap)

        (which of a section's cutting planes have a passage at all)

        (the section whose passage changed most in this step) */
    #[test]
    fn what_a_contact_cuts_off_is_still_between_the_walls() {
        use super::Profile;
        use crate::v24::tract::{INVALID_PROFILE_SAMPLE, NUM_PARAMS, NUM_PROFILE_SAMPLES, PROFILE_GAP_CM, PROFILE_LENGTH, TS1, TS2, TS3};
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        const STEPS: usize = 48;
        const HALVINGS: usize = 12;
        const LEAP_CM2: f64 = 0.05;
        const WALLS_STAND_CM: f64 = 1e-5;
        const PLANES_STAND: f64 = 0.01;
        let mut tract = speaker.tract.clone();
        let shapes = tract.shapes.clone();
        let set = |tract: &mut VocalTract, params: &[f64; NUM_PARAMS], share: f64| {
            let mut params = params.to_vec();
            for side in [TS1, TS2, TS3] {
                params[side] = tract.param[side].min + share * (tract.param[side].max - tract.param[side].min);
            }
            tract.calculate(&params);
        };
        let lay = |tract: &mut VocalTract, params: &[f64; NUM_PARAMS], share: f64| -> (Vec<f64>, Vec<f64>, Vec<[f64; 4]>) {
            set(tract, params, share);
            let tube = tract.tube();
            for (i, &cut) in tube.cut_off_cm2.iter().enumerate() {
                assert!(cut >= 0.0 && cut.is_finite(), "section {i} has {cut} cm2 cut off");
            }
            for cs in tract.cross_section.iter() {
                assert!(cs.whole >= cs.area, "a cross-section's whole {} cm2 under its passage's {}", cs.whole, cs.area);
            }
            let whole = tube.area_cm2.iter().zip(&tube.cut_off_cm2).map(|(a, c)| a + c).collect();
            let planes = tract.center_line.iter().map(|c| [c.point.x, c.point.y, c.normal.x, c.normal.y]).collect();
            (tube.area_cm2.to_vec(), whole, planes)
        };
        let walls = |tract: &mut VocalTract, params: &[f64; NUM_PARAMS], share: f64, section: usize| -> Vec<(Profile, Profile, usize, usize)> {
            set(tract, params, share);
            let ts = tract.tube_section[section];
            let near = |k: usize| k + 1 < NUM_CENTERLINE_POINTS && tract.cross_section[k + 1].pos >= ts.pos && tract.cross_section[k.max(1) - 1].pos <= ts.pos + ts.length;
            let planes: Vec<usize> = (0..NUM_CENTERLINE_POINTS).filter(|&k| near(k)).collect();
            planes.into_iter().map(|k| {
                let (p, n) = (tract.center_line[k].point, tract.center_line[k].normal);
                let (mut upper, mut lower): (Profile, Profile) = ([0.0; NUM_PROFILE_SAMPLES], [0.0; NUM_PROFILE_SAMPLES]);
                let super::Walls { leftmost, rightmost, .. } = tract.wall_profiles(p, n, &mut upper, &mut lower, true, None);
                (upper, lower, leftmost, rightmost)
            }).collect()
        };
        let apart = |a: &[(Profile, Profile, usize, usize)], b: &[(Profile, Profile, usize, usize)]| -> f64 {
            if a.len() != b.len() {
                return f64::INFINITY;
            }
            let mut most = 0.0f64;
            for (x, y) in a.iter().zip(b) {
                if x.2 != y.2 || x.3 != y.3 {
                    return f64::INFINITY;
                }
                for (p, q) in [(&x.0, &y.0), (&x.1, &y.1)] {
                    for i in x.2..=x.3 {
                        if (p[i] == INVALID_PROFILE_SAMPLE) != (q[i] == INVALID_PROFILE_SAMPLE) {
                            return f64::INFINITY;
                        }
                        most = most.max((p[i] - q[i]).abs());
                    }
                }
            }
            most
        };
        let open = |walls: &[(Profile, Profile, usize, usize)]| -> Vec<bool> {
            walls.iter().map(|w| {
                let (mut upper, mut lower) = (w.0, w.1);
                super::cut_passage(&mut upper, &mut lower, w.2, w.3, true) > 0.0
            }).collect()
        };
        let (mut cuts, mut furthest, mut most_moved, mut laid_anew, mut furthest_anew, mut planes_moved) = (0, 0.0f64, 0.0f64, 0, 0.0f64, 0.0f64);
        let (mut shuttings, mut most_shut) = (0, 0.0f64);
        let (mut postures_cut, mut postures_anew) = (0, 0);
        for (name, params) in &shapes {
            let mut was = lay(&mut tract, params, 0.0);
            let first = was.2.clone();
            let (mut cut_here, mut anew_here) = (false, false);
            for step in 1..=STEPS {
                let now = lay(&mut tract, params, step as f64 / STEPS as f64);
                for (a, b) in first.iter().zip(&now.2) {
                    for j in 0..a.len() {
                        planes_moved = planes_moved.max((a[j] - b[j]).abs());
                    }
                }
                let (mut i, mut most) = (0, 0.0f64);
                for k in 0..now.0.len() {
                    if (now.0[k] - was.0[k]).abs() > most {
                        (i, most) = (k, (now.0[k] - was.0[k]).abs());
                    }
                }
                if most > LEAP_CM2 {
                    let (mut a, mut b) = ((step - 1) as f64 / STEPS as f64, step as f64 / STEPS as f64);
                    let (mut at_a, mut at_b) = (was.clone(), now.clone());
                    for _ in 0..HALVINGS {
                        let mid = 0.5 * (a + b);
                        let at_mid = lay(&mut tract, params, mid);
                        if (at_mid.0[i] - at_a.0[i]).abs() >= (at_b.0[i] - at_mid.0[i]).abs() {
                            (b, at_b) = (mid, at_mid);
                        } else {
                            (a, at_a) = (mid, at_mid);
                        }
                    }
                    let (leap, moved) = ((at_b.0[i] - at_a.0[i]).abs(), (at_b.1[i] - at_a.1[i]).abs());
                    if leap > LEAP_CM2 {
                        let (walls_a, walls_b) = (walls(&mut tract, params, a, i), walls(&mut tract, params, b, i));
                        let walls_moved = apart(&walls_a, &walls_b);
                        if walls_moved <= WALLS_STAND_CM && open(&walls_a) != open(&walls_b) {
                            shuttings += 1;
                            most_shut = most_shut.max(moved);
                            assert!(moved <= PROFILE_LENGTH * PROFILE_GAP_CM, "{name}, the tongue's sides at {a} of their range, section {i}: a passage shutting took {moved} cm2 of the whole with it");
                        } else if walls_moved <= WALLS_STAND_CM {
                            cuts += 1;
                            cut_here = true;
                            furthest = furthest.max(leap);
                            most_moved = most_moved.max(moved);
                            assert!(moved <= 2.0 * PROFILE_LENGTH * WALLS_STAND_CM, "{name}, the tongue's sides at {a} of their range, section {i}: the passage leapt {leap} cm2 with the walls standing (they moved {walls_moved:e} cm), and the whole between them moved {moved} cm2");
                        } else {
                            laid_anew += 1;
                            anew_here = true;
                            furthest_anew = furthest_anew.max(leap);
                        }
                    }
                }
                was = now;
            }
            postures_cut += cut_here as usize;
            postures_anew += anew_here as usize;
        }
        eprintln!("{cuts} leaps of a passage with the walls standing, under {postures_cut} of {} postures, the furthest {furthest:.3} cm2: the whole moved {most_moved:.2e} cm2 at most. {shuttings} shuttings, the whole moving {most_shut:.3} cm2 at most. {laid_anew} leaps where the walls' own profiles leapt, under {postures_anew} postures, the furthest {furthest_anew:.3} cm2. The tongue's sides moved a cutting plane {planes_moved:.5} at most", shapes.len());
        assert!(planes_moved <= PLANES_STAND, "the tongue's sides moved a cutting plane by {planes_moved}");
        assert!(cuts > 0, "a rule was to cut a passage somewhere as the tongue's sides rose with the walls standing, and none leapt by {LEAP_CM2} cm2");
    }

    /**
        The air under the tongue's tip is still between the walls (research/VOCALWIND_DEEPER_MODELS.md, 7, *What lies
        under the tongue's tip*). VocalTractLab ends the tongue in a blunt tip over an undercut: a face a few
        millimetres high, an underside running back and down from its foot, a wall from there to the mouth's floor.
        A cutting plane that meets the tip's end has the tip's top for the tongue's, and gives up all the air under
        the tip at once: over 2 cm2 of a section's passage, the tongue's surface standing still. The whole keeps that
        air (`tongue_stacks`, `cut_passage_over`). Under each of JD2's stored postures, the geometry mended as every
        voice that sounds has it, the tongue's sides alone are taken through their range as in
        `what_a_contact_cuts_off_is_still_between_the_walls`, and each leap of a section's passage is narrowed to a
        200,000th of the range. Where no point of the tongue's surface moves a hundredth of a millimetre across a
        leap, no wall has moved, and the whole moves by under a twentieth of a square centimetre across it, a leap
        of the tip's size or any (measured, 0.016 cm2 at the most, and 0.014 across the leaps of over a square
        centimetre; before the whole kept the air under the tip, 2.31). Beside the tongue's own cut the whole takes
        the level at which the cutting line passes the plane of the wall under the tip -- behind it is the tongue's
        body, before it air under the tip (`Tip`): held out to the walls at the tip's height, as VocalTractLab holds
        the outermost cut, it passed from the tip's end to the wall under it at once (0.45 cm2). What still leaps is a
        rib's width stepping a profile's sample, the surface moving with it (research/RESEARCH_BACKLOG.md,
        *VocalTractLab lays the tongue's edges by leaps*).

        The steps of the tongue's sides across their range and how often a step with a leap in it is halved, as
        in the test above; a passage's leap, and one of the tip's size (cm2); how far a point of the tongue's
        surface may move across a leap and the surface be said to stand (cm: thirty times what the sides' own
        motion in the last of the halvings moves one); the most the whole may move across a leap of the tip's
        size with the surface standing, and across any (cm2). */
    /*
        (each section's passage and its whole, the tongue's surface, and in how many of its cuts the passage is nowhere a millimetre
        high, with the tongue's sides at a share of their range; one more or fewer of those is a passage's shutting altogether,
        and the whole goes with it, as in `walls_that_barely_move_barely_move_the_whole`)

        (the section whose passage changed most in this step) */
    #[test]
    fn the_air_under_the_tongues_tip_is_still_between_the_walls() {
        use crate::v24::tract::{NUM_PARAMS, PROFILE_GAP_CM, PROFILE_LENGTH, TONGUE, TS1, TS2, TS3};
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        const STEPS: usize = 48;
        const HALVINGS: usize = 12;
        const LEAP_CM2: f64 = 0.05;
        const TIP_LEAP_CM2: f64 = 1.0;
        const SURFACE_STANDS_CM: f64 = 1e-3;
        const TIP_MOVES_CM2: f64 = 0.05;
        const EDGE_MOVES_CM2: f64 = 0.05;
        let mut tract = speaker.tract.clone();
        tract.mended = true;
        let shapes = tract.shapes.clone();
        let lay = |tract: &mut VocalTract, params: &[f64; NUM_PARAMS], share: f64| -> (Vec<f64>, Vec<f64>, Vec<crate::geometry::P3>, Vec<usize>) {
            let mut params = params.to_vec();
            for side in [TS1, TS2, TS3] {
                params[side] = tract.param[side].min + share * (tract.param[side].max - tract.param[side].min);
            }
            tract.calculate(&params);
            let tube = tract.tube();
            let whole = tube.area_cm2.iter().zip(&tube.cut_off_cm2).map(|(a, c)| a + c).collect();
            let shut_in = |s: &crate::v24::tract::TubeSection| tract.cuts.iter().filter(|cut| cut.pressed > 0.0 && (s.pos..s.pos + s.length).contains(&cut.pos)).count();
            (tube.area_cm2.to_vec(), whole, tract.surface[TONGUE].coord.clone(), tract.tube_section.iter().map(shut_in).collect())
        };
        let (mut tips, mut tip_moved, mut tip_leap) = (0, 0.0f64, 0.0f64);
        let (mut standing, mut standing_moved) = (0, 0.0f64);
        let (mut laid, mut laid_moved, mut shut) = (0, 0.0f64, 0);
        for (name, params) in &shapes {
            let mut was = lay(&mut tract, params, 0.0);
            for step in 1..=STEPS {
                let now = lay(&mut tract, params, step as f64 / STEPS as f64);
                let (mut i, mut most) = (0, 0.0f64);
                for k in 0..now.0.len() {
                    if (now.0[k] - was.0[k]).abs() > most {
                        (i, most) = (k, (now.0[k] - was.0[k]).abs());
                    }
                }
                if most > LEAP_CM2 {
                    let (mut a, mut b) = ((step - 1) as f64 / STEPS as f64, step as f64 / STEPS as f64);
                    let (mut at_a, mut at_b) = (was.clone(), now.clone());
                    for _ in 0..HALVINGS {
                        let mid = 0.5 * (a + b);
                        let at_mid = lay(&mut tract, params, mid);
                        if (at_mid.0[i] - at_a.0[i]).abs() >= (at_b.0[i] - at_mid.0[i]).abs() {
                            (b, at_b) = (mid, at_mid);
                        } else {
                            (a, at_a) = (mid, at_mid);
                        }
                    }
                    let (leap, moved) = ((at_b.0[i] - at_a.0[i]).abs(), (at_b.1[i] - at_a.1[i]).abs());
                    let surface = at_a.2.iter().zip(&at_b.2).map(|(p, q)| (*p - *q).magnitude()).fold(0.0f64, f64::max);
                    if at_a.3[i] != at_b.3[i] && leap <= TIP_LEAP_CM2 {
                        shut += 1;
                        assert!(moved <= PROFILE_LENGTH * PROFILE_GAP_CM, "{name}, the tongue's sides at {a} of their range, section {i}: a passage shutting took {moved} cm2 of the whole with it");
                    } else if leap > LEAP_CM2 && surface <= SURFACE_STANDS_CM {
                        standing += 1;
                        standing_moved = standing_moved.max(moved);
                        assert!(moved <= EDGE_MOVES_CM2, "{name}, the tongue's sides at {a} of their range, section {i}: the passage leapt {leap} cm2 with the tongue's surface standing (it moved {surface:e} cm), and the whole moved {moved} cm2");
                        if leap > TIP_LEAP_CM2 {
                            tips += 1;
                            tip_moved = tip_moved.max(moved);
                            tip_leap = tip_leap.max(leap);
                            assert!(moved <= TIP_MOVES_CM2, "{name}, the tongue's sides at {a} of their range, section {i}: the passage leapt {leap} cm2 with the tongue's surface standing, and the whole moved {moved} cm2");
                        }
                    } else if leap > LEAP_CM2 {
                        laid += 1;
                        laid_moved = laid_moved.max(moved);
                    }
                }
                was = now;
            }
        }
        eprintln!("{shut} times a passage shut or opened altogether");
        eprintln!("{standing} leaps of a passage with the tongue's surface standing: the whole moved {standing_moved:.3} cm2 at the most; {tips} of them of over {TIP_LEAP_CM2} cm2, the furthest {tip_leap:.3}, the whole moving {tip_moved:.3} at the most. {laid} leaps with the surface itself leaping (a rib's width stepped a sample): the whole moved {laid_moved:.3} cm2 at the most");
        assert!(tips > 0, "the tongue's tip was to meet a cutting plane somewhere as its sides moved, and no passage leapt by {TIP_LEAP_CM2} cm2 with its surface standing");
    }
}

/**
    What a reading asks of a span between two samples of a line: `Nothing` more; `Where` its edge lies, if it has one; or, the
    middle of the span this is half of having lain on the line between its ends, `Whether` this one's does too. */
#[derive(Clone, Copy, PartialEq)]
enum Asks {
    Nothing,
    Where,
    Whether,
}

impl Asks {
    /// What is asked of a span's halves, its middle so far `off` the line between its ends, half of what they differ by its `rise` (both in tolerances).
    fn of_halves(self, (off, rise): (f64, f64)) -> Asks {
        match self {
            Asks::Nothing => Asks::Nothing,
            _ if off >= HALF => Asks::Where,
            Asks::Where if rise >= HALF => Asks::Whether,
            _ => Asks::Nothing,
        }
    }
}

/**
    What lies between two neighbouring samples of a line where they are not joined by a straight one: the span halved
    until each piece's middle lies on the line between its ends, or its step is found to 2^-`halvings` of the span: how
    far off it lies, and half of what its ends differ by, is `bent`, in tolerances. The middle is read however near the two
    stand to one another: a line can rise between them and fall back in a step. Where the ends differ, the middle of a
    passage and a shut place can lie half way between them by chance, and the step past it: such a span is a slope once
    its halves' middles lie on their own lines too (`Asks`).

    Two things may be read at once, and each has the readings its own edges asked for (`asks`: what it still asks), told
    beside each: read by the other's too, it would be measured anew as the other's edge came or went. */
fn edges<S: Copy>(a: &S, b: &S, halvings: usize, middle: &mut dyn FnMut(&S, &S) -> S, bent: &dyn Fn(&S, &S, &S) -> [(f64, f64); PAIR], asks: [Asks; PAIR], found: &mut Vec<(S, [bool; PAIR])>) {
    if halvings == 0 {
        return;
    }
    let m = middle(a, b);
    let bent_here = bent(a, &m, b);
    let asks = [0, 1].map(|k| asks[k].of_halves(bent_here[k]));
    if asks == [Asks::Nothing; PAIR] {
        return;
    }
    edges(a, &m, halvings - 1, middle, bent, asks, found);
    found.push((m, asks.map(|asks| asks != Asks::Nothing)));
    edges(&m, b, halvings - 1, middle, bent, asks, found);
}

/**
    What a span between two places along the tract's line has of the cuts there, linear between them: its passage's
    area and perimeter, its walls' and theirs without the air under the tongue's top. Each area is the one whose jet
    has the mean dynamic pressure of a flow's along the span (1/A^2 averaged), so near the narrowest, as
    VocalTractLab's least is, but a step in it that slides into the span comes into it by as much as it has slid;
    the perimeter, where the passage's own weight lies. */
fn span_means(cuts: &[CrossSection], left: f64, right: f64) -> (f64, f64, f64, f64) {
    let (area, circ) = span_mean(cuts, 0, |c| c.area, left, right);
    let (whole, _) = span_mean(cuts, 1, |c| c.whole, left, right);
    let (walls, _) = span_mean(cuts, 1, |c| c.whole - c.under, left, right);
    let whole = whole.max(area);
    (area, circ, whole, walls.min(whole))
}

/// How far shut a span between two places along the tract's line is (cm^2): as far as its most firmly shut place, a passage open or shut linear between its cuts.
fn most_pressed(cuts: &[CrossSection], left: f64, right: f64) -> f64 {
    let opened = |c: &CrossSection| if c.parted > 0.0 { c.parted } else { -c.pressed };
    let from = cuts.partition_point(|c| c.pos <= left).max(1) - 1;
    let mut most = 0.0f64;
    for pair in cuts[from..].windows(PAIR).take_while(|pair| pair[0].pos < right) {
        let [p, q] = [&pair[0], &pair[1]];
        let (span, ends) = (q.pos - p.pos, [p.pos.max(left), q.pos.min(right)]);
        if span > 0.0 && ends[1] > ends[0] {
            most = ends.iter().fold(most, |most, x| most.max(-(opened(p) + (x - p.pos) / span * (opened(q) - opened(p)))));
        }
    }
    most
}

/// What a span between two places along the tract's line has its walls of: the mean of its planes', linear between them.
fn tissue_of(planes: &[CrossSection], left: f64, right: f64) -> Tissue {
    let (mut sum, mut covered) = (Tissue::default(), 0.0);
    let from = planes.partition_point(|c| c.pos <= left).max(1) - 1;
    for pair in planes[from..].windows(PAIR).take_while(|pair| pair[0].pos < right) {
        let [p, q] = [pair[0], pair[1]];
        let (a, b, span) = (p.pos.max(left), q.pos.min(right), q.pos - p.pos);
        if b > a && span > 0.0 {
            let (across, middle) = (b - a, (HALF * (a + b) - p.pos) / span);
            sum.tongue += across * (p.tissue.tongue + middle * (q.tissue.tongue - p.tissue.tongue));
            sum.bone += across * (p.tissue.bone + middle * (q.tissue.bone - p.tissue.bone));
            covered += across;
        }
    }
    if covered > 0.0 { Tissue { tongue: sum.tongue / covered, bone: sum.bone / covered } } else { sum }
}

/// The walls' outline between two of a cut's samples, by what it is of: `of` says of the piece after each how much of the upper wall is bone, whether the lower is the tongue, and how much of it is bone where it is not.
fn outline(upper: &Profile, lower: &Profile, pieces: std::ops::Range<usize>, of: impl Fn(usize) -> (f64, bool, f64)) -> tissue::Outline {
    let mut sum = tissue::Outline::default();
    for i in pieces {
        if [upper[i], upper[i + 1], lower[i], lower[i + 1]].contains(&INVALID_PROFILE_SAMPLE) {
            continue;
        }
        let long = |wall: &Profile| PROFILE_SAMPLE_LENGTH.hypot(wall[i + 1] - wall[i]);
        let (above, below, (upper_bone, tongue, lower_bone)) = (long(upper), long(lower), of(i));
        sum.round += above + below;
        sum.bone += above * upper_bone + if tongue { 0.0 } else { below * lower_bone };
        sum.tongue += if tongue { below } else { 0.0 };
    }
    sum
}

/// `span_means`' of one area, over the cuts read for the first or the second of `CrossSection::read_for`; and the perimeter where its own weight lies.
fn span_mean(cuts: &[CrossSection], read_for: usize, of: impl Fn(&CrossSection) -> f64, left: f64, right: f64) -> (f64, f64) {
    let least = crate::v24::tube::MIN_AREA_CM2;
    let (mut inverse, mut most, mut round, mut covered) = (0.0, 0.0f64, 0.0, 0.0);
    let before = cuts.partition_point(|c| c.pos <= left).max(1);
    let from = cuts[..before].iter().rposition(|c| c.read_for[read_for]).unwrap_or(0);
    let mut p = &cuts[from];
    for q in cuts[from + 1..].iter().filter(|c| c.read_for[read_for]) {
        if p.pos >= right {
            break;
        }
        let (a, b) = (p.pos.max(left), q.pos.min(right));
        let span = q.pos - p.pos;
        if b > a && span > 0.0 {
            let ends = |x: f64, y: f64| [a, b].map(|at| x + (y - x) * (at - p.pos) / span);
            let [u, v] = ends(of(p), of(q));
            let here = (b - a) / (u.max(least) * v.max(least));
            most = most.max(u).max(v);
            inverse += here;
            let [c, d] = ends(p.circ, q.circ);
            round += here * HALF * (c + d);
            covered += b - a;
        }
        p = q;
    }
    if covered == 0.0 {
        return (0.0, 0.0);
    }
    (if most > 0.0 { (covered / inverse).sqrt() } else { 0.0 }, round / inverse)
}
