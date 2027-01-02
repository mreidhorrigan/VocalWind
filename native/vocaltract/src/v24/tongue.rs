/*
    The tongue (VocalTract.cpp calcTongue and what it calls): its midsagittal contour from the root's Bezier curve, the
    body's ellipse, the blade's Bezier curve and the tip's circle; its parameters held inside the hull; its ribs normal to
    the contour, their sides raised by TS1-3, each rib widened until it meets the hull's cross-profile there. Each
    expression in the C++'s order. */
use crate::geometry::{circle_tangent, ellipse_tangent, p2, p3, P2};
use crate::splines::{BezierCurve3D, Curve3, LineStrip2D};
use crate::v24::tract::*;
use musebots_registry::arithmetic::{HALF, PAIR, QUADRUPLE};
use std::f64::consts::PI;

// (2.4's tongue's constants, acoustics/tract.json "tongue" and "tongue24".)
include!(concat!(env!("OUT_DIR"), "/tract-v24-tongue.rs"));

/**
    `x` held at or over `least` as flesh is: from `within` over it on, `x` itself; from `within` under it on, `least`; and
    between the two the parabola that meets both without a corner, a quarter of `within` over the limit where `x` is on
    it. Within nothing, the greater of the two. */
pub(crate) fn at_least(x: f64, least: f64, within: f64) -> f64 {
    let over = x - least;
    if over >= within {
        x
    } else if over <= -within {
        least
    } else {
        least + (over + within) * (over + within) / (4.0 * within)
    }
}

/// `x` held at or under `most` in the same way.
pub(crate) fn at_most(x: f64, most: f64, within: f64) -> f64 {
    -at_least(-x, -most, within)
}

impl VocalTract {
    /** Root the body would ask for, before the tongue's contact limits.
    The offline reader can move one axis independently of the other. */
    pub(super) fn root_request(&self) -> (f64, f64) {
        let rule = self.anatomy.tongue_root_rule;
        let as_set = (self.param[TRX].x, self.param[TRY].x);
        if rule <= 0.0 { return as_set }
        let hyoid = self.surface[LOWER_COVER].get(NUM_LARYNX_RIBS - 1, NUM_LOWER_COVER_POINTS - 1);
        let c = p2(self.param[TCX].limited_x, self.param[TCY].limited_x);
        let distance = (c - hyoid.to_p2()).magnitude();
        let trx = self.anatomy.tongue_root_trx_slope * distance + self.anatomy.tongue_root_trx_intercept;
        let try_ = self.anatomy.tongue_root_try_slope * self.param[TCX].x + self.anatomy.tongue_root_try_intercept;
        if rule >= 1.0 { return (trx, try_) }
        (rule * trx + (1.0 - rule) * as_set.0, rule * try_ + (1.0 - rule) * as_set.1)
    }

    /** The tongue's root let go of 2.4's rule (`Anatomy::tongue_root_rule`), which is a fit of its place to its body's in the vowels of the speaker scanned and
    ties no person's: every shape has it where the rule laid it, to stand there by itself. */
    pub fn free_root(&mut self) {
        if self.anatomy.tongue_root_rule <= 0.0 { return }
        let mut shapes = std::mem::take(&mut self.shapes);
        for (_, shape) in shapes.iter_mut() {
            self.calculate(shape);
            for (p, &x) in self.param.iter_mut().zip(shape.iter()) {
                (p.x, p.limited_x) = (x, x);
            }
            (shape[TRX], shape[TRY]) = self.root_request();
            for k in [TRX, TRY] {
                let p = &mut self.param[k];
                (p.min, p.max) = (p.min.min(shape[k]), p.max.max(shape[k]));
            }
        }
        self.shapes = shapes;
        self.anatomy.tongue_root_rule = 0.0;
    }

    // (2.4: down to half a centimetre, at half 2.3's rate.)
    pub fn tongue_side_param_to_elevation_cm(v: f64) -> f64 {
        if v >= 0.0 {
            const MAX_ELEVATION_CM: f64 = TONGUE_SIDE_RAISED[0];
            let e = MAX_ELEVATION_CM * (v / TONGUE_SIDE_RAISED[1]);
            if e > MAX_ELEVATION_CM {
                MAX_ELEVATION_CM
            } else {
                e
            }
        } else {
            const MIN_ELEVATION_CM: f64 = TONGUE_SIDE_LOWERED[0];
            let e = MIN_ELEVATION_CM * (v / TONGUE_SIDE_LOWERED[1]);
            if e < MIN_ELEVATION_CM {
                MIN_ELEVATION_CM
            } else {
                e
            }
        }
    }

    /// The front of the upper incisors' edge, at the middle of the mouth.
    pub(crate) fn upper_edge(&self) -> P2 {
        self.surface[UPPER_TEETH].get(NUM_TEETH_RIBS - 1, 2).to_p2()
    }

    /// The parameter at which a braced side keeps a channel of `area_cm2` open (`side_channel_cm2`), none where it keeps none so wide.
    pub fn braced_side(area_cm2: f64) -> Option<f64> {
        let [from, over, most] = TONGUE_SIDE_BRACED;
        (area_cm2 <= most).then_some(from + over * area_cm2 / most)
    }

    /// Whether a side of this parameter is let down, a channel beside the tongue.
    pub fn side_lowered(v: f64) -> bool {
        v < TONGUE_SIDE_CHANNEL[0]
    }

    /// What the tongue's sides leave open beside it, let down as far as they go (cm2): a body's own, else 2.4's.
    fn beside_cm2(&self) -> f64 {
        self.anatomy.beside_tongue_cm2.unwrap_or(TONGUE_SIDE_CHANNEL[2])
    }

    /// The parameter of a tongue's side let down to keep a passage of `area_cm2` open beside it; none for one wider than it can (`side_channel_cm2`).
    pub fn lowered_side(&self, area_cm2: f64) -> Option<f64> {
        let [from, over, _] = TONGUE_SIDE_CHANNEL;
        let most = self.beside_cm2();
        (area_cm2 <= most).then_some(from + over * area_cm2 / most)
    }

    /// A side's height (cm): mended, it comes to its highest and its lowest as flesh does, without a corner.
    pub fn side_elevation_cm(&self, v: f64) -> f64 {
        if !self.mended {
            return Self::tongue_side_param_to_elevation_cm(v);
        }
        let free = TONGUE_SIDE_RAISED[0] * (v / TONGUE_SIDE_RAISED[1]);
        at_least(at_most(free, TONGUE_SIDE_RAISED[0], SIDES_YIELD_CM), TONGUE_SIDE_LOWERED[0], SIDES_YIELD_CM)
    }

    /// How far a side of this parameter is braced: from a flat one, 0, to one that keeps a channel open, 1.
    pub fn side_braced(v: f64) -> f64 {
        (v / TONGUE_SIDE_BRACED[0]).clamp(0.0, 1.0)
    }

    /// The minimum area a tongue side's bracing keeps open (fricatives' and laterals' channels).
    // (2.4: from -0.2, to 0.2 cm^2; 2.3 from -0.05, to 0.25. Its tongueSideParamToMinArea_cm2.)
    pub fn side_channel_cm2(&self, v: f64) -> f64 {
        if v > TONGUE_SIDE_BRACED[0] {
            const MAX_AREA_CM2: f64 = TONGUE_SIDE_BRACED[2];
            let a = MAX_AREA_CM2 * (v - TONGUE_SIDE_BRACED[0]) / TONGUE_SIDE_BRACED[1];
            if a > MAX_AREA_CM2 {
                MAX_AREA_CM2
            } else {
                a
            }
        } else if v < TONGUE_SIDE_CHANNEL[0] {
            let most = self.beside_cm2();
            let a = most * (v - TONGUE_SIDE_CHANNEL[0]) / TONGUE_SIDE_CHANNEL[1];
            if a > most {
                most
            } else {
                a
            }
        } else {
            0.0
        }
    }

    /// What the tongue's two sides, as each is set (TS1 to TS3), keep open together (cm2): half of what two of each would.
    pub(crate) fn sides_channel_cm2(&self, of: usize) -> f64 {
        self.sides(of).map(|v| HALF * self.side_channel_cm2(v)).into_iter().sum()
    }

    /// The left side's setting and the right's, of TS1 to TS3.
    fn sides(&self, of: usize) -> [f64; PAIR] {
        let (middle, apart) = (self.param[of].x, self.one_sided[1 + of - TS1]);
        [middle + apart, middle - apart]
    }

    /** How far to its right (cm) the tongue's middle stands at a rib: a tongue is bent to a side by the fibres along that side drawing
    together, evenly along it, so that it leaves its line as the square of the way from its root, and what lies under its tip goes with that. */
    fn stands_aside_cm(&self, rib: usize) -> f64 {
        let last = NUM_DYNAMIC_TONGUE_RIBS - 1;
        self.one_sided[0] * (rib.min(last) as f64 / last as f64).powi(2)
    }

    /*
        (2.4's rule where it is on; where a blend has it partly, the root as set and as ruled, mixed.)

        The root's Bezier curve.

        (A root partly ruled is put back as set once used, so the next calculation mixes from the same values.)

        The blade's Bezier curve.

        The whole midsagittal contour.

        (2.4 no longer holds the midsagittal points inside the hull here.)

        (2.4: each rib's normal by its sector about the tongue body's centre -- backward below it, radial in the
        quarter behind and above it, upward in front -- where 2.3 took the curve's own normals, blended at the ends
        and turned so that neighbours did not cross.)

        The lower boundary with the mouth floor.

        The rib that ends the dynamic ribs.

        The three most anterior ribs: the third last at 45 degrees.

        (2.4: the tongue tonsil at its root, as long and as high as the speaker's anatomy says, along the ribs'
        midline; 2.3's was a bulge over eight ribs, half a centimetre high, the same for every speaker.) */
    pub(crate) fn calc_tongue(&mut self) {
        const EPSILON: f64 = 0.000001;
        let hyoid = self.surface[LOWER_COVER].get(NUM_LARYNX_RIBS - 1, NUM_LOWER_COVER_POINTS - 1);
        let rule = self.anatomy.tongue_root_rule;
        let as_set = (self.param[TRX].x, self.param[TRY].x);
        if rule > 0.0 {
            (self.param[TRX].x, self.param[TRY].x) = self.root_request();
        }
        self.restrict_tongue_params();
        let c0 = p2(self.param[TCX].limited_x, self.param[TCY].limited_x);
        let c1 = p2(self.param[TTX].limited_x, self.param[TTY].limited_x);
        let (r0x, r0y) = (self.anatomy.tongue_center_radius_x_cm, self.anatomy.tongue_center_radius_y_cm);
        let r1 = self.anatomy.tongue_tip_radius_cm;
        let weight = [1.0, 2.0, 1.0];
        let mut alpha = [0.0; 4];
        let mut q = [hyoid, p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 0.0)];
        alpha[0] = ellipse_tangent(q[0].to_p2(), c0, r0x, r0y, true);
        q[2] = p3(c0.x + r0x * alpha[0].cos(), c0.y + r0y * alpha[0].sin(), 0.0);
        q[1].x = self.param[TRX].x;
        q[1].y = self.param[TRY].x;
        if rule > 0.0 && rule < 1.0 {
            self.param[TRX].x = as_set.0;
            self.param[TRY].x = as_set.1;
        }
        alpha[0] = ellipse_tangent(q[1].to_p2(), c0, r0x, r0y, true);
        q[2] = p3(c0.x + r0x * alpha[0].cos(), c0.y + r0y * alpha[0].sin(), 0.0);
        let mut root_curve = BezierCurve3D::new();
        root_curve.set_points(&q, Some(&weight));
        q[1] = p3(self.param[TBX].x, self.param[TBY].x, 0.0);
        alpha[1] = ellipse_tangent(q[1].to_p2(), c0, r0x, r0y, false);
        if alpha[1] > alpha[0] && alpha[1] - alpha[0] < 0.25 * PI {
            alpha[1] = alpha[0];
        }
        q[0] = p3(c0.x + r0x * alpha[1].cos(), c0.y + r0y * alpha[1].sin(), 0.0);
        alpha[2] = circle_tangent(q[1].to_p2(), c1, r1, true);
        q[2] = p3(c1.x + r1 * alpha[2].cos(), c1.y + r1 * alpha[2].sin(), 0.0);
        let mut blade_curve = BezierCurve3D::new();
        blade_curve.set_points(&q, Some(&weight));
        let mut target: Vec<P2> = Vec::with_capacity(104);
        let mut side_index = [0usize; 5];
        for i in 0..32 {
            target.push(root_curve.point(i as f64 / 32.0).to_p2());
        }
        side_index[1] = target.len() - 8;
        if alpha[0] < 0.0 {
            alpha[0] += 2.0 * PI;
        }
        let mut delta = alpha[1] - alpha[0];
        if delta > -EPSILON {
            delta = -EPSILON;
        }
        for i in 0..32 {
            let angle = alpha[0] + delta * i as f64 / 32.0;
            target.push(p2(c0.x + r0x * angle.cos(), c0.y + r0y * angle.sin()));
        }
        side_index[2] = target.len() - 8;
        for i in 0..32 {
            target.push(blade_curve.point(i as f64 / 32.0).to_p2());
        }
        side_index[3] = target.len() - 1;
        alpha[3] = 0.0;
        if alpha[2] < 0.0 {
            alpha[2] += 2.0 * PI;
        }
        let mut delta = alpha[3] - alpha[2];
        if delta > -EPSILON {
            delta = -EPSILON;
        }
        for i in 0..8 {
            let angle = alpha[2] + delta * i as f64 / 7.0;
            target.push(p2(c1.x + r1 * angle.cos(), c1.y + r1 * angle.sin()));
        }
        side_index[4] = target.len() - 1;
        let target_curve = LineStrip2D::from_points(&target);
        let settings = [TS1, TS2, TS3].map(|k| self.sides(k));
        let [left_side_height, right_side_height] = std::array::from_fn(|side| {
            let [back, middle, front] = settings.map(|of| self.side_elevation_cm(of[side]));
            let elevation = [1.0, back, middle, front, if front > 0.0 { 0.0 } else { front }];
            let along: Vec<P2> = side_index.iter().zip(elevation).map(|(&at, height)| p2(target_curve.curve_param(at as i32), height)).collect();
            LineStrip2D::from_points(&along)
        });
        let rib = &mut self.tongue_rib;
        for i in 0..NUM_DYNAMIC_TONGUE_RIBS {
            let t = i as f64 / (NUM_DYNAMIC_TONGUE_RIBS - 1) as f64;
            rib[i].point = target_curve.point(t);
            rib[i].left_side_height = left_side_height.function_value(t);
            rib[i].right_side_height = right_side_height.function_value(t);
        }
        const FILTER_COEFF: f64 = 0.5;
        for i in 1..NUM_DYNAMIC_TONGUE_RIBS {
            rib[i].left_side_height += FILTER_COEFF * (rib[i - 1].left_side_height - rib[i].left_side_height);
            rib[i].right_side_height += FILTER_COEFF * (rib[i - 1].right_side_height - rib[i].right_side_height);
        }
        let mut sector = 0;
        for r in rib.iter_mut().take(NUM_DYNAMIC_TONGUE_RIBS) {
            if sector == 0 && r.point.y > c0.y {
                sector = 1;
            }
            if sector == 1 && r.point.x > c0.x {
                sector = 2;
            }
            r.normal = match sector {
                0 => p2(-1.0, 0.0),
                1 => {
                    let mut n = r.point - c0;
                    n.normalize();
                    n
                }
                _ => p2(0.0, 1.0),
            };
        }
        let mut lower: Vec<P2> = Vec::new();
        let mut c = self.surface[LOWER_COVER].get(NUM_LARYNX_RIBS + NUM_THROAT_RIBS, NUM_LOWER_COVER_POINTS - 1).to_p2();
        c.y += 0.5;
        lower.push(c);
        match self.lower_outline.closest_intersection(c, p2(1.0, 0.0)) {
            Some((_, inter)) => lower.push(inter),
            None => lower.push(c),
        }
        let min_y = lower[1].y;
        for i in NUM_LARYNX_RIBS + NUM_THROAT_RIBS..NUM_LOWER_COVER_RIBS {
            let c = self.surface[LOWER_COVER].get(i, NUM_LOWER_COVER_POINTS - 1).to_p2();
            if c.y > min_y {
                lower.push(c);
            }
        }
        for i in 0..3 {
            lower.push(self.surface[LOWER_TEETH].get(NUM_TEETH_RIBS - 1, i).to_p2());
        }
        let mut lower_boundary = LineStrip2D::from_points(&lower);
        let mut c = lower_boundary.point((lower_boundary.num_points() - 1) as f64);
        c.x += 10.0;
        lower_boundary.add_point(c);
        let tip_radius = self.anatomy.tongue_tip_radius_cm;
        let tty = self.param[TTY].limited_x;
        let rib = &mut self.tongue_rib;
        let i = NUM_DYNAMIC_TONGUE_RIBS - 1;
        let t = if rib[i].left_side_height < rib[i].right_side_height { rib[i].left_side_height } else { rib[i].right_side_height };
        let mut final_point = rib[i].point + rib[i].normal * t;
        if tty - tip_radius < final_point.y {
            final_point.y = tty - tip_radius;
        }
        let i = NUM_DYNAMIC_TONGUE_RIBS;
        rib[i].normal = p2(0.0, 1.0);
        rib[i].left_side_height = 0.0;
        rib[i].right_side_height = 0.0;
        rib[i].point = final_point;
        let up = p2(0.0, 1.0);
        for i in NUM_TONGUE_RIBS / 2..=NUM_DYNAMIC_TONGUE_RIBS {
            if let Some((t, inter)) = lower_boundary.closest_intersection(rib[i].point, up) {
                if t > 0.0 {
                    rib[i].point = inter;
                }
            }
            if let Some((t, _)) = lower_boundary.closest_intersection(rib[i].point, rib[i].normal) {
                if rib[i].left_side_height < t {
                    rib[i].left_side_height = t;
                }
                if rib[i].right_side_height < t {
                    rib[i].right_side_height = t;
                }
            }
        }
        let c = rib[NUM_TONGUE_RIBS - 4].point;
        let mut d = c;
        d.x -= 2.0 * tip_radius;
        d.y -= 2.0 * tip_radius;
        if let Some((t, inter)) = lower_boundary.closest_intersection(c, d - c) {
            if t < 1.0 {
                d = inter;
            }
        }
        let i = NUM_TONGUE_RIBS - 3;
        rib[i].point = d;
        rib[i].normal = p2(0.0, 1.0);
        rib[i].left_side_height = 0.0;
        rib[i].right_side_height = 0.0;
        let c = rib[NUM_TONGUE_RIBS - 3].point;
        rib[NUM_TONGUE_RIBS - 2].point = match lower_boundary.closest_intersection(c, p2(0.0, -1.0)) {
            Some((_, inter)) => inter,
            None => c,
        };
        let floor = lower_boundary.control_point(1);
        rib[NUM_TONGUE_RIBS - 1].point = if rib[NUM_TONGUE_RIBS - 2].point.x < floor.x { floor } else { rib[NUM_TONGUE_RIBS - 2].point };
        for i in [NUM_TONGUE_RIBS - 2, NUM_TONGUE_RIBS - 1] {
            rib[i].normal = p2(0.0, 1.0);
            rib[i].left_side_height = 0.0;
            rib[i].right_side_height = 0.0;
        }
        self.calc_tongue_ribs();
        if self.anatomy.tongue_tonsil_length_cm < EPSILON {
            self.anatomy.tongue_tonsil_length_cm = EPSILON;
        }
        let (length, height) = (self.anatomy.tongue_tonsil_length_cm, self.anatomy.tongue_tonsil_height_cm);
        let s = &mut self.surface[TONGUE];
        let np = s.num_rib_points;
        let centre = np / 2;
        let mut rib_pos = [0.0; NUM_TONGUE_RIBS];
        let mut last_relevant = 0;
        for i in 1..NUM_TONGUE_RIBS {
            let (q1, q2) = (s.get(i - 1, centre), s.get(i, centre));
            let (dx, dy) = (q2.x - q1.x, q2.y - q1.y);
            rib_pos[i] = rib_pos[i - 1] + (dx * dx + dy * dy).sqrt();
            if rib_pos[i] > length {
                last_relevant = i - 1;
                break;
            }
        }
        for i in 0..=last_relevant {
            let n = self.tongue_rib[i].normal;
            for k in 0..np {
                let b = height * (0.5 - 0.5 * (2.0 * PI * rib_pos[i] / length).cos()) * (0.5 - 0.5 * (2.0 * PI * k as f64 / (np - 1) as f64).cos());
                let mut p = s.get(i, k);
                p.x += n.x * b;
                p.y += n.y * b;
                s.set(i, k, p);
            }
        }
    }

    /*
        (The tongue's circles may reach 3 mm beyond the hull.)

        The upper border: the pharynx's back, the palate, the incisors and a vertical line through them; or, for a tongue
        that goes between the teeth (`Anatomy::on_teeth_cm2`), on forward from their edge.

        (2.4: the lower teeth's first two points, then the upper gums' front at least a millimetre beyond them; or on forward
        from the lower teeth's edge.)

        (Against the lower border the anchor is far above, so they retract upward.)

        (The point on the body's lower left where its tangent has slope -1: Birkholz's dissertation, p. 30.) */
    pub(super) fn restrict_tongue_params(&mut self) {
        const EPSILON: f64 = 0.000001;
        const DELTA: f64 = 0.3;
        let tip_radius = self.anatomy.tongue_tip_radius_cm;
        let (orig_ttx, orig_tty, orig_tcx, orig_tcy) = (self.param[TTX].x, self.param[TTY].x, self.param[TCX].x, self.param[TCY].x);
        for i in [TCX, TCY, TTX, TTY] {
            self.restrict_param(i);
        }
        let uc = &self.surface[UPPER_COVER];
        let q0 = uc.get(NUM_UPPER_COVER_RIBS - NUM_PALATE_RIBS + 1, NUM_UPPER_COVER_POINTS - 1).to_p2();
        let q1 = uc.get(NUM_UPPER_COVER_RIBS - 1, NUM_UPPER_COVER_POINTS - 1).to_p2();
        let mut anchor = p2(q0.x, q1.y - (q1.x - q0.x));
        let mut up: Vec<P2> = (NUM_LARYNX_RIBS..NUM_UPPER_COVER_RIBS).map(|i| uc.get(i, NUM_UPPER_COVER_POINTS - 1).to_p2()).collect();
        for i in 0..2 {
            up.push(self.surface[UPPER_TEETH].get(NUM_TEETH_RIBS - 1, i).to_p2());
        }
        let edge = up.len() - 1;
        let p0 = up[edge];
        up.push(p2(p0.x, p0.y - BEYOND_THE_MOUTH_CM));
        for c in up.iter_mut() {
            let mut w = *c - anchor;
            *c += w.normalize() * DELTA;
            if c.x > p0.x {
                c.x = p0.x;
            }
        }
        let between_teeth = self.anatomy.on_teeth_cm2.is_some();
        if between_teeth {
            up[edge + 1] = p2(up[edge].x + BEYOND_THE_MOUTH_CM, up[edge].y);
        }
        let upper_border = LineStrip2D::from_points(&up);
        let lc = &self.surface[LOWER_COVER];
        let mut tt: Vec<P2> = vec![p2(0.0, 0.0)];
        tt.extend((NUM_LARYNX_RIBS - 1..NUM_LOWER_COVER_RIBS).map(|i| lc.get(i, NUM_LOWER_COVER_POINTS - 1).to_p2()));
        tt.extend((0..2).map(|i| self.surface[LOWER_TEETH].get(NUM_TEETH_RIBS - 1, i).to_p2()));
        let last = tt[tt.len() - 1];
        let mut gums = self.upper_gums_outer_edge[8].to_p2();
        if gums.x < last.x + GUMS_BEYOND_TEETH_CM {
            gums.x = last.x + GUMS_BEYOND_TEETH_CM;
        }
        tt.push(if between_teeth { p2(last.x + BEYOND_THE_MOUTH_CM, last.y) } else { gums });
        let mut c = tt[1];
        c.x -= 10.0;
        tt[0] = c;
        let lower_border_tt = LineStrip2D::from_points(&tt);
        let p0 = lc.get(NUM_LARYNX_RIBS - 1, NUM_LOWER_COVER_POINTS - 1).to_p2();
        let p2_ = lc.get(NUM_LOWER_COVER_RIBS - 1, NUM_LOWER_COVER_POINTS - 1).to_p2();
        let mut p1 = p2(p2_.x - 1.0, p0.y);
        if p1.x < p0.x {
            p1.x = p0.x;
        }
        let mut tb: Vec<P2> = vec![p2(0.0, 0.0), p0, p1, p2_];
        tb.extend((0..3).map(|i| self.surface[LOWER_TEETH].get(NUM_TEETH_RIBS - 1, i).to_p2()));
        let mut c = tb[1];
        c.x -= 10.0;
        tb[0] = c;
        let lower_border_tb = LineStrip2D::from_points(&tb);
        let (rx, ry) = (self.anatomy.tongue_center_radius_x_cm, self.anatomy.tongue_center_radius_y_cm);
        let w = if self.mended { TONGUE_YIELDS_CM } else { 0.0 };
        let p = &mut self.param;
        p[TTX].x = at_least(p[TTX].x, p[TCX].x + rx + tip_radius, w);
        let c = Self::limit_ellipse_pos(p2(p[TTX].x, p[TTY].x), tip_radius, tip_radius, &upper_border, anchor, w);
        p[TTX].x = c.x;
        p[TTY].x = c.y;
        p[TCX].x = at_most(p[TCX].x, p[TTX].x - rx - tip_radius, w);
        let c = Self::limit_ellipse_pos(p2(p[TCX].x, p[TCY].x), rx, ry, &upper_border, anchor, w);
        p[TCX].x = c.x;
        p[TCY].x = c.y;
        p[TTX].x = at_least(p[TTX].x, p[TCX].x + rx + tip_radius, w);
        anchor.y = 1000.0;
        let c = Self::limit_ellipse_pos(p2(p[TTX].x, p[TTY].x), tip_radius, tip_radius, &lower_border_tt, anchor, w);
        p[TTX].x = c.x;
        p[TTY].x = c.y;
        let c = Self::limit_ellipse_pos(p2(p[TCX].x, p[TCY].x), rx, ry, &lower_border_tb, anchor, w);
        p[TCX].x = c.x;
        p[TCY].x = c.y;
        self.restrict_param(TRX);
        self.restrict_param(TRY);
        let mut r = rx;
        if ry > r {
            r = ry;
        }
        let mut alpha_rad = ry.atan2(rx);
        if (-PI..=PI).contains(&alpha_rad) {
            alpha_rad += PI;
        }
        let p = &mut self.param;
        let c = p2(p[TCX].x + alpha_rad.cos() * (rx + EPSILON), p[TCY].x + alpha_rad.sin() * (ry + EPSILON));
        let h = self.surface[LOWER_COVER].get(NUM_LARYNX_RIBS - 1, NUM_LOWER_COVER_POINTS - 1).to_p2();
        p[TRY].x = at_least(p[TRY].x, h.y, w);
        p[TRY].x = at_most(p[TRY].x, p[TCY].x, w);
        p[TRX].x = at_most(p[TRX].x, c.x + c.y - p[TRY].x, w);
        let min_x = p[TCX].x - rx - (p[TCY].x - h.y);
        p[TRX].x = at_least(p[TRX].x, min_x, w);
        let max_x = at_least(p[TCX].x - r, h.x + 0.5, w);
        p[TRX].x = at_most(p[TRX].x, max_x, w);
        self.restrict_param(TBX);
        self.restrict_param(TBY);
        let p = &mut self.param;
        p[TBX].x = at_least(p[TBX].x, p[TCX].x, w);
        p[TBX].x = at_most(p[TBX].x, p[TTX].x, w);
        let mut r = rx;
        if ry > r {
            r = ry;
        }
        r += EPSILON;
        let c = p2(p[TCX].x, p[TCY].x + TONGUE_CIRCLE_CLEARANCE * r);
        p[TBY].x = at_most(p[TBY].x, c.y + p[TBX].x - c.x, w);
        p[TBY].x = at_least(p[TBY].x, c.y - (p[TBX].x - c.x), w);
        let r = tip_radius + EPSILON;
        let c = p2(p[TTX].x, p[TTY].x + TONGUE_CIRCLE_CLEARANCE * r);
        p[TBY].x = at_least(p[TBY].x, c.y + p[TBX].x - c.x, w);
        for i in [TS1, TS2, TS3] {
            self.restrict_param(i);
        }
        let p = &mut self.param;
        for i in [TCX, TCY, TTX, TTY, TBX, TBY, TRX, TRY, TS1, TS2, TS3] {
            p[i].limited_x = p[i].x;
        }
        p[TTX].x = orig_ttx;
        p[TTY].x = orig_tty;
        p[TCX].x = orig_tcx;
        p[TCY].x = orig_tcy;
    }

    /// An ellipse at c (radii rx, ry) moved toward the anchor a until it is inside the border, coming to rest on it `within` (cm; 0, at once).
    fn limit_ellipse_pos(c: P2, rx: f64, ry: f64, border: &LineStrip2D, a: P2, within: f64) -> P2 {
        const EPSILON: f64 = 0.000001;
        let n = border.num_points();
        let (rx2, ry2) = (rx * rx, ry * ry);
        let asked = (c - a).magnitude();
        let mut final_t = f64::INFINITY;
        let mut v = c - a;
        let v = v.normalize();
        for i in 0..n {
            let p0 = border.control_point(i as i32);
            let q = a - p0;
            let denominator = v.x * v.x * ry2 + v.y * v.y * rx2;
            if denominator.abs() > EPSILON {
                let p = 2.0 * (q.x * v.x * ry2 + q.y * v.y * rx2) / denominator;
                let qq = (q.x * q.x * ry2 + q.y * q.y * rx2 - rx2 * ry2) / denominator;
                let mut root = 0.25 * p * p - qq;
                if root >= 0.0 {
                    root = root.sqrt();
                    let t = -0.5 * p - root;
                    if t >= 0.0 && t < final_t {
                        final_t = t;
                    }
                }
            }
            if i < n - 1 {
                let p1 = border.control_point(i as i32 + 1);
                let w = p1 - p0;
                let alpha_rad = (-ry * w.x).atan2(rx * w.y);
                let u = p2(rx * alpha_rad.cos(), ry * alpha_rad.sin());
                let denominator = v.x * w.y - v.y * w.x;
                if denominator.abs() > EPSILON {
                    for q in [a - p0 + u, a - p0 - u] {
                        let s = (q.y * v.x - q.x * v.y) / denominator;
                        if (0.0..=1.0).contains(&s) {
                            let t = (q.y * w.x - q.x * w.y) / denominator;
                            if t >= 0.0 && t < final_t {
                                final_t = t;
                            }
                        }
                    }
                }
            }
        }
        a + v * at_most(asked, final_t, within)
    }

    /*
        (2.4: every rib's half-width the standard 1.75 cm and at least 0.75 cm; 2.3 scaled both by the palate's
        width and graded the least toward the root and the tip.)

        The first rib is the lower cover's hyoid rib, its points paired as 2.4 pairs them (two, two, three, two, two).

        The width smoothed forward and back, only ever narrowed (2.4: by half, where 2.3 by a quarter).

        (2.4: a point kept 0.2 mm under the upper profile, where 2.3 0.5 mm, and as far over the lower one but at the
        last rib.) */
    fn calc_tongue_ribs(&mut self) {
        const INVALID: f64 = INVALID_PROFILE_SAMPLE;
        const STANDARD_HALF_WIDTH: f64 = 1.75;
        let min_half_width_samples = (TONGUE_MIN_HALF_WIDTH_CM / PROFILE_SAMPLE_LENGTH) as usize;
        let one_sided = self.one_sided != [0.; QUADRUPLE];
        let stands: [f64; NUM_TONGUE_RIBS] = std::array::from_fn(|i| self.stands_aside_cm(i));
        for r in self.tongue_rib.iter_mut() {
            r.left = p2(-STANDARD_HALF_WIDTH, r.left_side_height);
            r.right = p2(STANDARD_HALF_WIDTH, r.right_side_height);
        }
        let target_rib = NUM_LARYNX_RIBS - 1;
        let lower_cover = &self.surface[LOWER_COVER];
        let (q2, q3, q4) = (lower_cover.get(target_rib, 2), lower_cover.get(target_rib, 3), lower_cover.get(target_rib, 4));
        let mirrored = |mut q: crate::geometry::P3| {
            q.z = -q.z;
            q
        };
        let first = [q2, q2, q3, q3, q4, q4, q4, mirrored(q3), mirrored(q3), mirrored(q2), mirrored(q2)];
        for (k, q) in first.iter().enumerate() {
            self.surface[TONGUE].set(0, k, *q);
        }
        self.tongue_rib[0].min_x = self.surface[TONGUE].get(0, 0).z;
        self.tongue_rib[0].max_x = self.surface[TONGUE].get(0, NUM_TONGUE_POINTS - 1).z;
        const N2: usize = NUM_PROFILE_SAMPLES / 2;
        let mut a2_left = [0.0; NUM_TONGUE_RIBS];
        let mut a3_left = [0.0; NUM_TONGUE_RIBS];
        let mut a2_right = [0.0; NUM_TONGUE_RIBS];
        let mut a3_right = [0.0; NUM_TONGUE_RIBS];
        let mut upper = vec![[0.0; NUM_PROFILE_SAMPLES]; NUM_TONGUE_RIBS];
        let mut lower = vec![[0.0; NUM_PROFILE_SAMPLES]; NUM_TONGUE_RIBS];
        for i in 1..NUM_TONGUE_RIBS {
            let (point, normal) = (self.tongue_rib[i].point, self.tongue_rib[i].normal);
            self.cross_profiles(point, normal, &mut upper[i], &mut lower[i], false);
            let rib = &mut self.tongue_rib[i];
            let le = rib.left;
            a2_left[i] = 3.0 * le.y / (le.x * le.x);
            a3_left[i] = -2.0 * le.y / (le.x * le.x * le.x);
            rib.min_x = -TONGUE_MIN_HALF_WIDTH_CM;
            let mut last_inside = false;
            let aside = (stands[i] / PROFILE_SAMPLE_LENGTH).round() as isize;
            let within = |k: usize| k.saturating_add_signed(aside).min(NUM_PROFILE_SAMPLES);
            for k in 0..within(N2 - min_half_width_samples) {
                let x = -0.5 * PROFILE_LENGTH + k as f64 * PROFILE_SAMPLE_LENGTH - stands[i];
                let mut inside = false;
                if upper[i][k] != INVALID && lower[i][k] != INVALID && x >= le.x {
                    let y = a2_left[i] * x * x + a3_left[i] * x * x * x;
                    if y >= lower[i][k] && y <= upper[i][k] {
                        inside = true;
                    }
                }
                if !last_inside && inside {
                    rib.min_x = x;
                }
                last_inside = inside;
            }
            let re = rib.right;
            a2_right[i] = 3.0 * re.y / (re.x * re.x);
            a3_right[i] = -2.0 * re.y / (re.x * re.x * re.x);
            rib.max_x = TONGUE_MIN_HALF_WIDTH_CM;
            let mut last_inside = false;
            for k in (within(N2 + min_half_width_samples + 1)..NUM_PROFILE_SAMPLES).rev() {
                let x = k as f64 * PROFILE_SAMPLE_LENGTH - 0.5 * PROFILE_LENGTH - stands[i];
                let mut inside = false;
                if upper[i][k] != INVALID && lower[i][k] != INVALID && x <= re.x {
                    let y = a2_right[i] * x * x + a3_right[i] * x * x * x;
                    if y >= lower[i][k] && y <= upper[i][k] {
                        inside = true;
                    }
                }
                if !last_inside && inside {
                    rib.max_x = x;
                }
                last_inside = inside;
            }
            if rib.max_x < TONGUE_MIN_HALF_WIDTH_CM {
                rib.max_x = TONGUE_MIN_HALF_WIDTH_CM;
            }
            if rib.min_x > -TONGUE_MIN_HALF_WIDTH_CM {
                rib.min_x = -TONGUE_MIN_HALF_WIDTH_CM;
            }
        }
        const LOWPASS_COEFF: f64 = 0.5;
        let rib = &mut self.tongue_rib;
        for i in 1..NUM_TONGUE_RIBS {
            let z = rib[i - 1].max_x + LOWPASS_COEFF * (rib[i].max_x - rib[i - 1].max_x);
            if z <= rib[i].max_x {
                rib[i].max_x = z;
            }
            let z = rib[i - 1].min_x + LOWPASS_COEFF * (rib[i].min_x - rib[i - 1].min_x);
            if z >= rib[i].min_x {
                rib[i].min_x = z;
            }
        }
        for i in (0..NUM_TONGUE_RIBS - 1).rev() {
            let z = rib[i + 1].max_x + LOWPASS_COEFF * (rib[i].max_x - rib[i + 1].max_x);
            if z <= rib[i].max_x {
                rib[i].max_x = z;
            }
            let z = rib[i + 1].min_x + LOWPASS_COEFF * (rib[i].min_x - rib[i + 1].min_x);
            if z >= rib[i].min_x {
                rib[i].min_x = z;
            }
        }
        const SAFETY_MARGIN_CM: f64 = 0.02;
        for i in 1..NUM_TONGUE_RIBS {
            let r = self.tongue_rib[i];
            for k in 0..NUM_TONGUE_POINTS {
                let own = r.min_x + (r.max_x - r.min_x) * k as f64 / (NUM_TONGUE_POINTS - 1) as f64;
                let z = own + stands[i];
                let on_the_left = if one_sided { own < 0.0 } else { k <= NUM_TONGUE_POINTS / 2 };
                let mut t = if on_the_left { a2_left[i] * own * own + a3_left[i] * own * own * own } else { a2_right[i] * own * own + a3_right[i] * own * own * own };
                let mut index = ((z + 0.5 * PROFILE_LENGTH) / PROFILE_SAMPLE_LENGTH) as i32;
                let mut ratio = (z + 0.5 * PROFILE_LENGTH - index as f64 * PROFILE_SAMPLE_LENGTH) / PROFILE_SAMPLE_LENGTH;
                if index < 0 {
                    index = 0;
                    ratio = 0.0;
                }
                if index > NUM_PROFILE_SAMPLES as i32 - 2 {
                    index = NUM_PROFILE_SAMPLES as i32 - 2;
                    ratio = 1.0;
                }
                let index = index as usize;
                if upper[i][index] != INVALID && upper[i][index + 1] != INVALID {
                    let y = upper[i][index] + ratio * (upper[i][index + 1] - upper[i][index]) - SAFETY_MARGIN_CM;
                    if t > y {
                        t = y;
                    }
                }
                if i < NUM_TONGUE_RIBS - 1 && lower[i][index] != INVALID && lower[i][index + 1] != INVALID {
                    let y = lower[i][index] + ratio * (lower[i][index + 1] - lower[i][index]) + SAFETY_MARGIN_CM;
                    if t < y {
                        t = y;
                    }
                }
                self.surface[TONGUE].set(i, k, p3(r.point.x + r.normal.x * t, r.point.y + r.normal.y * t, z));
            }
        }
    }
}
