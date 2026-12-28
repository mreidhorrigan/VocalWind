/*
    The folds' section as a continuum, and the two masses its own modes lay (research/VOCALWIND_DEEPER_MODELS.md 1.6,
    *The lumping from the section's own modes*; research/math-problems/VFM-001-fold-modes-at-speech-strains.md).

    A fold's tissue is incompressible, and its fibres, far stiffer along their length than the tissue is across them,
    do not stretch as it swings: every way its section deforms is a shear in the plane across the fibres, with the
    tissue that is pressed in at one height bulging out at another (D. A. Berry & I. R. Titze 1996, "Normal modes in a
    continuum model of vocal fold tissues", J. Acoust. Soc. Am. 100(5), 3345-3354, doi:10.1121/1.416975). The rules'
    lumping (I. R. Titze & B. H. Story 2002, doi:10.1121/1.1496080) drops that: it takes "no vertical displacement of
    tissue", so that "the tissue must now be treated as completely compressible", and its cover then presses against
    its body on one modulus and rocks on another -- two modes 1.6 to 1.7 times apart where people speak. The section's
    own modes, on the same measured tissue, lie within a sixth of each other there (a few parts in a hundred on the
    rules' depth "in vibration", 12 to 16 with the whole muscle to the cartilage, as laid), clustered as measured
    folds' are (Z. Zhang 2016, doi:10.1121/1.4964509, III.C), and a fold starts to sound where two of its modes are
    brought together.

    The section: the plane across the fibres, x from the wall (the thyroid cartilage, held) to the medial face, z up
    the face; its layers side by side from the wall -- the thyroarytenoid, the ligament, the mucosa -- each with its
    shear modulus in this plane and, along the fibres, its stress and its shear; its upper, lower and medial faces
    free; along the folds' length a half sine between the cartilages, as the rules' string is (their eq. 39). With the
    tissue incompressible its displacement is a stream function's, u = dpsi/dz toward the midline and w = -dpsi/dx up,
    and its energies per length are
      strain   1/2 mu (4 u_x^2 + (u_z + w_x)^2)        (the plane's shear, the fibres unstretched)
      along    1/2 tau (pi / L)^2 (u^2 + w^2)          (the fibres' stress and the shear along them: a string's)
      kinetic  1/2 rho (u'^2 + w'^2).
    Its modes are found by Ritz's method on psi = X^2 P_i(2X - 1) P_j(Z), X the depth from the wall over the whole
    depth and Z the height from -1 to 1: no displacement at the wall. Two families do not mix on a section even up its
    height: P_j odd, the face moving alike at every height (`together`), and P_j even, the face rocking and the
    tissue rising (`rocking`).

    The two masses: the engine's glottis is a plate through two points of the face, moved alike along the folds'
    length, so the face has two coordinates there -- its mean, and its slope over half its height -- each the mean of
    its half sine along the length (what the air it displaces sees). Each family answers a force on its coordinate
    through all its modes; the lumped fold keeps one mode of each, read through the tissue's own bandwidth about the
    frequency it sounds at: every mode weighed by its share of the face's motion and by how near it lies (a
    resonance's own curve, its half width the tissue's damping ratio's), their weighed mean square frequency the
    lumped mode's and their weighed shares its mass's inverse. A mode alone in its band is kept exactly; modes nearer
    each other than the tissue's bandwidth -- a slack muscle's own, which hardly move the face -- answer as one; and
    nothing is chosen, so the lumping is a smooth function of the folds' posture. The sums are a resolvent's
    (`Response`), found by Lanczos's tridiagonal form from the face's own vector: no mode is found one by one. */
use super::constants::PI;

// (Its numbers, each with what it is and where it comes from, in acoustics/tract.json's `foldsSection`.)
include!(concat!(env!("OUT_DIR"), "/tract-v24-section.rs"));

const HALF: f64 = 0.5;
/**
    Newton's rounds for each root of the Legendre polynomial, from Tricomi's first guess cos(pi (i + 3/4)/(n + 1/2)),
    as src/v24/plate.rs finds its own. */
const LEGENDRE_ROUNDS: usize = 100;
const TRICOMI_SHIFT: f64 = 0.75;
/// The stream function's factor that holds the wall still: X squared, its two derivatives' factors beside it.
const WALL_POWER: f64 = 2.0;
/// A height from -1 to 1 over a thickness: 2 / T a derivative, T / 2 a length.
const HEIGHT_SPAN: f64 = 2.0;
/// The slope of the straight line nearest a face's displacement over its height from -1 to 1: 3/2 its first moment.
const SLOPE_OF_MOMENT: f64 = 1.5;
/// Of a half sine along the folds' length: its mean, 2 / pi of its middle, and its square's, a half.
const HALF_SINE_MEAN: f64 = 2.0 / PI;
const HALF_SINE_SQUARE: f64 = 0.5;
/**
    The plane's strain energy's two terms: 4 mu u_x^2, a tissue pressed with its fibres unstretched and its volume
    kept, and mu (u_z + w_x)^2. */
const PRESSED_OVER_SHEAR: f64 = 4.0;

/// The Legendre polynomials P_0 to P_order at `x`, with their first and second derivatives.
pub(super) fn legendre(order: usize, x: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let (mut p, mut d1, mut d2) = (vec![0.0; order + 1], vec![0.0; order + 1], vec![0.0; order + 1]);
    p[0] = 1.0;
    if order >= 1 {
        (p[1], d1[1]) = (x, 1.0);
    }
    for n in 1..order {
        let odd = (2 * n + 1) as f64;
        p[n + 1] = (odd * x * p[n] - n as f64 * p[n - 1]) / (n + 1) as f64;
        d1[n + 1] = d1[n - 1] + odd * p[n];
        d2[n + 1] = d2[n - 1] + odd * d1[n];
    }
    (p, d1, d2)
}

/// Gauss-Legendre's rule on [-1, 1] with `n` points: its nodes and weights.
pub(super) fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + TRICOMI_SHIFT) / (n as f64 + HALF)).cos();
            for _ in 0..LEGENDRE_ROUNDS {
                let (p, d1, _) = legendre(n, x);
                let step = p[n] / d1[n];
                x -= step;
                if step.abs() <= f64::EPSILON * x.abs().max(1.0) {
                    break;
                }
            }
            let slope = legendre(n, x).1[n];
            (x, 2.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

/**
    One layer of the section: its shear modulus in the plane across the fibres; what holds it along them (`along`,
    dyn/cm2) -- its fibres' stress with its shear along them, of which `slid` is that shear; and, where its tissue's
    loss in shear is measured, its own damping ratio (`damping`: half its loss modulus over its storage modulus; none:
    the whole fold's). A tissue loses where it is strained: in its shear across the fibres and along them. The stress
    its fibres stand under strains nothing as the fold swings -- to the first order a string's pull only turns -- and
    stores what it takes whole (`Family::damping`). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layer {
    pub shear: f64,
    pub along: f64,
    pub slid: f64,
    pub damping: Option<f64>,
}

/**
    A fold's section as it stands: its whole depth from the wall to the face, its thickness up the face and the
    folds' length (cm), its tissue's density (g/cm3), and its layers from the wall, their shares of the depth the
    basis's (`Basis::of`). */
#[derive(Clone, Debug, PartialEq)]
pub struct Section {
    pub depth: f64,
    pub thickness: f64,
    pub length: f64,
    pub density: f64,
    pub layers: Vec<Layer>,
}

/**
    One lumped mode on its coordinate of the face: its mass (g) and its stiffness (dyn/cm), one fold's, and its damping
    ratio -- its tissues' ratios, each by its share of the mode's strain energy (`Basis::lumped`). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mode {
    pub mass: f64,
    pub stiffness: f64,
    pub damping: f64,
}

impl Mode {
    /// Its frequency (Hz).
    pub fn hz(&self) -> f64 {
        (self.stiffness / self.mass).sqrt() / (2.0 * PI)
    }
}

/**
    The two lumped modes of a fold: the face moving alike at every height, on its mean displacement, and the face
    rocking, on its slope over half its height (the difference of its displacement between two heights half the
    thickness apart) -- each coordinate the mean along the folds' length. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lumped {
    pub together: Mode,
    pub rocking: Mode,
}

impl Lumped {
    /**
        The frequency the two sound at where the air brings them together (Hz): the root of their squares' mean (Z.
        Zhang 2016, doi:10.1121/1.4964509, eq. 2: two modes' frequencies meet between them as their coupling grows). */
    pub fn sounding_hz(&self) -> f64 {
        let square = |m: &Mode| m.stiffness / m.mass;
        (HALF * (square(&self.together) + square(&self.rocking))).sqrt() / (2.0 * PI)
    }

    /// Between two lumpings, `w` of the way from this one to `other`: each mass and each stiffness straight between.
    pub fn toward(&self, other: &Lumped, w: f64) -> Lumped {
        let mode = |a: &Mode, b: &Mode| Mode { mass: a.mass + (b.mass - a.mass) * w, stiffness: a.stiffness + (b.stiffness - a.stiffness) * w, damping: a.damping + (b.damping - a.damping) * w };
        Lumped { together: mode(&self.together, &other.together), rocking: mode(&self.rocking, &other.rocking) }
    }
}

/**
    One of a family's own modes on its coordinate of the face: its share of that coordinate's motion (1/g: the mode's
    mass on the coordinate, inverted; one fold's), its square frequency (rad2/s2) and its damping ratio -- its
    tissues' ratios, each on its share of the mode's strain energy (`Family::own`). */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Own {
    pub share: f64,
    pub square: f64,
    pub damping: f64,
}

impl Own {
    /// Its frequency (Hz).
    pub fn hz(&self) -> f64 {
        self.square.max(0.0).sqrt() / (2.0 * PI)
    }
}

/**
    A fold's own modes on the face's two coordinates (`Lumped`'s): each family's, every mode the basis holds, rising
    in frequency. A force on a coordinate moves all its family's modes, each by its share, and the coordinate is
    their sum: the section whole, nothing lumped and nothing chosen (classical modal superposition; of vocal folds,
    Berry & Titze 1996, doi:10.1121/1.416975; reviewed in Z. Zhang 2016, doi:10.1121/1.4964509). */
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Modal {
    pub together: Vec<Own>,
    pub rocking: Vec<Own>,
}

impl Modal {
    /// Two lumped modes as a fold's own: one mode a family.
    pub fn of(lumped: &Lumped) -> Modal {
        let own = |m: &Mode| vec![Own { share: 1.0 / m.mass, square: m.stiffness / m.mass, damping: m.damping }];
        Modal { together: own(&lumped.together), rocking: own(&lumped.rocking) }
    }

    /**
        Between two of one basis's, `w` of the way from this one to `other`: each mode straight between, by its place
        in its family. */
    pub fn toward(&self, other: &Modal, w: f64) -> Modal {
        let family = |a: &[Own], b: &[Own]| -> Vec<Own> { a.iter().zip(b).map(|(a, b)| Own { share: a.share + (b.share - a.share) * w, square: a.square + (b.square - a.square) * w, damping: a.damping + (b.damping - a.damping) * w }).collect() };
        Modal { together: family(&self.together, &other.together), rocking: family(&self.rocking, &other.rocking) }
    }

    /**
        A family's stiffness to a steady push on its coordinate (dyn/cm, one fold's): its modes' shares over their
        square frequencies, summed and inverted. */
    pub fn held(family: &[Own]) -> f64 {
        1.0 / family.iter().filter(|m| m.square > 0.0).map(|m| m.share / m.square).sum::<f64>()
    }
}

/**
    The basis's integrals along the depth over one layer, each a square table by the depth's two orders: of f f, of
    f' f', of f'' f'' and of f f'' (the first's order its row), f_i = X^2 P_i(2X - 1) and its derivatives by X. */
#[derive(Clone, Debug, PartialEq)]
struct Depths {
    plain: Vec<f64>,
    first: Vec<f64>,
    second: Vec<f64>,
    plain_second: Vec<f64>,
}

/**
    The basis: the stream function's orders along the depth and up the height, each layer's integrals along the depth
    and the height's -- of g g, of g' g', of g'' g'' and of g'' g, g_j = P_j(Z) and its derivatives by Z. */
#[derive(Clone, Debug, PartialEq)]
pub struct Basis {
    orders: [usize; 2],
    layers: Vec<Depths>,
    plain: Vec<f64>,
    first: Vec<f64>,
    second: Vec<f64>,
    second_plain: Vec<f64>,
}

impl Basis {
    /**
        The basis as registered (SECTION_DEPTH_ORDER, SECTION_HEIGHT_ORDER) for layers of these shares of the depth,
        from the wall. */
    pub fn of(shares: &[f64]) -> Basis {
        Basis::with_orders(shares, [SECTION_DEPTH_ORDER, SECTION_HEIGHT_ORDER])
    }

    /// The same with the highest orders along the depth and up the height given.
    /*
        (points enough for the highest product, of degree 2 (nx + 2), exactly)

        (f = X^2 P, and its derivatives by X, P's by its own argument 2X - 1) */
    pub fn with_orders(shares: &[f64], orders: [usize; 2]) -> Basis {
        let [nx, nz] = orders;
        let (fx, fz) = (nx + 1, nz + 1);
        let rule = gauss((nx + WALL_POWER as usize + 1).max(SECTION_GAUSS_POINTS));
        let whole: f64 = shares.iter().sum();
        let mut from = 0.0;
        let layers = shares
            .iter()
            .map(|share| {
                let to = from + share / whole;
                let mut t = Depths { plain: vec![0.0; fx * fx], first: vec![0.0; fx * fx], second: vec![0.0; fx * fx], plain_second: vec![0.0; fx * fx] };
                for &(node, weight) in &rule {
                    let (x, w) = (from + (to - from) * HALF * (node + 1.0), weight * HALF * (to - from));
                    let (p, d1, d2) = legendre(nx, 2.0 * x - 1.0);
                    let f: Vec<[f64; 3]> = (0..fx).map(|i| [x * x * p[i], 2.0 * x * p[i] + 2.0 * x * x * d1[i], 2.0 * p[i] + 8.0 * x * d1[i] + 4.0 * x * x * d2[i]]).collect();
                    for i in 0..fx {
                        for k in 0..fx {
                            t.plain[i * fx + k] += w * f[i][0] * f[k][0];
                            t.first[i * fx + k] += w * f[i][1] * f[k][1];
                            t.second[i * fx + k] += w * f[i][2] * f[k][2];
                            t.plain_second[i * fx + k] += w * f[i][0] * f[k][2];
                        }
                    }
                }
                from = to;
                t
            })
            .collect();
        let (mut plain, mut first, mut second, mut second_plain) = (vec![0.0; fz * fz], vec![0.0; fz * fz], vec![0.0; fz * fz], vec![0.0; fz * fz]);
        for &(z, w) in &gauss((nz + 1).max(SECTION_GAUSS_POINTS)) {
            let (p, d1, d2) = legendre(nz, z);
            for j in 0..fz {
                for m in 0..fz {
                    plain[j * fz + m] += w * p[j] * p[m];
                    first[j * fz + m] += w * d1[j] * d1[m];
                    second[j * fz + m] += w * d2[j] * d2[m];
                    second_plain[j * fz + m] += w * d2[j] * p[m];
                }
            }
        }
        Basis { orders, layers, plain, first, second, second_plain }
    }

    /**
        One family's mass and stiffness per length of the folds, each coordinate a term X^2 P_i P_j of the stream
        function with j of the family's parity (`odd`: the face moving alike at every height), and what the face's
        coordinate reads of each term: its mean displacement, or its slope over half its height. With them, for each
        layer, its tissue's own damping ratio where it has one and the part of the stiffness its tissue is strained
        in -- its shear across the fibres and along them (`lossy`). */
    /*
        (a derivative by x is one by X over the depth, by z one by Z times 2 / T; an area D T / 2 dX dZ)

        (u u + w w: the kinetic energy's, and the fibres' as a string's)

        (4 u_x u_x + (u_z + w_x)(u_z + w_x): the plane's shear)

        (the face, X = 1, where each f is 1: u = g' 2 / T. Its mean over the height is (g(1) - g(-1)) / 2 of that,
        1 for an odd order; its slope 3/2 the integral of u Z, 3/2 (g(1) + g(-1) - the integral of g), 3 for an even
        order but the zeroth, which moves the tissue up and the face not at all)

        (the whole fold's mass and stiffness are a half sine's square's share of the length times the section's; the
        coordinate its mean's share of its middle) */
    fn family(&self, section: &Section, odd: bool) -> Family {
        let [nx, nz] = self.orders;
        let (fx, fz) = (nx + 1, nz + 1);
        let heights: Vec<usize> = (0..fz).filter(|j| (j % 2 == 1) == odd).collect();
        let n = fx * heights.len();
        let (depth, thickness) = (section.depth, section.thickness);
        let (by_x, by_z, area) = (1.0 / depth, HEIGHT_SPAN / thickness, depth * thickness / HEIGHT_SPAN);
        let string = (PI / section.length) * (PI / section.length);
        let (mut mass, mut stiff) = (vec![0.0; n * n], vec![0.0; n * n]);
        let mut lossy: Vec<(Option<f64>, Vec<f64>)> = Vec::new();
        for (layer, t) in section.layers.iter().zip(&self.layers) {
            let (mu, tau, slid) = (layer.shear * area, layer.along * string * area, layer.slid * string * area);
            let rho = section.density * area;
            let mut strained = vec![0.0; n * n];
            for p in 0..n {
                let (i, j) = (p / heights.len(), heights[p % heights.len()]);
                for q in p..n {
                    let (k, m) = (q / heights.len(), heights[q % heights.len()]);
                    let moved = by_z * by_z * t.plain[i * fx + k] * self.first[j * fz + m] + by_x * by_x * t.first[i * fx + k] * self.plain[j * fz + m];
                    let pressed = PRESSED_OVER_SHEAR * by_x * by_x * by_z * by_z * t.first[i * fx + k] * self.first[j * fz + m];
                    let sheared = by_z.powi(4) * t.plain[i * fx + k] * self.second[j * fz + m] + by_x.powi(4) * t.second[i * fx + k] * self.plain[j * fz + m]
                        - by_x * by_x * by_z * by_z * (t.plain_second[i * fx + k] * self.second_plain[j * fz + m] + t.plain_second[k * fx + i] * self.second_plain[m * fz + j]);
                    mass[p * n + q] += rho * moved;
                    stiff[p * n + q] += tau * moved + mu * (pressed + sheared);
                    let part = slid * moved + mu * (pressed + sheared);
                    (strained[p * n + q], strained[q * n + p]) = (part, part);
                }
            }
            lossy.push((layer.damping, strained));
        }
        for p in 0..n {
            for q in 0..p {
                (mass[p * n + q], stiff[p * n + q]) = (mass[q * n + p], stiff[q * n + p]);
            }
        }
        let face: Vec<f64> = (0..n)
            .map(|p| {
                let j = heights[p % heights.len()];
                by_z * if odd {
                    1.0
                } else if j == 0 {
                    0.0
                } else {
                    2.0 * SLOPE_OF_MOMENT
                }
            })
            .collect();
        let along = HALF_SINE_MEAN / (HALF_SINE_SQUARE * section.length).sqrt();
        Family { n, mass, stiff, face: face.iter().map(|f| f * along).collect(), lossy }
    }

    /**
        One family's answer on its coordinate of the face (`Response`), the coordinate the mean along the folds' length
        of a half sine. */
    #[cfg(test)]
    fn response(&self, section: &Section, odd: bool) -> Response {
        self.family(section, odd).response()
    }

    /**
        The section's two lumped modes: the family moving alike about the frequency its face answers a slow push at,
        found again about itself SECTION_CENTRE_ROUNDS times; the rocking family about that one's, likewise -- each
        through the tissue's bandwidth at the whole fold's damping ratio, `damping` (the two families'). Each mode's
        own damping ratio is its tissues', on the share of its energy stored where they are strained: the whole
        fold's, or a layer's own where its tissue has one (`Layer::damping`, `Family::damping`). */
    pub fn lumped(&self, section: &Section, damping: [f64; 2]) -> Lumped {
        let together = self.family(section, true);
        let answer = together.response();
        let (alike, centre) = answer.mode_about(answer.slow(), 2.0 * damping[0]);
        let rocking = self.family(section, false);
        let (rocked, about) = rocking.response().mode_about(alike.stiffness / alike.mass, 2.0 * damping[1]);
        Lumped { together: Mode { damping: together.damping(centre, damping[0]), ..alike }, rocking: Mode { damping: rocking.damping(about, damping[1]), ..rocked } }
    }

    /**
        The section's own modes (`Modal`): each family's, every one, with each mode's damping ratio its tissues' --
        the whole fold's `damping` (the two families'), or a layer's own. */
    pub fn modal(&self, section: &Section, damping: [f64; 2]) -> Modal {
        Modal { together: self.family(section, true).own(damping[0]), rocking: self.family(section, false).own(damping[1]) }
    }
}

/**
    One family of the section's motions on the basis: its mass and its stiffness (each `n` by `n`, the whole fold's
    on its coordinate of the face), what that coordinate reads of each term (`face`), and for each layer its tissue's
    own damping ratio, where it has one, with the part of the stiffness its tissue is strained in (`lossy`). */
struct Family {
    n: usize,
    mass: Vec<f64>,
    stiff: Vec<f64>,
    face: Vec<f64>,
    lossy: Vec<(Option<f64>, Vec<f64>)>,
}

impl Family {
    /// Its answer on its coordinate of the face.
    fn response(&self) -> Response {
        Response::of(self.n, &self.mass, &self.stiff, &self.face)
    }

    /**
        The shape a force on the face's coordinate gives the family at the square frequency `centre`, through the
        bandwidth of the damping ratio `ratio` -- (K - centre (1 + 2 i ratio) M) u = the face's vector, its real and
        imaginary parts, by elimination with the largest pivot of each column: the motion the lumped mode read there
        (`Response::mode_about`) is the answer of. */
    // ((A + i B)(x + i y) = f, A = K - centre M and B = -width M: A x - B y = f and B x + A y = 0, 2 n real rows)
    fn shape(&self, centre: f64, ratio: f64) -> (Vec<f64>, Vec<f64>) {
        let (n, width) = (self.n, 2.0 * ratio * centre);
        let size = 2 * n;
        let mut rows = vec![0.0; size * (size + 1)];
        for p in 0..n {
            for q in 0..n {
                let (a, b) = (self.stiff[p * n + q] - centre * self.mass[p * n + q], -width * self.mass[p * n + q]);
                (rows[p * (size + 1) + q], rows[p * (size + 1) + n + q]) = (a, -b);
                (rows[(n + p) * (size + 1) + q], rows[(n + p) * (size + 1) + n + q]) = (b, a);
            }
            rows[p * (size + 1) + size] = self.face[p];
        }
        for column in 0..size {
            let pivot = (column..size).max_by(|&a, &b| rows[a * (size + 1) + column].abs().total_cmp(&rows[b * (size + 1) + column].abs())).unwrap_or(column);
            for k in 0..=size {
                rows.swap(column * (size + 1) + k, pivot * (size + 1) + k);
            }
            let lead = rows[column * (size + 1) + column];
            for row in column + 1..size {
                let by = rows[row * (size + 1) + column] / lead;
                for k in column..=size {
                    rows[row * (size + 1) + k] -= by * rows[column * (size + 1) + k];
                }
            }
        }
        let mut found = vec![0.0; size];
        for row in (0..size).rev() {
            let rest: f64 = (row + 1..size).map(|k| rows[row * (size + 1) + k] * found[k]).sum();
            found[row] = (rows[row * (size + 1) + size] - rest) / rows[row * (size + 1) + row];
        }
        (found[..n].to_vec(), found[n..].to_vec())
    }

    /**
        The lumped mode's damping ratio, read at the square frequency `centre` through the whole fold's ratio
        `ratio`: its tissues' ratios -- the whole fold's, or a layer's own -- each on its share of the energy stored
        in the shape the mode is the answer of (`shape`), the share stored where that layer's tissue is strained: its
        shear across the fibres and along them. What the fibres' stress stores is lost by no tissue, so folds
        stretched tight are damped by less than their tissue is, as a taut string rings longer than a slack one (the
        loss factor of a body whose parts store energy with different losses, some with none: E. E. Ungar & E. M.
        Kerwin 1962, "Loss factors of viscoelastic systems in terms of energy concepts", J. Acoust. Soc. Am. 34(7),
        954-957, doi:10.1121/1.1918227). */
    fn damping(&self, centre: f64, ratio: f64) -> f64 {
        let (real, imaginary) = self.shape(centre, ratio);
        let n = self.n;
        let energy = |part: &[f64]| [&real, &imaginary].iter().map(|u| (0..n).map(|p| u[p] * (0..n).map(|q| part[p * n + q] * u[q]).sum::<f64>()).sum::<f64>()).sum::<f64>();
        let whole = energy(&self.stiff);
        self.lossy.iter().map(|(own, part)| own.unwrap_or(ratio) * energy(part) / whole).sum::<f64>()
    }

    /**
        The family's own modes on its coordinate of the face, rising in frequency (`own_motions`). A mode's share is
        the square of what the face reads of its vector (the vectors of unit mass); its damping ratio its tissues' --
        the whole fold's `ratio`, or a layer's own -- each on its share of the vector's strain energy, what the
        fibres' stress stores lost by none (`damping`'s rule, on the mode itself: no bandwidth). */
    fn own(&self, ratio: f64) -> Vec<Own> {
        let n = self.n;
        let times = |matrix: &[f64], u: &[f64]| -> Vec<f64> { (0..n).map(|p| (0..n).map(|q| matrix[p * n + q] * u[q]).sum::<f64>()).collect() };
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        let mut modes: Vec<Own> = own_motions(n, &self.mass, &self.stiff)
            .into_iter()
            .map(|(square, u)| {
                let read = dot(&self.face, &u);
                let whole = dot(&u, &times(&self.stiff, &u));
                let damping = if whole > 0.0 { self.lossy.iter().map(|(own, part)| own.unwrap_or(ratio) * dot(&u, &times(part, &u)) / whole).sum::<f64>() } else { ratio };
                Own { share: read * read, square, damping }
            })
            .collect();
        modes.sort_by(|x, y| x.square.total_cmp(&y.square));
        modes
    }
}

/**
    The motions of `n` coordinates of mass `mass` and stiffness `stiff` (each n by n, symmetric) each at one square
    frequency, none in order: K u = lambda M u in the mass's Cholesky coordinates (M = L L^T; L^-1 K L^-T, symmetric)
    by Jacobi's rotations, each sweep turning every pair to nothing until what is left off the diagonal is
    SECTION_MODES_SETTLED of what is on it. Each with its vector, of unit mass. */
pub(super) fn own_motions(n: usize, mass: &[f64], stiff: &[f64]) -> Vec<(f64, Vec<f64>)> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let s = mass[i * n + j] - (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum::<f64>();
            l[i * n + j] = if i == j { s.max(0.0).sqrt() } else { s / l[j * n + j] };
        }
    }
    let lower = |b: &[f64]| {
        let mut y = vec![0.0; n];
        for i in 0..n {
            y[i] = (b[i] - (0..i).map(|k| l[i * n + k] * y[k]).sum::<f64>()) / l[i * n + i];
        }
        y
    };
    let upper = |b: &[f64]| {
        let mut y = vec![0.0; n];
        for i in (0..n).rev() {
            y[i] = (b[i] - (i + 1..n).map(|k| l[k * n + i] * y[k]).sum::<f64>()) / l[i * n + i];
        }
        y
    };
    let times = |matrix: &[f64], u: &[f64]| -> Vec<f64> { (0..n).map(|p| (0..n).map(|q| matrix[p * n + q] * u[q]).sum::<f64>()).collect() };
    let mut a = vec![0.0; n * n];
    for q in 0..n {
        let mut unit = vec![0.0; n];
        unit[q] = 1.0;
        let column = lower(&times(stiff, &upper(&unit)));
        for p in 0..n {
            a[p * n + q] = column[p];
        }
    }
    for p in 0..n {
        for q in 0..p {
            let mean = HALF * (a[p * n + q] + a[q * n + p]);
            (a[p * n + q], a[q * n + p]) = (mean, mean);
        }
    }
    let mut v = vec![0.0; n * n];
    for k in 0..n {
        v[k * n + k] = 1.0;
    }
    for _ in 0..SECTION_MODES_SWEEPS {
        let (mut off, mut on) = (0.0, 0.0);
        for p in 0..n {
            on += a[p * n + p].abs();
            off += (p + 1..n).map(|q| a[p * n + q].abs()).sum::<f64>();
        }
        if off <= SECTION_MODES_SETTLED * on {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p * n + q] == 0.0 {
                    continue;
                }
                let theta = HALF * (a[q * n + q] - a[p * n + p]) / a[p * n + q];
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    (a[k * n + p], a[k * n + q]) = (c * a[k * n + p] - s * a[k * n + q], s * a[k * n + p] + c * a[k * n + q]);
                    (v[k * n + p], v[k * n + q]) = (c * v[k * n + p] - s * v[k * n + q], s * v[k * n + p] + c * v[k * n + q]);
                }
                for k in 0..n {
                    (a[p * n + k], a[q * n + k]) = (c * a[p * n + k] - s * a[q * n + k], s * a[p * n + k] + c * a[q * n + k]);
                }
            }
        }
    }
    (0..n).map(|j| (a[j * n + j], upper(&(0..n).map(|k| v[k * n + j]).collect::<Vec<f64>>()))).collect()
}

/**
    A family's answer on its coordinate of the face: the coordinate's displacement over a force on it, the sum over
    the family's modes of each one's share of the face's motion over (its square frequency - z), as a continued
    fraction -- Lanczos's tridiagonal form of the family's stiffness over its mass, begun at the face's own vector
    (`alpha` its diagonal, `beta` beside it, `weight` the vector's square: the shares' sum). */
#[derive(Clone, Debug, PartialEq)]
pub struct Response {
    alpha: Vec<f64>,
    beta: Vec<f64>,
    weight: f64,
}

impl Response {
    /// From a family's mass and stiffness (each n by n) and what its coordinate reads of each term.
    /*
        (the mass's Cholesky factor, lower: M = L L^T)

        (in the coordinates L^T a the mass is one and the stiffness L^-1 K L^-T; the face's vector L^-1 c)

        (made orthogonal to every vector so far, twice: the form stays the matrix's own to rounding)

        (the face's vector's own space spent: every mode it moves is in the form) */
    fn of(n: usize, mass: &[f64], stiff: &[f64], face: &[f64]) -> Response {
        let mut l = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..=i {
                let s = mass[i * n + j] - (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum::<f64>();
                l[i * n + j] = if i == j { s.max(0.0).sqrt() } else { s / l[j * n + j] };
            }
        }
        let lower = |b: &[f64]| {
            let mut y = vec![0.0; n];
            for i in 0..n {
                y[i] = (b[i] - (0..i).map(|k| l[i * n + k] * y[k]).sum::<f64>()) / l[i * n + i];
            }
            y
        };
        let upper = |b: &[f64]| {
            let mut y = vec![0.0; n];
            for i in (0..n).rev() {
                y[i] = (b[i] - (i + 1..n).map(|k| l[k * n + i] * y[k]).sum::<f64>()) / l[i * n + i];
            }
            y
        };
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        let start = lower(face);
        let weight = dot(&start, &start);
        let mut v: Vec<f64> = start.iter().map(|x| x / weight.sqrt()).collect();
        let (mut alpha, mut beta, mut kept): (Vec<f64>, Vec<f64>, Vec<Vec<f64>>) = (Vec::new(), Vec::new(), Vec::new());
        let mut largest: f64 = 0.0;
        for step in 0..n {
            let y = upper(&v);
            let pushed: Vec<f64> = (0..n).map(|i| dot(&stiff[i * n..(i + 1) * n], &y)).collect();
            let mut w = lower(&pushed);
            let a = dot(&v, &w);
            alpha.push(a);
            largest = largest.max(a.abs());
            kept.push(v);
            for _ in 0..2 {
                for u in &kept {
                    let c = dot(u, &w);
                    w.iter_mut().zip(u).for_each(|(x, y)| *x -= c * y);
                }
            }
            let norm = dot(&w, &w).sqrt();
            if step + 1 == n || norm <= SECTION_KRYLOV_SPENT * largest {
                break;
            }
            beta.push(norm);
            v = w.iter().map(|x| x / norm).collect();
        }
        Response { alpha, beta, weight }
    }

    /// The answer at the complex square frequency `re` + i `im`: its real and imaginary parts.
    fn at(&self, re: f64, im: f64) -> (f64, f64) {
        let n = self.alpha.len();
        let (mut dr, mut di) = (self.alpha[n - 1] - re, -im);
        for k in (0..n - 1).rev() {
            let (square, size) = (self.beta[k] * self.beta[k], dr * dr + di * di);
            (dr, di) = (self.alpha[k] - re - square * dr / size, -im + square * di / size);
        }
        let size = dr * dr + di * di;
        (self.weight * dr / size, -self.weight * di / size)
    }

    /**
        The square frequency its coordinate answers a slow push at: its answer at rest over that answer's slope -- the
        frequency of the shape a steady force gives it (Rayleigh's quotient of it), from the tridiagonal form's first
        column of its inverse. */
    // (T y = e1 by elimination from the last row up: y_k+1 = -beta_k y_k / d_k+1, d the pivots from the end)
    fn slow(&self) -> f64 {
        let n = self.alpha.len();
        let mut pivot = vec![0.0; n];
        pivot[n - 1] = self.alpha[n - 1];
        for k in (0..n - 1).rev() {
            pivot[k] = self.alpha[k] - self.beta[k] * self.beta[k] / pivot[k + 1];
        }
        let mut y = vec![0.0; n];
        y[0] = 1.0 / pivot[0];
        for k in 1..n {
            y[k] = -self.beta[k - 1] * y[k - 1] / pivot[k];
        }
        y[0] / y.iter().map(|x| x * x).sum::<f64>()
    }

    /**
        The modes about the square frequency `centre`, read through a resonance's own curve of half width `loss`
        times it (a damping ratio's twice): their weighed shares' sum, and their weighed mean square frequency. */
    fn about(&self, centre: f64, loss: f64) -> (f64, f64) {
        let width = loss * centre;
        let (re, im) = self.at(centre, width);
        (width * im, centre + width * re / im)
    }

    /**
        The lumped mode about the square frequency `start`: the centre moved to the weighed mean it reads,
        SECTION_CENTRE_ROUNDS times, then the mode read there -- its mass the weighed shares' sum's inverse, its
        damping ratio the bandwidth's own (half `loss`) -- and the centre it was read at. */
    fn mode_about(&self, start: f64, loss: f64) -> (Mode, f64) {
        let mut centre = start;
        for _ in 0..SECTION_CENTRE_ROUNDS {
            centre = self.about(centre, loss).1;
        }
        let (shares, square) = self.about(centre, loss);
        (Mode { mass: 1.0 / shares, stiffness: square / shares, damping: HALF * loss }, centre)
    }

    /// The lumped mode alone (`mode_about`).
    #[cfg(test)]
    fn mode(&self, start: f64, loss: f64) -> Mode {
        self.mode_about(start, loss).0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        A man's section near a speaking pitch, as the law lays it (cm, dyn/cm2): the thyroarytenoid, the ligament
        and the mucosa from the wall. */
    fn mans() -> (Vec<f64>, Section) {
        let shares = vec![0.4, 0.2, 0.2];
        let section = Section {
            depth: 0.784,
            thickness: 0.278,
            length: 1.76,
            density: 1.04,
            layers: vec![Layer { shear: 1.0e4, along: 3.0e5, slid: 1.0e4, damping: None }, Layer { shear: 6.34e3, along: 4.0e4, slid: 4.0e3, damping: None }, Layer { shear: 2.208e4, along: 2.0e4, slid: 5.83e3, damping: None }],
        };
        (shares, section)
    }

    // (exact for every power under 2n: an even one's integral 2 / (k + 1), an odd one's nothing)
    #[test]
    fn the_rule_is_gauss_legendre_s() {
        for n in [2, 5, 10, 14] {
            let rule = gauss(n);
            for power in 0..2 * n {
                let sum: f64 = rule.iter().map(|(x, w)| w * x.powi(power as i32)).sum();
                let exact = if power % 2 == 0 { 2.0 / (power as f64 + 1.0) } else { 0.0 };
                assert!((sum - exact).abs() < 1e-13, "{n} points, the power {power}: {sum} for {exact}");
            }
        }
    }

    /*
        With no shear across the fibres every way the section moves is the string's own: both lumped modes at
        (pi / L) sqrt(tau / rho), and the face's vector's space spent at once. And with no shear along them
        either, all a mode stores is its fibres' stress's: nothing damps it. */
    #[test]
    fn fibres_alone_swing_the_section_as_a_string() {
        let (shares, mut section) = mans();
        for layer in &mut section.layers {
            (layer.shear, layer.along, layer.slid) = (0.0, 5.0e4, 0.0);
        }
        let basis = Basis::of(&shares);
        let lumped = basis.lumped(&section, [0.15, 0.15]);
        let string = (5.0e4_f64 / section.density).sqrt() / (2.0 * section.length);
        assert!((lumped.together.hz() / string - 1.0).abs() < 1e-9 && (lumped.rocking.hz() / string - 1.0).abs() < 1e-9, "{} and {} Hz for the string's {string}", lumped.together.hz(), lumped.rocking.hz());
        assert!(basis.response(&section, true).alpha.len() == 1);
        assert!(lumped.together.damping.abs() < 1e-12 && lumped.rocking.damping.abs() < 1e-12, "{lumped:?}");
    }

    /*
        Tissue under no stress stores all a mode has in its shear: each lumped mode is damped at the tissue's
        ratio -- the fold's, or a layer's own -- and no loss moves a mass or a stiffness.

        One layer's own ratio alone: each mode between the two ratios, by that layer's share of it.

        The fibres stressed: what the stress stores is lost by no tissue, so each mode is damped by less the more
        stress there is, and never by nothing while its tissue is sheared at all. (One stress on every layer moves
        no mode's shape and adds one square frequency to all, so a mode alone would keep the loss its tissue takes
        in a cycle, its ratio times its square frequency; the lumped mode takes more as the stress grows -- read
        through the tissue's bandwidth it then answers for more of its family, whose higher modes are sheared
        more.) */
    #[test]
    fn a_mode_is_damped_where_its_tissue_is_strained() {
        let (shares, mut section) = mans();
        for layer in &mut section.layers {
            layer.along = layer.slid;
        }
        let basis = Basis::of(&shares);
        let slack = basis.lumped(&section, [0.15, 0.15]);
        assert!((slack.together.damping - 0.15).abs() < 1e-12 && (slack.rocking.damping - 0.15).abs() < 1e-12, "{slack:?}");
        let mut lossier = section.clone();
        for layer in &mut lossier.layers {
            layer.damping = Some(0.37);
        }
        let own = basis.lumped(&lossier, [0.15, 0.15]);
        assert!((own.together.damping - 0.37).abs() < 1e-12 && (own.rocking.damping - 0.37).abs() < 1e-12, "{own:?}");
        assert!(own.together.mass == slack.together.mass && own.together.stiffness == slack.together.stiffness && own.rocking.mass == slack.rocking.mass && own.rocking.stiffness == slack.rocking.stiffness);
        let mut cover = section.clone();
        cover.layers[2].damping = Some(0.37);
        let mixed = basis.lumped(&cover, [0.15, 0.15]);
        for mode in [mixed.together, mixed.rocking] {
            assert!(mode.damping > 0.15 && mode.damping < 0.37, "{mode:?}");
        }
        let stressed = |stress: f64| {
            let mut taut = section.clone();
            for layer in &mut taut.layers {
                layer.along = layer.slid + stress;
            }
            basis.lumped(&taut, [0.15, 0.15])
        };
        let (taut, tauter) = (stressed(1.0e5), stressed(4.0e5));
        let taken = |mode: &Mode| mode.damping * mode.stiffness / mode.mass;
        for (a, b, c) in [(slack.together, taut.together, tauter.together), (slack.rocking, taut.rocking, tauter.rocking)] {
            assert!(c.damping < b.damping && b.damping < a.damping && c.damping > 0.0, "{} {} {}", a.damping, b.damping, c.damping);
            assert!(taken(&b) >= taken(&a) && taken(&c) >= taken(&b), "the loss taken: {} {} {}", taken(&a), taken(&b), taken(&c));
        }
    }

    /*
        One mode: read about any centre, itself. Two a part in a thousand apart, sharing the face: one mode at
        their shares' mean with their shares' sum. Two far apart: the one the centre is nearer, to within what
        the other's tail adds.

        (a two-by-two form with roots a and b and shares s and 1 - s of the weight: alpha_1 = s a + (1 - s) b,
        beta^2 = s (1 - s) (a - b)^2, alpha_2 = (1 - s) a + s b) */
    #[test]
    fn a_mode_alone_is_kept_exactly_and_two_within_the_bandwidth_answer_as_one() {
        let one = Response { alpha: vec![4.0e5], beta: vec![], weight: 12.5 };
        for start in [1.0e5, 4.0e5, 9.0e5] {
            let mode = one.mode(start, 0.3);
            assert!((mode.stiffness / mode.mass / 4.0e5 - 1.0).abs() < 1e-12 && (mode.mass * 12.5 - 1.0).abs() < 1e-12);
        }
        let pair = |a: f64, b: f64, s: f64| Response { alpha: vec![s * a + (1.0 - s) * b, (1.0 - s) * a + s * b], beta: vec![(s * (1.0 - s)).sqrt() * (a - b).abs()], weight: 10.0 };
        let near = pair(4.0e5, 4.004e5, 0.3).mode(3.9e5, 0.3);
        assert!((near.stiffness / near.mass / (0.3 * 4.0e5 + 0.7 * 4.004e5) - 1.0).abs() < 1e-5 && (near.mass * 10.0 - 1.0).abs() < 1e-4, "{near:?}");
        let far = pair(4.0e5, 4.0e6, 0.5).mode(4.4e5, 0.3);
        assert!((far.stiffness / far.mass / 4.0e5 - 1.0).abs() < 0.02 && (far.mass * 5.0 - 1.0).abs() < 0.01, "{far:?}");
    }

    // Against a basis two orders higher each way: each lumped mode's frequency within 1 %, its mass within 3 %.
    #[test]
    fn the_basis_as_registered_has_the_section_s_two_modes() {
        let (shares, section) = mans();
        let (ours, finer) = (Basis::of(&shares).lumped(&section, [0.15, 0.15]), Basis::with_orders(&shares, [SECTION_DEPTH_ORDER + 2, SECTION_HEIGHT_ORDER + 2]).lumped(&section, [0.15, 0.15]));
        for (a, b) in [(ours.together, finer.together), (ours.rocking, finer.rocking)] {
            assert!((a.hz() / b.hz() - 1.0).abs() < 0.01 && (a.mass / b.mass - 1.0).abs() < 0.03, "{a:?} for {b:?}: {} and {} Hz", a.hz(), b.hz());
        }
    }

    /*
        Every modulus doubled: each stiffness doubled, each mass kept. Every length doubled, the moduli kept:
        each frequency halved. */
    #[test]
    fn the_section_s_sizes_and_moduli_scale_its_modes() {
        let (shares, section) = mans();
        let basis = Basis::of(&shares);
        let own = basis.lumped(&section, [0.15, 0.15]);
        let mut stiffer = section.clone();
        for layer in &mut stiffer.layers {
            (layer.shear, layer.along) = (2.0 * layer.shear, 2.0 * layer.along);
        }
        let doubled = basis.lumped(&stiffer, [0.15, 0.15]);
        let larger = basis.lumped(&Section { depth: 2.0 * section.depth, thickness: 2.0 * section.thickness, length: 2.0 * section.length, ..section.clone() }, [0.15, 0.15]);
        for (a, b, c) in [(own.together, doubled.together, larger.together), (own.rocking, doubled.rocking, larger.rocking)] {
            assert!((b.stiffness / a.stiffness - 2.0).abs() < 1e-9 && (b.mass / a.mass - 1.0).abs() < 1e-9, "{a:?} doubled {b:?}");
            assert!((c.hz() / a.hz() - 0.5).abs() < 1e-9, "{} Hz at twice the size for {}", c.hz(), a.hz());
        }
    }

    /*
        Every mode of a family, each with its share of the face's motion: their sum over (square frequency - z) is
        the family's answer on its coordinate, at rest and off the real axis; a steady push meets the stiffness
        they hold the coordinate with; and they are as many as the family's terms, rising in frequency.

        (two lumped modes as a fold's own: one mode a family, with the lumped one's numbers) */
    #[test]
    fn a_family_s_own_modes_are_the_family_whole() {
        let (shares, section) = mans();
        let basis = Basis::of(&shares);
        let modal = basis.modal(&section, [0.15, 0.15]);
        for (alike, family) in [(true, &modal.together), (false, &modal.rocking)] {
            assert!(family.len() == basis.family(&section, alike).n && family.len() > 2, "{} modes", family.len());
            assert!(family.windows(2).all(|w| w[0].square <= w[1].square) && family.iter().all(|m| m.share >= 0.0 && m.square > 0.0), "{family:?}");
            let answer = basis.response(&section, alike);
            let (low, top) = (family[0].square, family[family.len() - 1].square);
            for (re, im) in [(0.0, 0.0), (0.3 * low, 0.05 * low), (1.7 * low, 0.2 * low), (0.5 * top, 0.01 * top), (-low, 0.0)] {
                let (mut real, mut imaginary) = (0.0, 0.0);
                for mode in family.iter() {
                    let (from, size) = (mode.square - re, (mode.square - re) * (mode.square - re) + im * im);
                    real += mode.share * from / size;
                    imaginary += mode.share * im / size;
                }
                let (want, wanted) = answer.at(re, im);
                let scale = (want * want + wanted * wanted).sqrt();
                assert!((real - want).abs() < 1e-8 * scale && (imaginary - wanted).abs() < 1e-8 * scale, "at {re} + {im} i: {real} + {imaginary} i for {want} + {wanted} i");
            }
            assert!((Modal::held(family) * answer.at(0.0, 0.0).0 - 1.0).abs() < 1e-9, "held {} dyn/cm", Modal::held(family));
        }
        let lumped = basis.lumped(&section, [0.15, 0.15]);
        let pair = Modal::of(&lumped);
        assert!(pair.together.len() == 1 && pair.rocking.len() == 1);
        assert!((pair.together[0].hz() / lumped.together.hz() - 1.0).abs() < 1e-12 && (1.0 / pair.rocking[0].share / lumped.rocking.mass - 1.0).abs() < 1e-12 && pair.rocking[0].damping == lumped.rocking.damping);
        assert!((Modal::held(&pair.together) / lumped.together.stiffness - 1.0).abs() < 1e-12);
    }

    /*
        Tissue under no stress stores all a mode has in its shear: every own mode is damped at the tissue's ratio,
        the fold's or a layer's own. The fibres stressed, each mode by less than its tissue -- what the stress
        stores no tissue loses -- and never by nothing; and no loss moves a mode's frequency or its share. */
    #[test]
    fn an_own_mode_is_damped_where_its_tissue_is_strained() {
        let (shares, mut section) = mans();
        let taut = section.clone();
        for layer in &mut section.layers {
            layer.along = layer.slid;
        }
        let basis = Basis::of(&shares);
        let slack = basis.modal(&section, [0.15, 0.2]);
        assert!(slack.together.iter().all(|m| (m.damping - 0.15).abs() < 1e-10) && slack.rocking.iter().all(|m| (m.damping - 0.2).abs() < 1e-10), "{slack:?}");
        let mut lossier = section.clone();
        for layer in &mut lossier.layers {
            layer.damping = Some(0.37);
        }
        let own = basis.modal(&lossier, [0.15, 0.2]);
        for (a, b) in own.together.iter().zip(&slack.together).chain(own.rocking.iter().zip(&slack.rocking)) {
            assert!((a.damping - 0.37).abs() < 1e-10 && a.square == b.square && a.share == b.share, "{a:?} for {b:?}");
        }
        let stressed = basis.modal(&taut, [0.15, 0.15]);
        for mode in stressed.together.iter().chain(&stressed.rocking) {
            assert!(mode.damping > 0.0 && mode.damping < 0.15, "{mode:?}");
        }
    }
}
