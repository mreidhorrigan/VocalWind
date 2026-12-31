/*
    The parity check's port side for VocalTractLab 2.4's virtual EMA points (src/v24/ema.rs): what
    reference/v24_ema_parity.cpp writes -- each surface's range of indices; then on the speaker's /a/, /i/ and /u/ (its
    velum half open) the default points' and each surface's tried points' x, y and z -- made by the port in the same
    order, every value held to the C++'s bit for bit; then a gestural score's traces of the default points, written by
    the port, its text held to the C++'s byte for byte, and how far the points moved in it.
      cargo run --release --example v24_ema_parity -- JD2.speaker score.ges values.f64 traces.txt ours.txt */
use musebots_vocaltract::v24::ema::{self, EmaPoint, EMA_SURFACES};
use musebots_vocaltract::v24::gestural::GesturalScore;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tract::{NUM_PARAMS, VO};

/// The shapes and their velum (-1: the shape's own), as the C++ harness has them.
const SHAPES: [(&str, f64); 3] = [("a", -1.0), ("i", -1.0), ("u", 0.5)];
/**
    The indices tried on each surface beyond its own, as the C++ harness has them: one before its least and five past
    its greatest. */
const BEFORE: i32 = 1;
const PAST: i32 = 5;

/// The C++'s values, read in order, and how many of the port's are the same to the bit; the first that is not.
struct Check {
    reference: Vec<f64>,
    at: usize,
    same: usize,
    first: Option<(String, f64, f64)>,
}

impl Check {
    fn put(&mut self, ours: f64, what: impl Fn() -> String) {
        let theirs = self.reference.get(self.at).copied().unwrap_or(f64::NAN);
        if ours.to_bits() == theirs.to_bits() {
            self.same += 1;
        } else if self.first.is_none() {
            self.first = Some((what(), ours, theirs));
        }
        self.at += 1;
    }
}

// How far each point went from where it began, the farthest of them (cm): a trace that moves, not one standing.
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if compare(&args).is_err() { std::process::exit(1); }
}

pub(crate) fn compare(args: &[String]) -> Result<(usize, usize, f64), ()> {
    assert!(args.len() == 5, "usage: v24_ema_parity speaker score.ges values.f64 traces.txt ours.txt");
    let speaker = Speaker::read(&args[0]).expect("speaker");
    let mut vt = speaker.tract.clone();
    let reference: Vec<f64> = std::fs::read(&args[2]).expect("the C++'s values").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let mut check = Check { reference, at: 0, same: 0, first: None };

    let mut tried = ema::default_ema_points();
    for s in EMA_SURFACES {
        let (least, greatest) = vt.ema_surface_vertex_range(s);
        check.put(least as f64, || format!("{s:?}'s least index"));
        check.put(greatest as f64, || format!("{s:?}'s greatest index"));
        for i in [least - BEFORE, least, (least + greatest) / 2, greatest, greatest + PAST] {
            tried.push(EmaPoint { name: "tried".to_string(), surface: s, vertex_index: i });
        }
    }
    for (shape, velum) in SHAPES {
        let mut p: [f64; NUM_PARAMS] = vt.shape(shape).expect("a shape");
        if velum > -1.0 {
            p[VO] = velum;
        }
        vt.calculate(&p);
        for (k, point) in tried.iter().enumerate() {
            let q = vt.ema_point_coord(point);
            for (axis, v) in [("x", q.x), ("y", q.y), ("z", q.z)] {
                check.put(v, || format!("/{shape}/, point {k} ({} on {:?} at {}), {axis}", point.name, point.surface, point.vertex_index));
            }
        }
    }
    assert_eq!(check.at, check.reference.len(), "the C++ wrote {} values, the port {}", check.reference.len(), check.at);

    let (score, _) = GesturalScore::parse(&std::fs::read_to_string(&args[1]).expect("score")).expect("a gestural score");
    let points = ema::default_ema_points();
    let mut ours = Vec::new();
    ema::gestural_score_to_ema_trajectories(&score, &mut vt, &speaker.glottis, &points, &mut ours).expect("written");
    std::fs::write(&args[4], &ours).expect("the port's traces written");
    let theirs = std::fs::read(&args[3]).expect("2.4's traces");
    let lines = ours.iter().filter(|&&b| b == b'\n').count();
    let text = if ours == theirs {
        format!("identical to 2.4's, {lines} lines, {} bytes", ours.len())
    } else {
        let line = ours.split(|&b| b == b'\n').zip(theirs.split(|&b| b == b'\n')).position(|(a, b)| a != b);
        format!("not 2.4's ({} bytes against {}; first different line {})", ours.len(), theirs.len(), line.map(|l| (l + 1).to_string()).unwrap_or("past the shorter's end".into()))
    };
    let rows: Vec<Vec<f64>> = String::from_utf8_lossy(&ours).lines().skip(1).map(|l| l.split_whitespace().map(|v| v.parse().expect("a number")).collect()).collect();
    let farthest = (0..points.len())
        .map(|k| rows.iter().map(|r| (r[1 + 2 * k] - rows[0][1 + 2 * k]).hypot(r[2 + 2 * k] - rows[0][2 + 2 * k])).fold(0.0, f64::max))
        .fold(0.0, f64::max);

    println!("v24_ema_parity: {} of {} values identical; the traces' text {text}; the points moved up to {farthest:.3} cm", check.same, check.at);
    if let Some((what, ours, theirs)) = check.first {
        println!("v24_ema_parity: first difference at {what}: {ours:e} against the C++'s {theirs:e}");
        return Err(());
    }
    if ours != theirs {
        return Err(());
    }
    Ok((check.at, lines, farthest))
}
