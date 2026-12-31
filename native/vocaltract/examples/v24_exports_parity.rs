/*
    The port's tract written out (src/v24/exports.rs) against VocalTractLab 2.4's own (reference/v24_exports_parity.cpp):
    the same speaker, each of its shapes in order made, and the same files -- the cross-sections, the contour as text and
    drawn, with its centre line and cuts and without, each surface of the tract's mesh as a mesh and the tract's mesh
    one-sided with its materials -- compared with the reference's byte for byte, and the cuts across the centre line at
    the same positions compared to the bit.
      cargo run --release --example v24_exports_parity -- JD2.speaker DIR */
use musebots_vocaltract::v24::exports::{mesh_material_names, mesh_materials, surface_mesh};
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tract::{EPIGLOTTIS, LEFT_COVER, LOWER_COVER, LOWER_LIP, LOWER_TEETH, TONGUE, UPPER_COVER, UPPER_LIP, UPPER_TEETH, UVULA};

/**
    The cuts' positions, as the reference takes them: this many even steps along the centre line, and this far before
    and beyond it (cm). */
const CUT_STEPS: usize = 40;
const CUT_OUTSIDE_CM: f64 = 1.0;
/// The surfaces of the tract's mesh, each written as a mesh of its own (as the reference takes them).
const MESH_SURFACES: [usize; 10] = [TONGUE, UPPER_TEETH, LOWER_TEETH, UPPER_LIP, LOWER_LIP, UPPER_COVER, LOWER_COVER, LEFT_COVER, EPIGLOTTIS, UVULA];

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if compare(&args).is_err() { std::process::exit(1); }
}

pub(crate) fn compare(args: &[String]) -> Result<(usize, usize, usize), ()> {
    let sp = Speaker::read(&args[0]).expect("speaker");
    let dir = std::path::Path::new(&args[1]);
    let mut tract = sp.tract.clone();
    let shapes = tract.shapes.clone();
    let (mut files, mut bytes, mut parted) = (0usize, 0usize, Vec::<String>::new());
    let mut cuts = Vec::<f64>::new();
    for (s, (_, v)) in shapes.iter().enumerate() {
        tract.calculate(v);
        let mut made = vec![
            ("cross-sections.txt".to_string(), tract.cross_sections_text()),
            ("contour.txt".to_string(), tract.tract_contour_text()),
            ("contour.svg".to_string(), tract.tract_contour_svg(true, true)),
            ("plain.svg".to_string(), tract.tract_contour_svg(false, false)),
        ];
        for k in MESH_SURFACES {
            made.push((format!("surface-{k}.obj"), surface_mesh(&tract.surface[k], &tract.surface_normals(k))));
        }
        let (material, named) = mesh_material_names(&format!("{}/{s}-tract.obj", dir.display()));
        assert_eq!(material, format!("{}/{s}-tract.mtl", dir.display()), "the materials' file beside the mesh");
        made.push(("tract.obj".to_string(), tract.tract_mesh(&named)));
        made.push(("tract.mtl".to_string(), mesh_materials()));
        for (name, ours) in made {
            let file = dir.join(format!("{s}-{name}"));
            let theirs = std::fs::read(&file).unwrap_or_else(|e| panic!("the reference's {}: {e}", file.display()));
            files += 1;
            bytes += theirs.len();
            if theirs != ours.as_bytes() {
                let theirs = String::from_utf8_lossy(&theirs);
                let line = ours.lines().zip(theirs.lines()).position(|(a, b)| a != b);
                parted.push(match line {
                    Some(l) => format!("{s}-{name}, line {}: here {:?}, there {:?}", l + 1, ours.lines().nth(l).unwrap_or(""), theirs.lines().nth(l).unwrap_or("")),
                    None => format!("{s}-{name}: {} bytes here, {} there", ours.len(), theirs.len()),
                });
            }
        }
        let length = tract.center_line_length;
        let mut at = vec![-CUT_OUTSIDE_CM];
        at.extend((0..=CUT_STEPS).map(|k| length * k as f64 / CUT_STEPS as f64));
        at.extend(tract.center_line.iter().map(|c| c.pos));
        at.push(length + CUT_OUTSIDE_CM);
        for pos in at {
            let (p, n) = tract.cut_vector(pos);
            cuts.extend([pos, p.x, p.y, n.x, n.y]);
        }
    }
    let theirs: Vec<f64> = std::fs::read(dir.join("cuts.f64")).expect("the reference's cuts").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let same = if theirs.len() == cuts.len() { cuts.iter().zip(&theirs).filter(|(a, b)| a.to_bits() == b.to_bits()).count() } else { 0 };
    println!(
        "v24_exports_parity: {} shapes; {} of {} files identical to 2.4's byte for byte ({} bytes); {} of {} cut values identical{}{}",
        shapes.len(),
        files - parted.len(),
        files,
        bytes,
        same,
        cuts.len(),
        if theirs.len() != cuts.len() { format!(" ({} in the reference)", theirs.len()) } else { String::new() },
        if parted.is_empty() { String::new() } else { format!(" -- the first parted: {}", parted[0]) }
    );
    if !parted.is_empty() || same != cuts.len() || theirs.len() != cuts.len() {
        return Err(());
    }
    Ok((shapes.len(), files, cuts.len()))
}
