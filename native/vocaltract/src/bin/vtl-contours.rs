/*
    The engine's tract as VocalTractLab3D 1.0.2's solver takes a geometry (research/VOCALWIND_DEEPER_MODELS.md, 3.2): a
    speaker file, one of its shapes, the anatomy asked as vtl-stream takes it (none, the speaker's own; age,MONTHS,SEX;
    the thirteen measures; a singer's: src/v24/anatomy.rs), and each cross-section along the centre line written as the
    solver's file of contours (src/v24/exports.rs vtl3d_contours, vtl3d_geometry_text), for its driver to read
    (native/vocaltract/reference/vtl3d/vtl3d_transfer.cpp). The file holds the tract's one duct: not the nose (said
    where the shape's velum is open), nor the piriform fossae, which the engine lays beside the tube.
      vtl-contours BODY.speaker SHAPE OUT.csv [anatomy=...] [mended=1|0] [between=K]
    mended: 1, VocalTractLab's bugs mended, as the singer sings (the default); 0, its own. between: K more contours laid
    evenly between each two of the centre line's points (0, the default: its points' own). Answers on its standard
    output each section's areas, as JSON: {"sections": [[polygon, profiles, engine], ...] (cm^2: the polygon's own, the
    profiles' it is made from, and the engine's cross-section there, which it raises to a floor around the incisors and
    by the tongue's sides; null between the centre line's points), "points": [...] (each polygon's), "velum_cm2": the
    nasal port's area}. */
use musebots_vocaltract::v24::anatomy;
use musebots_vocaltract::v24::exports::{signed_area, vtl3d_geometry_text};
use musebots_vocaltract::v24::speaker::Speaker;

fn fail(e: impl std::fmt::Display) -> ! {
    eprintln!("vtl-contours: {e}");
    std::process::exit(1)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 3 {
        eprintln!("vtl-contours BODY.speaker SHAPE OUT.csv [anatomy=...] [mended=1|0] [between=K]");
        std::process::exit(2)
    }
    let option = |k: &str| args[3..].iter().find_map(|a| a.strip_prefix(&format!("{k}=")));
    let mended = match option("mended").unwrap_or("1") {
        "1" => true,
        "0" => false,
        x => fail(format!("mended={x}: 1 or 0")),
    };
    let between: usize = option("between").unwrap_or("0").parse().unwrap_or_else(|_| fail("between=K: a count"));
    let mut speaker = Speaker::read(&args[0]).unwrap_or_else(|e| fail(e));
    speaker.tract.mended = mended;
    speaker.glottis.mended = mended;
    if let Some(x) = anatomy::asked(option("anatomy").unwrap_or("none")).unwrap_or_else(|e| fail(e)) {
        x.lay_on(&mut speaker);
    }
    let mut tract = speaker.tract.clone();
    let Some((_, shape)) = tract.shapes.iter().find(|(name, _)| *name == args[1]).cloned() else {
        let names: Vec<&str> = tract.shapes.iter().map(|(name, _)| name.as_str()).collect();
        fail(format!("no shape {} in {} ({})", args[1], args[0], names.join(", ")))
    };
    tract.calculate(&shape);
    let contours = tract.vtl3d_contours(between).unwrap_or_else(|e| fail(e));
    std::fs::write(&args[2], vtl3d_geometry_text(&contours)).unwrap_or_else(|e| fail(format!("{}: {e}", args[2])));
    let sections: Vec<String> = contours
        .iter()
        .map(|c| {
            let engine = c.centre_line_point.map_or("null".to_string(), |i| tract.cross_section[i].area.to_string());
            format!("[{},{},{engine}]", signed_area(&c.polygon), c.profile_area_cm2)
        })
        .collect();
    let points: Vec<String> = contours.iter().map(|c| c.polygon.len().to_string()).collect();
    if tract.nasal_port_area_cm2 > 0.0 {
        eprintln!("vtl-contours: {}'s velum open ({} cm^2): the file has no nose", args[1], tract.nasal_port_area_cm2);
    }
    println!("{{\"sections\":[{}],\"points\":[{}],\"velum_cm2\":{}}}", sections.join(","), points.join(","), tract.nasal_port_area_cm2);
}
