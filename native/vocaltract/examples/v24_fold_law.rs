/*
    The folds' tension law from measured larynges said for a size (src/v24/masses.rs MeasuredLaw; Titze & Story 2002's
    rules: research/VOCALWIND_DEEPER_MODELS.md, 1.6, "The tension law"): at strains across its reach, the cords' length,
    the two masses' thickness, the cover's mass, each mass's spring, the spring between them and the cover's lowest own
    frequency; and beside each, 2.4's law at that pitch -- its cords' length, its masses and its lower spring. TA lays
    the thyroarytenoid's activity (acoustics/tract.json foldsLaw.taActivity else). COVER lays the cover as measured on
    human covers (`measured`), or that with its fibres strung between the cartilages (`strung`), and then says the three
    masses' own modes at each strain and the one the cover moves in, the pitch's where strung; or lumps the folds from
    their section's own modes (`section`, as the law is laid where it is stepped as one body with the air), and then
    says at each strain the two lumped modes, the pitch they sound at together, and the plate's two points' numbers;
    or says the section's own modes themselves (`modes`: research/VOCALWIND_DEEPER_MODELS.md 1.6, *The folds as their
    section's own modes*): at each strain, how stiffly each family holds its coordinate of the face against a standing
    push, and each family's lowest modes -- its frequency, its mass on the coordinate and its damping ratio.
      cargo run --release --example v24_fold_law -- [SIZE 1.0] [ROWS 13] [TA|-] [COVER] */
use musebots_vocaltract::v24::masses::{cover_mode, modes, Masses, MeasuredLaw, MASS_1, MASS_2, SPRING_K_1};
use musebots_vocaltract::v24::section::{Modal, Own};

/// How many of a family's lowest modes the example says.
const MODES_SAID: usize = 6;

// (2.4's law at the same pitch, its statics by the size as a chorister's lengths go)
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let size: f64 = args.first().and_then(|x| x.parse().ok()).unwrap_or(1.0);
    let rows: usize = args.get(1).and_then(|x| x.parse().ok()).unwrap_or(13);
    let mut law = MeasuredLaw::for_size(size);
    let cover = args.get(3).map(String::as_str);
    if matches!(cover, Some("measured" | "strung")) {
        law = law.with_the_cover_as_measured();
    }
    if cover == Some("strung") {
        law = law.strung_between_the_cartilages();
    }
    if matches!(cover, Some("section" | "modes")) {
        law = law.with_the_cover_as_measured().lumped_from_its_section();
    }
    if cover == Some("modes") {
        law = law.with_its_section_s_own_modes();
    }
    if let Some(ta) = args.get(2).and_then(|x| x.parse().ok()) {
        law.ta = ta;
        law.tabulate();
    }
    let own = Masses::default();
    let (least, most) = law.strains();
    let (low, high) = law.reach();
    if law.carries_own_modes() {
        println!("the law for folds {size:.3} of the rules' man's, their section's own modes: the thyroarytenoid at {:.3}; strains {least:.3} to {most:.3}", law.ta);
        println!("  strain   family: held against a standing push (dyn/cm), its modes in all | each of its lowest: Hz, g on the coordinate, damping ratio");
        let said = |family: &[Own]| family.iter().take(MODES_SAID).map(|m| format!("{:.1} {:.3} {:.3}", m.hz(), 1.0 / m.share, m.damping)).collect::<Vec<_>>().join("; ");
        for i in 0..rows {
            let strain = least + (most - least) * i as f64 / (rows - 1) as f64;
            let modal = law.modal_at(strain, law.ta, 1.0);
            println!("  {strain:+.3}  alike:   {:>7.0}, {:>2} | {}", Modal::held(&modal.together), modal.together.len(), said(&modal.together));
            println!("          rocking: {:>7.0}, {:>2} | {}", Modal::held(&modal.rocking), modal.rocking.len(), said(&modal.rocking));
        }
        return;
    }
    if law.is_sectioned() {
        println!("the law for folds {size:.3} of the rules' man's, lumped from their section's own modes: the thyroarytenoid at {:.3}; strains {least:.3} to {most:.3}; it reaches {low:.1} to {high:.1} Hz", law.ta);
        println!("  strain   moving alike, its damping     rocking, its damping          sounding | the two points' masses, between (g)   springs, between (dyn/cm)");
        for i in 0..rows {
            let strain = least + (most - least) * i as f64 / (rows - 1) as f64;
            let (l, c) = (law.lumped_at(strain, law.ta, 1.0), law.cover(strain));
            println!(
                "  {strain:+.3}  {:>7.1} Hz {:.4} g {:.3}  {:>7.1} Hz {:.4} g {:.3}  {:>7.1} Hz | {:.4} {:.4} {:+.4}   {:>8.0} {:>8.0} {:>+8.0}",
                l.together.hz(),
                l.together.mass,
                l.together.damping,
                l.rocking.hz(),
                l.rocking.mass,
                l.rocking.damping,
                l.sounding_hz(),
                c.mass[0],
                c.mass[1],
                c.between,
                c.spring[0],
                c.spring[1],
                c.coupling
            );
        }
        return;
    }
    println!("the law for folds {size:.3} of the rules' man's: at rest {:.3} cm long, {:.3} cm thick, the mucosa {:.3} and the ligament {:.3} cm deep; strains {least:.3} to {most:.3}; it reaches {low:.1} to {high:.1} Hz", law.rest_length, law.rest_thickness, law.mucosa_depth, law.ligament_depth);
    println!("  strain   length  thickness (lower, upper)   mass     springs (lower, upper)    between     lowest   | 2.4's at that pitch: length   mass    lower spring");
    for i in 0..rows {
        let strain = least + (most - least) * i as f64 / (rows - 1) as f64;
        let c = law.cover(strain);
        let hz = c.lowest_hz();
        let q = own.tension(hz * size);
        let (length, _) = own.length_and_thickness(q);
        println!(
            "  {strain:+.3}  {:.3} cm  {:.3} {:.3} cm   {:.4} g  {:>9.0} {:>9.0} dyn/cm  {:>7.0}  {hz:>7.1} Hz | {:>6.3} cm  {:.4} g  {:>9.0} dyn/cm",
            c.length,
            c.thickness[0],
            c.thickness[1],
            c.mass[0] + c.mass[1],
            c.spring[0],
            c.spring[1],
            c.coupling,
            length * size,
            (own.statics[MASS_1] + own.statics[MASS_2]) / q * size.powi(3),
            own.statics[SPRING_K_1] * q * size
        );
    }
    if cover.is_some() {
        println!("  strain   the three masses' own modes (Hz)      the one the cover moves in   the springs to the wall (lower, upper)");
        for i in 0..rows {
            let strain = least + (most - least) * i as f64 / (rows - 1) as f64;
            let (c, b) = (law.cover(strain), law.body_at(strain));
            let [first, second, third] = modes(&c, &b);
            println!("  {strain:+.3}  {first:>8.1} {second:>8.1} {third:>8.1}   {:>8.1} Hz   {:>9.0} {:>9.0} dyn/cm", cover_mode(&c, &b), c.strung[0], c.strung[1]);
        }
    }
}
