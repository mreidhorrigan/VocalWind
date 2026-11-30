// The folds' tension law from measured larynges said for a size (src/v24/masses.rs MeasuredLaw; Titze & Story 2002's
// rules: research/VOCALWIND_DEEPER_MODELS.md, 1.6, "The tension law"): at strains across its reach, the cords' length,
// the two masses' thickness, the cover's mass, each mass's spring, the spring between them and the cover's lowest own
// frequency; and beside each, 2.4's law at that pitch -- its cords' length, its masses and its lower spring. TA lays
// the thyroarytenoid's activity (acoustics/tract.json foldsLaw.taActivity else). COVER lays the cover as measured on
// human covers (`measured`), or that with its fibres strung between the cartilages (`strung`), and then says the three
// masses' own modes at each strain and the one the cover moves in, the pitch's where strung.
//   cargo run --release --example v24_fold_law -- [SIZE 1.0] [ROWS 13] [TA|-] [COVER]
use musebots_vocaltract::v24::masses::{cover_mode, modes, Masses, MeasuredLaw, MASS_1, MASS_2, SPRING_K_1};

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
    if let Some(ta) = args.get(2).and_then(|x| x.parse().ok()) {
        law.ta = ta;
        law.tabulate();
    }
    let own = Masses::default();
    let (least, most) = law.strains();
    let (low, high) = law.reach();
    println!("the law for folds {size:.3} of the rules' man's: at rest {:.3} cm long, {:.3} cm thick, the mucosa {:.3} and the ligament {:.3} cm deep; strains {least:.3} to {most:.3}; it reaches {low:.1} to {high:.1} Hz", law.rest_length, law.rest_thickness, law.mucosa_depth, law.ligament_depth);
    println!("  strain   length  thickness (lower, upper)   mass     springs (lower, upper)    between     lowest   | 2.4's at that pitch: length   mass    lower spring");
    for i in 0..rows {
        let strain = least + (most - least) * i as f64 / (rows - 1) as f64;
        let c = law.cover(strain);
        let hz = c.lowest_hz();
        // (2.4's law at the same pitch, its statics by the size as a chorister's lengths go)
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
