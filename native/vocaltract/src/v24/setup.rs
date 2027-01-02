/*
    A speaker's body and larynx as a program's key=value settings ask them, laid alike by every program that sings it --
    vtl-stream, vtl-say and vtl-sing, and so the program on its own (research/VOCALWIND_STANDALONE_PLAN.md) -- and
    VocalWind's acoustics built on them as each builds them; each refusal said in the program's own name
    (research/RESEARCH_BACKLOG.md, "A reading and a phrase on the offline singer's body sung without its switches"). A
    setting given again holds over the one before it, as the acoustics' switches do: a trial's over a tool's own. */

use super::anatomy::{self, NUM_ANATOMY_PARAMS};
use super::gestural::{Curves, GesturalScore};
use super::glottis::{Glottis2025, SoftEnd, SungFolds, FLUTTER, LOWER_END_X, REST_F0, REST_LENGTH as FOLDS_LENGTH, UPPER_END_X};
use super::masses::{Folds, MeasuredLaw, Muscles, PitchHold, PitchMap, OWN_STATICS, REST_LENGTH};
use super::passive::PassiveModel;
use super::speaker::Speaker;
use super::synth::Synthesizer;
use super::tds::Options;
use super::tract::VocalTract;
use super::tube::{Airways, Fossae};
#[cfg(test)]
use super::tube::Pocket;
use crate::fold_law::FoldLaw;

/// The value last given for `key` (with its `=`).
fn last<'a>(args: &'a [String], key: &str) -> Option<&'a str> {
    args.iter().rev().find_map(|a| a.strip_prefix(key))
}

/**
    The folds moved by the air, as asked (research/VOCALWIND_DEEPER_MODELS.md 1.4 to 1.10).

    `on`: masses=1, centred, exact or classical: the speaker file's "Triangular glottis" laid on its glottis, its masses,
    its shapes and its controls' neutral values, the folds the file's (v24::speaker::Triangular::lay_on); masses=0,
    the glottis laid by a formula, by default. 2.4's alone.

    `centred`: `masses=centred`: the same masses stepped centred (Masses::step_centred, 1.5), where 1 steps them as 2.4 does.

    `exact`: `masses=exact`: centred, and as one body with the air (Masses::step_exchange, 1.10).

    `classical`: `masses=classical`: VocalTractLab's classical two-mass model in the triangular glottis's place, its edges
    parallel -- v24::two_mass::TwoMass, the triangular one's witness (5): the speaker's triangular shapes and
    controls, the model's own man's folds, stepped as VocalTractLab steps it. Its pitch is neither held nor mapped,
    and the triangular glottis's experiments are not its.

    `wave`: With masses=exact, the last film between the folds laid by the wave law (Masses::wave, 1.10, *The wave law*:
    the better, its free pitch within 2 cents of the told at 196 Hz where the film's designed area sang 27 to 167
    under, its books as exact); `film=area`, that area, to measure against. Without masses=exact there is no film
    to lay, and only `film=area` is taken.

    `escape`: With the wave law, `inertia=escape`: the squeezed air's own inertia laid by its share too, laid again each step
    passively (Masses::escape: the inferior, M01's 120 Hz unsteady with it and the other notes 3 to 21 cents
    sharper).

    `plate`: With the wave law and without the escape law, the glottis's air on the paper's plate by default (Masses::plate;
    research/VOCALWIND_DEEPER_MODELS.md 1.6, *Its design*): one straight medial surface through the two masses, the
    better as measured on 28 November 2026 -- its voice types sounding under 2.5 times people's lung pressure at 28
    of 30 notes where the steps' did at 21, its folds swinging within a wider gap with more breath where the steps'
    did not, its voice arriving sooner at every breath though at the manner's later than at less (*Measured behind
    `medial=plate`*); `medial=steps`, the two even sections, to measure against.

    `held`: `pitchhold=1`: the pitch their tension law is told moved, at each of their own cycles' ends, by its error against
    the pitch asked (v24::masses::PitchHold, 1.6); told the pitch asked by default.

    `pitch_map`: `pitchmap=`: the pitch they are told, measured for the body (v24::masses::PitchMap, 1.6 (a)); none by default.

    `law`: `tension=measured`: the law from measured larynges in 2.4's place (v24::masses::MeasuredLaw, Titze & Story
    2002's rules), laid for the folds' size, which the speaker's file carries in its cords' length -- the paper's
    three masses, the cover's two on its body (true); `tension=cover`, its cover alone on a body held still (false).
    With `:TA[:LC[:LOWER:UPPER[:BODY[:MUCOSA]]]]`, an experiment's: the law laid at another activity of the
    thyroarytenoid, and of the lateral cricoarytenoid, than configuration's, with other damping ratios for its two
    masses and its body, and with another reading of the strain at which the mucosa's stress begins its exponential
    part (the paper's Table I prints 0.35, its other rows carry a sign there).

    `cover_measured`: The cover's tissue as measured on human covers (MeasuredLaw::cover_measured: its fibres' stress and its shear
    modulus, in the place of the paper's Table I's row for its mucosa and of its 500 Pa), with the paper's own
    damping (MeasuredLaw::with_the_cover_as_measured): tension=measured's own since 24 November 2026, the better
    of the two on every measure taken (research/VOCALWIND_DEEPER_MODELS.md 1.6, *The cover as measured*);
    `covertissue=table` keeps that row, as built before; `covertissue=measured` asks it of tension=cover too.

    `paper_contact`: The folds' contact as the paper's own model has it (Masses::paper_contact: no contact spring nor damping where
    they meet, each mass's closed part pressed by the mean of the pressures below and above; 1.6, *The authors' own
    code*): with tension=measured and the cover as measured, its own -- it presses the closed part with 0.8 to 1.3
    times the lungs' pressure where 2.4's contact spring, three times each stiff spring, presses with 1.5 to 2.2
    and folds are measured to meet at 0.5 to 1 (1.10) -- and `closure=spring` asks 2.4's; with the table's row
    2.4's, and `closure=paper` asks the paper's.

    `strung_to_wall`: The cover's fibres strung between the cartilages (MeasuredLaw::strung_to_wall: each of its masses' string term
    a spring of its own to the wall, where the paper's lumping lays it in the spring to the body; 1.6, *The cover's
    fibres strung between the cartilages*): `fibres=cartilages`, with tension=measured; `fibres=body` the paper's
    lumping.

    `sectioned`: The folds lumped from their section's own modes (MeasuredLaw::lumped_from_its_section; src/v24/section.rs;
    1.6, *The lumping from the section's own modes*): tension=measured's own with the cover as measured where the
    folds and the air are stepped as one body (masses=exact), the only stepping that takes the mass its two points
    share -- no setting of its own: there it took the place of the rules' three masses, which sounded a speaker's
    onset 4 to 8 semitones over its pitch (research/VOCALWIND_DEEPER_MODELS.md 1.6, *Measured on the engine*).
    Stepped centred the folds are the rules' three masses, as the authors' code has them; and with
    `fibres=cartilages`, that experiment's.

    `own_modes`: `modes=own`: the folds carrying their section's own modes, every one of each family
    (MeasuredLaw::with_its_section_s_own_modes; 1.6, *The folds as their section's own modes*), where they are
    lumped from their section (`sectioned`); `modes=lumped`, the two lumped modes, one a family.

    `wedged`: `section=measured`: in that rectangle's place the folds' section as MRI measures it, the air on every face of
    it and every motion that answers the air (MeasuredLaw::with_its_section_as_measured; src/v24/wedge.rs,
    src/v24/face.rs; 1.6, *The fold's own section*); `section=block` the rectangle.

    `muscles`: `muscles=`: each note's thyroarytenoid and lateral cricoarytenoid activities by the pitch asked and the
    register, found for the body on the engine (v24::masses::Muscles; 1.6, *Each note's muscles*), with
    tension=measured: the law reads its strain at the first and lays the folds' rest by both (the paper's eqs. 62
    and 63) in the place of the speaker's modal shape's. None by default: the law's two activities, the register's
    share of the first, and the speaker's shapes.

    `muscles_of`: `muscles=NAME`: those found for a body of voices/voice-muscles.json, from its folds' own rest pitch, and with them what
    the tension is told at each pitch (crate::muscles `File::lay_on`): a singer's as a reader's are laid.

    `margin_radiates`: `margin=radiating`: the upper margin's wave carried off (MeasuredLaw::margin_radiates; 1.6, *The upper
    margin's wave carried off*), with tension=measured on the rules' three masses (stepped centred, or with
    `fibres=cartilages`: lumped from the section's modes the folds have no third mass to carry it to);
    `margin=free` the paper's plate, which ends there.

    `paced`: The folds' strain paced (Masses::paced: a state of their own, moving toward the law's no faster than their
    muscles move them; research/VOCALWIND_SPEAKING.md 17, *The model's clicks*): `posture=paced`, with a law, its
    own; `posture=instant`, the law's at once, as built before. */
#[derive(Clone, Default)]
pub struct Masses {
    pub on: bool,
    pub centred: bool,
    pub exact: bool,
    pub classical: bool,
    pub wave: bool,
    pub escape: bool,
    pub plate: bool,
    pub held: bool,
    pub pitch_map: Option<PitchMap>,
    pub law: Option<(bool, Vec<f64>)>,
    pub cover_measured: bool,
    pub paper_contact: bool,
    pub strung_to_wall: bool,
    pub sectioned: bool,
    pub own_modes: bool,
    pub wedged: bool,
    pub muscles: Option<Muscles>,
    pub muscles_of: Option<String>,
    pub margin_radiates: bool,
    pub paced: bool,
}

/// The folds moved by the air as `args` ask, each setting checked against the others.
/*
    (the plate's column carries no squeezed air's own inertia: its energy is the edge's momentum's alone)

    (The paper's contact presses a closed part with the mean of the pressures below and above it, a push that
    no air's energy pays for: where the folds and the air are one body, masses=exact, the contact is its spring's.)

    (masses=exact: the folds' push is the passive core's energy's own change, its glottis's edge's momentum held --
    with the boundary layer's thermal half too, the airways as measured among them: 1.10.) */
pub fn masses_asked(args: &[String]) -> Result<Masses, String> {
    let asked = last(args, "masses=");
    let (on, centred) = match asked {
        None | Some("0") => (false, false),
        Some("1") | Some("classical") => (true, false),
        Some("centred") | Some("exact") => (true, true),
        Some(other) => return Err(format!("masses={other}: 0, 1, centred, exact or classical")),
    };
    let (exact, classical) = (asked == Some("exact"), asked == Some("classical"));
    let wave = match last(args, "film=") {
        None => exact,
        Some("area") => false,
        Some("wave") if exact => true,
        Some(other) => return Err(format!("film={other}: area, or wave with masses=exact")),
    };
    let escape = match last(args, "inertia=") {
        None => false,
        Some("escape") if wave => true,
        Some(other) => return Err(format!("inertia={other}: escape, with masses=exact and the wave law")),
    };
    let plate = match last(args, "medial=") {
        None => wave && !escape,
        Some("steps") => false,
        Some("plate") if wave && !escape => true,
        Some(other) => return Err(format!("medial={other}: steps, or plate with masses=exact and the wave law, the squeezed air's own inertia left out (not inertia=escape)")),
    };
    let held = match last(args, "pitchhold=") {
        None | Some("0") => false,
        Some("1") if on => true,
        Some(other) => return Err(format!("pitchhold={other}: 0, or 1 with the masses (masses=1, centred or exact)")),
    };
    let pitch_map = match last(args, "pitchmap=") {
        None => None,
        Some(_) if !on => return Err("pitchmap= is the masses' (masses=1, centred or exact)".to_string()),
        Some(text) => Some(PitchMap::parse(text).map_err(|e| format!("pitchmap: {e}"))?),
    };
    let tension = last(args, "tension=");
    let law = match tension.filter(|t| ["measured", "cover"].iter().any(|kind| t == kind || t.strip_prefix(kind).is_some_and(|rest| rest.starts_with(':')))) {
        None => None,
        Some(t) => {
            let numbers: Option<Vec<f64>> = t.split(':').skip(1).map(|x| x.parse::<f64>().ok().filter(|v| v.is_finite())).collect();
            let Some(numbers) = numbers else {
                return Err(format!("tension={t}: measured or cover, or either with :TA[:LC[:LOWER:UPPER[:BODY[:MUCOSA]]]], the activities, the damping ratios and the mucosa's second strain numbers"));
            };
            Some((t.starts_with("measured"), numbers))
        }
    };
    let on_body = law.as_ref().is_some_and(|(body, _)| *body);
    if law.is_some() && !on {
        return Err("tension= is the masses' (masses=1, centred or exact)".to_string());
    }
    if on_body && !centred {
        return Err("tension=measured lays the paper's three masses, which are stepped centred or as one body with the air (masses=centred, masses=exact); tension=cover, its cover alone on a body held still, is stepped as the masses otherwise are".to_string());
    }
    if let Some(other) = tension.filter(|_| law.is_none()) {
        return Err(format!("tension={other}: measured (the law from measured larynges, its three masses) or cover (its cover on a body held still); 2.4's where neither is asked"));
    }
    let cover_measured = match last(args, "covertissue=") {
        None => on_body,
        Some("table") if law.is_some() => false,
        Some("measured") if law.is_some() => true,
        Some(other) => return Err(format!("covertissue={other}: table or measured, with tension=measured or tension=cover")),
    };
    let paper_contact = match last(args, "closure=") {
        None => on_body && cover_measured && !exact,
        Some("paper") if on_body && exact => return Err("closure=paper presses the folds' closed part with a pressure no air's energy pays for: with masses=exact their contact is its spring's (closure=spring)".to_string()),
        Some("paper") if on_body => true,
        Some("spring") if on_body => false,
        Some(other) => return Err(format!("closure={other}: paper or spring, with tension=measured")),
    };
    let strung_to_wall = match last(args, "fibres=") {
        None => false,
        Some("cartilages") if on_body => true,
        Some("body") if on_body => false,
        Some(other) => return Err(format!("fibres={other}: cartilages or body, with tension=measured")),
    };
    let sectioned = on_body && cover_measured && exact && !strung_to_wall;
    let own_modes = match last(args, "modes=") {
        None | Some("lumped") => false,
        Some("own") if sectioned => true,
        Some(other) => return Err(format!("modes={other}: own or lumped, where the folds are lumped from their section (masses=exact tension=measured)")),
    };
    let wedged = match last(args, "section=") {
        None | Some("block") => false,
        Some("measured") if sectioned && plate && !own_modes => true,
        Some(other) => return Err(format!("section={other}: measured or block, where the folds are laid from their section (masses=exact tension=measured) on the wave law's plate, their modes the section's own")),
    };
    let asked_muscles = last(args, "muscles=");
    let muscles_of = asked_muscles.filter(|text| on_body && *text != "none" && !text.contains(':')).map(str::to_string);
    let muscles = match asked_muscles {
        None | Some("none") => None,
        Some(_) if muscles_of.is_some() => None,
        Some(_) if !on_body => return Err("muscles= is the law from measured larynges' (tension=measured)".to_string()),
        Some(text) => Some(Muscles::parse(text).map_err(|e| format!("muscles: {e}"))?),
    };
    let margin_radiates = match last(args, "margin=") {
        None => false,
        Some("radiating") if on_body && !sectioned => true,
        Some("free") if on_body => false,
        Some("radiating") if sectioned => return Err("margin=radiating is the rules' three masses' (masses=centred, or fibres=cartilages): stepped as one body with the air the folds are lumped from their section's own modes".into()),
        Some(other) => return Err(format!("margin={other}: radiating or free, with tension=measured")),
    };
    let paced = match last(args, "posture=") {
        None => law.is_some(),
        Some("paced") if law.is_some() => true,
        Some("instant") if law.is_some() => false,
        Some(other) => return Err(format!("posture={other}: paced or instant, with tension=measured or tension=cover")),
    };
    if classical && (held || pitch_map.is_some() || law.is_some()) {
        return Err("masses=classical takes none of pitchhold=, pitchmap= and tension=, the triangular glottis's".to_string());
    }
    if exact && (PassiveModel::acoustics(args).is_none() || last(args, "velocity=") == Some("0")) {
        return Err("masses=exact steps the folds and the air as one body on the passive core (acoustics=vocalwind or vocalfork), its glottis's velocity held (not velocity=0)".to_string());
    }
    Ok(Masses { on, centred, exact, classical, wave, escape, plate, held, pitch_map, law, cover_measured, paper_contact, strung_to_wall, sectioned, own_modes, wedged, muscles, muscles_of, margin_radiates, paced })
}

/** The triangular model adds the same three tones to every shape. A measured
larynx starts with the score's pitch alone. A later manner, phrase or live
control can still request flutter. Preserve the unmodified 2.4 model. */
fn unmodulated(glottis: &mut Glottis2025) {
    let control = &mut glottis.control[FLUTTER];
    control.neutral = 0.0;
    control.x = 0.0;
    for (_, shape) in &mut glottis.shapes {
        shape[FLUTTER] = 0.0;
    }
}

/// The anatomy's measures as the speaker's file has them and as laid (v24::anatomy::ANATOMY_PARAMS).
pub struct Laid {
    pub own: [f64; NUM_ANATOMY_PARAMS],
    pub now: [f64; NUM_ANATOMY_PARAMS],
}

/**
    A speaker's body laid as `args` ask, in this order: the piriform fossae (`fossa=`, tube.rs `Fossae::asked`), the laryngeal
    ventricle (`ventricle=VOLUME_CM3`), the epilarynx widened (`epilarynx=FACTOR`), the subglottal system's length
    (`subglottal=LENGTH_CM`), the airways below the glottis (`airways=duct|men|women`), its anatomy (`anatomy=`), the
    folds moved by the air (`masses`, on the "Triangular glottis" of its file, `file`; `vocal-folds=`, src/v24/masses/folds.rs
    `Folds::asked`: a person's own measures, its rest pitch then theirs) and the lower tract (`lower-tract=TYPE`). Its mended flags are the caller's, set before. */
/*
    (The piriform fossae laid as measured, the two, in place of the speaker file's one: voices/speakers.json `fossae`,
    weighed by its blend; sing-score.mjs --fossa measured.)

    (The laryngeal ventricle, where asked: 2.4's larynx has none. A body's fitted one, voices/speakers.json
    `ventricle`, weighed by its blend; sing-score.mjs --ventricle fitted.)

    (The epilarynx widened, for an experiment: its sections from the folds to the piriform fossae's opening, some 0.3
    to 0.6 cm2 in 2.4's speakers, times FACTOR, where singers' measure some 0.26 of the hypopharynx 1 cm above it and
    2.4's 0.05 to 0.16 (A. Mainka et al. 2015, PLoS ONE 10(7), e0132241, doi:10.1371/journal.pone.0132241):
    research/RESEARCH_BACKLOG.md, "The folds moved by the air pinned under a resonance".)

    (The subglottal system's length, in place of the speaker file's `subglottal_cavity`: 2.4's trachea, one duct,
    laid over it (src/v24/tube.rs); people's effective lengths 19.5 cm for men and 16.0 for women, measured through
    the lips (N. Hanna, J. Smith & J. Wolfe 2018, JASA 143(5), 2639-2650, doi:10.1121/1.5033330), and a short one,
    for checks, to move its resonances out of the voice's range: research/RESEARCH_BACKLOG.md, "The subglottal
    system's first resonance low, its peaks several times people's".)

    (The airways below the glottis: 2.4's one duct, the speaker file's subglottal cavity long (the default), or the
    airways as measured, E. R. Weibel's symmetric tree to its tenth generation, men's or women's, their own length and
    their walls' own tissues (acoustics/tract.json `airways`, src/v24/tube.rs airway_tree). Laid on the passive core
    alone, losing through its boundary layer's branches; adults' airways, an age's not yet laid: research/
    RESEARCH_BACKLOG.md, "The subglottal system's first resonance low".)

    (Its anatomy: none -- the speaker's own --, age,MONTHS,male|female, the thirteen measures, or singer and a
    chorister's thirteen, unheld by 2.4's ranges: src/v24/anatomy.rs, src/singers.rs. An age lays its folds with its
    tract: their length and rest pitch as children's were measured.)

    (The masses after the anatomy: an age's or a singer's tract. Under the law from measured larynges the folds are of
    the body's own length at rest, a speaker's, a singer's and an age's alike (its glottis's `rest_length`), every other
    static of theirs by that size (src/singers.rs masses_statics): a file's own masses are one man's in all three of
    2.4's speakers, and are kept only where 2.4's law lays them.)

    (the modal shape's rest, which the law's own posture stands in the place of where the law lays the folds)

    (The lower tract laid as the voice type's was fitted: the larynx tube widened to its exit as singers' is, each
    shape's larynx height, tongue root and (a vowel's) tongue body moved as the type's fitted vowels nearest it were
    (src/lower_tract.rs lay, voices/lower-tract.json); on the anatomy, as the fit was made. 2.4's larynx narrowing to
    its exit where none is asked.)

    (each hiss's passage as people's flow and pressure give it, where the folds are moved by the air: src/hisses.rs) */
pub fn lay_body(speaker: &mut Speaker, args: &[String], masses: &Masses, file: &str) -> Result<Laid, String> {
    if let Some(asked) = last(args, "fossa=") {
        speaker.tract.anatomy.fossae = Fossae::asked(asked)?;
        if matches!(speaker.tract.anatomy.fossae, Fossae::Two(_)) && PassiveModel::acoustics(args).is_none() {
            return Err("the piriform fossae as two pockets are laid on the passive core (acoustics=vocalwind or vocalfork)".to_string());
        }
    }
    if let Some(asked) = last(args, "ventricle=") {
        match asked.parse::<f64>() {
            Ok(v) if v >= 0.0 => speaker.tract.anatomy.ventricle_cm3 = v,
            _ => return Err("ventricle=VOLUME_CM3".to_string()),
        }
    }
    if let Some(asked) = last(args, "epilarynx=") {
        match asked.parse::<f64>() {
            Ok(v) if v > 0.0 => speaker.tract.anatomy.epilarynx_widened = Some(v),
            _ => return Err("epilarynx=FACTOR".to_string()),
        }
    }
    if let Some(asked) = last(args, "subglottal=") {
        match asked.parse::<f64>() {
            Ok(v) if v > 0.0 => speaker.tract.anatomy.subglottal_cavity_length_cm = v,
            _ => return Err("subglottal=LENGTH_CM".to_string()),
        }
    }
    let airways = match last(args, "airways=") {
        None => Airways::Duct,
        Some(asked) => Airways::named(asked).ok_or_else(|| "airways=duct|men|women".to_string())?,
    };
    if airways != Airways::Duct {
        let core = PassiveModel::acoustics(args);
        let losses = core.as_ref().and_then(|a| a.iter().rev().find_map(|a| a.strip_prefix("losses=")).map(str::to_string));
        if core.is_none() || losses.is_some_and(|l| !matches!(l.as_str(), "fitted" | "zk" | "viscous")) {
            return Err("the airways as measured are laid on the passive core (acoustics=vocalwind, or vocalfork with losses=fitted, zk or viscous)".to_string());
        }
        if args.iter().any(|a| a.starts_with("subglottal=")) {
            return Err("the airways as measured have their own length; subglottal= is 2.4's duct's".to_string());
        }
    }
    speaker.tract.anatomy.airways = airways;
    let own = anatomy::of(&speaker.tract);
    let x = anatomy::asked(last(args, "anatomy=").unwrap_or("none"))?;
    if airways != Airways::Duct && x.as_ref().and_then(|x| x.age).is_some_and(|(years, _)| years < crate::children::measured().formants.adult_years) {
        return Err("the airways as measured are adults'; a child's are not yet laid (airways=duct)".to_string());
    }
    let now = match x {
        Some(x) => x.lay_on(speaker),
        None => own,
    };
    if masses.on {
        let Some(triangular) = &speaker.triangular else {
            return Err(format!("masses: {file} has no Triangular glottis"));
        };
        triangular.lay_on(&mut speaker.glottis);
        if masses.law.is_some() {
            unmodulated(&mut speaker.glottis);
        }
        if masses.classical {
            speaker.glottis.attach_classical(super::two_mass::TwoMass::default());
        }
        let modal_rest = speaker.glottis.shape("modal").map(|shape| [shape[LOWER_END_X], shape[UPPER_END_X]]);
        let own = MeasuredLaw::size_of(speaker.glottis.statics[FOLDS_LENGTH].x);
        let folds = last(args, "vocal-folds=").map(|asked| Folds::asked(asked, speaker.glottis.statics[FOLDS_LENGTH].x)).transpose()?;
        if folds.is_some() && !masses.wedged {
            return Err("vocal-folds= are a person's on the section as measured (tension=measured section=measured)".to_string());
        }
        let size = folds.map_or(own, |folds| MeasuredLaw::size_of(folds.length));
        if let Some(m) = speaker.glottis.masses.as_mut() {
            if masses.law.is_some() {
                m.statics = crate::singers::bodies().masses_statics(&OWN_STATICS, size);
            }
            m.modal_rest = modal_rest.unwrap_or([0.0; 2]);
            m.centred = masses.centred;
            m.exact = masses.exact;
            m.wave = masses.wave;
            m.escape = masses.escape;
            m.plate = masses.plate;
            m.hold = masses.held.then(PitchHold::default);
            m.map = masses.pitch_map.clone();
            lay_law(m, masses, folds.unwrap_or(Folds::of_size(m.statics[REST_LENGTH] / OWN_STATICS[REST_LENGTH])))?;
        }
        if let Some(folds) = folds {
            speaker.glottis.statics[FOLDS_LENGTH].x = folds.length;
            speaker.glottis.statics[REST_F0].x *= speaks_over(folds, Folds::of_size(own), speaker.glottis.statics[REST_F0].x);
        }
        if let Some(body) = &masses.muscles_of {
            if !crate::muscles::File::open()?.lay_on(&[(body.clone(), 1.0)], &mut speaker.glottis)? {
                return Err(format!("muscles={body}: no body's of voices/voice-muscles.json"));
            }
            if let Some(m) = speaker.glottis.masses.as_mut() {
                m.hold = m.hold.take().filter(|_| masses.held);
                m.map = masses.pitch_map.clone().or(m.map.take());
            }
        }
    }
    if let Some(asked) = last(args, "lower-tract=") {
        let laid = crate::lower_tract::laid(asked).map_err(|e| format!("lower-tract={asked}: {e}"))?;
        crate::lower_tract::lay(&mut speaker.tract, &laid).map_err(|e| format!("lower-tract={asked}: {e}"))?;
    }
    if masses.on {
        crate::hisses::lay_passages(&mut speaker.tract).map_err(|e| format!("{file}: {e}"))?;
    }
    Ok(Laid { own, now })
}

/**
    How many times as high as a body's `own` folds others sound at one strain, that at which its own sound its rest pitch
    `hz`: so many times is that body's rest pitch with them. */
fn speaks_over(folds: Folds, own: Folds, hz: f64) -> f64 {
    let [folds, own] = [folds, own].map(|folds| MeasuredLaw::of(folds).with_its_section_as_measured());
    let strain = own.strain_for(hz);
    folds.lowest_hz_at(strain) / own.lowest_hz_at(strain)
}

/**
    The law from measured larynges laid on folds moved by the air as `masses` asks it (`tension=`), for a person's
    `folds`, or a body's by their length (`Folds::of_size`): its experiments' numbers, the cover as measured, its fibres, its
    contact, its upper margin, each note's muscles and the register's own thinning -- as every program lays it, and
    the stability sweep beside them (examples/v24_stability_sweep.rs TENSION=). Nothing where no law is asked. */
/*
    (the cover as measured, with the paper's own damping: an experiment's ratios, below, over them)

    (its fibres strung between the cartilages, with the tissue's own damping: an experiment's)

    (the folds lumped from their section's own modes, each damped at the tissue's ratio: an experiment's ratios,
    below, over them)

    (and, an experiment's, each mass's damping ratio: measured:TA:LC:LOWER:UPPER)

    (its upper margin's wave carried off: an experiment's)

    (each note's muscles, their tables made on the law as it now stands; the folds' rest then the
    law's own posture at their activities, where without them it is at the law's own)

    (the register's own thinning, from the measured fold's thickness in chest and in head voice: the
    folds' at a register of 1, none where no note leaves chest) */
pub fn lay_law(m: &mut super::masses::Masses, masses: &Masses, folds: Folds) -> Result<(), String> {
    m.paper_contact = masses.paper_contact;
    let Some((on_body, numbers)) = &masses.law else {
        return Ok(());
    };
    let mut law = if *on_body { MeasuredLaw::of(folds) } else { MeasuredLaw::on_a_still_body(folds) };
    if masses.cover_measured {
        law = law.with_the_cover_as_measured();
    }
    if masses.strung_to_wall {
        law = law.strung_between_the_cartilages();
    }
    if masses.wedged {
        law = law.with_its_section_as_measured();
    } else if masses.sectioned {
        law = law.lumped_from_its_section();
    }
    if masses.own_modes {
        law = law.with_its_section_s_own_modes();
    }
    if let Some(&ta) = numbers.first() {
        law.ta = ta;
    }
    if let Some(&lc) = numbers.get(1) {
        law.lc = lc;
    }
    if let (Some(&lower), Some(&upper)) = (numbers.get(2), numbers.get(3)) {
        law.damping = [lower, upper];
    }
    if let Some(&body) = numbers.get(4) {
        law.body_damping = body;
    }
    if let Some(&stiffens) = numbers.get(5) {
        law.mucosa[1] = stiffens;
    }
    if masses.margin_radiates {
        law = law.with_the_margin_radiating();
    }
    law.tabulate();
    if let Some(muscles) = &masses.muscles {
        law.lay_muscles(muscles.clone());
    }
    let (chest, head) = crate::fold_law::measured_thickness()?;
    law.lay_register_thinning(chest, head);
    m.measured = Some(law);
    m.paced = masses.paced;
    Ok(())
}

/**
    VocalWind's acoustics as `switches` ask them (PassiveModel::acoustics's), built for a speaker's tract and glottis as
    every program builds them: its network laid out on `options` (PassiveModel::layout_switches), its switches taken, and
    folds moved by the air displacing the air they move through unless folds= is asked -- the other half of the work its
    pressures do on them; with it their sound is no further from recorded singers' (research/VOCALWIND_DEEPER_MODELS.md,
    1.10, *The exchange*). A glottis laid by a formula does not, its corners hard. -> (the model, the steps a sample its
    physics asks: one where its network is solved a sample at a time, step=sample) */
pub fn vocalwind(tract: &VocalTract, glottis: &Glottis2025, options: Options, switches: &[String]) -> (PassiveModel, usize) {
    vocalwind_again(tract, glottis, options, switches, None)
}

/** A series of starts with the same anatomy, shapes and switches.
Only the network at rest can be shared. Apply the switches on every
copy, including its own recording of the air, after cloning. */
pub(crate) type Resting = std::sync::OnceLock<(Box<PassiveModel>, usize)>;

pub(crate) fn vocalwind_again(tract: &VocalTract, glottis: &Glottis2025, mut options: Options, switches: &[String], start: Option<&Resting>) -> (PassiveModel, usize) {
    PassiveModel::layout_switches(&mut options, switches);
    let all = last(switches, "step=") != Some("sample");
    let prepare = || PassiveModel::for_postures(tract, glottis, options, all);
    let (mut model, needed) = if let Some(start) = start {
        let (model, steps) = start.get_or_init(|| {
            let (fresh, steps) = prepare();
            (Box::new(fresh), steps)
        });
        ((**model).clone(), *steps)
    } else {
        prepare()
    };
    model.take_switches(switches);
    if (glottis.masses.is_some() || glottis.classical.is_some()) && !switches.iter().any(|s| s.starts_with("folds=")) {
        model.folds_displace = true;
    }
    let needed = if model.is_sampled() { 1 } else { needed };
    (model, needed)
}

/**
    The larynx on a glottis laid by a formula, as asked: the sung folds (`sungfolds=SPEAKER:WEIGHT,...`,
    voices/sung-folds.json: the fold law's table with the chink, the folds' rest gap, their contact softness and the
    open quotient's law), else the fold law (`foldlaw=SPEAKER:WEIGHT,...`, design C, src/fold_law.rs); how softly the
    folds meet (`contact=CM`, Glottis2025::contact_cm; 2.4's hard contact by default); their jitter a share of the pitch
    they sound (`jitter=PERCENT_PER_HZ`, 2.4's percent a hertz, voices/singing.json `jitter`; the speaker's static, one
    size at every pitch, by default); M2's soft end on the sung folds (`m2zone=RATIO`, SungFolds::m2_zone: one ratio at
    every pitch, 0 none, the plateau at every level, inf no contact at any; each speaker's own at each pitch,
    voices/sung-folds.json `m2.zone`, by default).

    `sung`: The sung folds' contact softness (cm) and their open quotient's law, where they sing.

    `fold_law`: The table making the modal shape's controls at each moment's pitch and pressure: the sung folds', else the fold
    law's. */
#[derive(Clone)]
pub struct Larynx {
    pub sung: Option<(f64, SungFolds)>,
    pub fold_law: Option<FoldLaw>,
    pub contact: Option<f64>,
    pub jitter: Option<f64>,
}

/**
    The larynx as `args` ask, refused on the folds moved by the air (`masses`), which move as their own physics has
    them (research/VOCALWIND_DEEPER_MODELS.md 1.4). */
pub fn larynx_asked(args: &[String], masses: bool) -> Result<Larynx, String> {
    if masses {
        if let Some(a) = args.iter().find(|a| ["sungfolds=", "foldlaw=", "contact=", "jitter=", "m2zone="].iter().any(|k| a.starts_with(k))) {
            return Err(format!("{a} acts on a glottis laid by a formula, not on the masses (masses=1, centred or exact)"));
        }
    }
    let sung_folds = last(args, "sungfolds=").map(FoldLaw::read_sung).transpose()?;
    let sung = sung_folds.as_ref().and_then(|l| l.sung()).map(|(_, contact_cm, law)| (contact_cm, law));
    let sung = match (last(args, "m2zone=").map(str::parse::<f64>), sung) {
        (None, sung) => sung,
        (Some(Ok(ratio)), Some((contact_cm, law))) if ratio >= 0.0 => Some((contact_cm, SungFolds { m2_zone: SoftEnd::uniform(ratio), ..law })),
        (Some(Ok(ratio)), None) if ratio >= 0.0 => return Err("m2zone= acts on the sung folds (sungfolds=SPEAKER:WEIGHT,...)".to_string()),
        _ => return Err("m2zone=RATIO, 0 or more, M2's soft end (inf: no contact at any level)".to_string()),
    };
    let fold_law = match sung_folds {
        Some(law) => Some(law),
        None => last(args, "foldlaw=").map(FoldLaw::read).transpose()?,
    };
    let contact = match last(args, "contact=").map(str::parse::<f64>) {
        None => None,
        Some(Ok(cm)) if cm >= 0.0 => Some(cm),
        Some(Ok(_)) => return Err("contact= is the 2.4 glottis's, a length in cm".to_string()),
        Some(Err(_)) => return Err("contact=CM, the folds' contact softness in cm".to_string()),
    };
    let jitter = match last(args, "jitter=").map(str::parse::<f64>) {
        None => None,
        Some(Ok(share)) if share >= 0.0 => Some(share),
        Some(Ok(_)) => return Err("jitter= is the 2.4 glottis's, a percent a hertz".to_string()),
        Some(Err(_)) => return Err("jitter=PERCENT_PER_HZ, the folds' jitter as a share of their pitch".to_string()),
    };
    Ok(Larynx { sung, fold_law, contact, jitter })
}

impl Larynx {
    /**
        Its contact and its sung folds given a synthesizer's glottis, as the live voice gives its own
        (LiveVoice::take_larynx): the sung folds' first, a contact asked after them. */
    pub fn give(&self, synth: &mut Synthesizer) {
        if let Some((contact_cm, law)) = self.sung {
            synth.glottis.contact_cm = contact_cm;
            synth.glottis.sung = Some(law);
        }
        if let Some(cm) = self.contact {
            synth.glottis.contact_cm = cm;
        }
    }

    /**
        A score's curves (at 400 Hz) given the fold law, where asked: the modal shape's controls at each moment's pitch
        and pressure, as far as the glottis is in that shape along the score (GesturalScore::glottal_shape_weight) -- as
        the live voice gives its phrases' (LiveVoice::sing_with). */
    pub fn lay_on_score(&self, curves: &mut Curves, score: &GesturalScore, glottis: &Glottis2025) {
        if let (Some(law), Some(modal)) = (&self.fold_law, glottis.shape("modal")) {
            law.apply(&mut curves.glottis, &score.glottal_shape_weight("modal"), modal);
        }
    }

    /**
        Frames' glottis parameters given it likewise, each frame a moment of the curves, the glottis `modal_weight` in
        the modal shape throughout (vtl-sing's: its glottis shape held, the modal one or another). */
    pub fn lay_on_frames(&self, frames: &mut [(Vec<f64>, Vec<f64>)], modal_weight: f64, glottis: &Glottis2025) {
        let (Some(law), Some(modal), Some((_, first))) = (&self.fold_law, glottis.shape("modal"), frames.first()) else { return };
        let mut curves: Vec<Vec<f64>> = (0..first.len()).map(|c| frames.iter().map(|(_, g)| g[c]).collect()).collect();
        law.apply(&mut curves, &vec![modal_weight; frames.len()], modal);
        for (i, (_, g)) in frames.iter_mut().enumerate() {
            for (c, curve) in curves.iter().enumerate() {
                g[c] = curve[i];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::glottis::{CHINK_AREA, FREQUENCY, PRESSURE};

    fn args(text: &str) -> Vec<String> {
        text.split_whitespace().map(str::to_string).collect()
    }

    /// JD2, where its file is on this machine.
    fn jd2() -> Option<(Speaker, String)> {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's file is not on this machine");
            return None;
        }
        Some((Speaker::read(&file).unwrap_or_else(|e| panic!("{e}")), file))
    }

    /// The last step request wins. Starting on the neutral tube alone gives the same samples as a full search.
    #[test]
    fn sampled_setup_keeps_the_neutral_network() {
        use crate::v24::synth::Synthesizer;
        use crate::v24::tds::TdsModel;
        use crate::v24::tube::Tube;

        let Some((mut speaker, _)) = jd2() else { return };
        speaker.tract.mended = true;
        let options = TdsModel::new().options;
        let (mut scanned, steps) = vocalwind(&speaker.tract, &speaker.glottis, options, &args("step=sample step=leapfrog"));
        assert!(steps > 1 && !scanned.is_sampled());
        scanned.take_switches(&args("step=sample"));
        let (sampled, needed) = vocalwind(&speaker.tract, &speaker.glottis, options, &args("step=leapfrog step=sample"));
        assert!(sampled.is_sampled());
        assert_eq!(needed, 1);
        assert_eq!(sampled.rate_hz, scanned.rate_hz);
        let mut controls: Vec<_> = speaker.glottis.control.iter().map(|p| p.neutral).collect();
        controls[PRESSURE] = 8_000.0;
        let mut tube = Tube::new();
        let posture = speaker.tract.shape("a").unwrap();
        speaker.tract.calculate(&posture);
        tube.set_from_tract(&speaker.tract.tube());
        let sound = |model, steps| {
            let mut synth = Synthesizer::new(speaker.glottis.clone(), TdsModel::new());
            synth.use_vocalfork(model);
            synth.set_oversampling(steps);
            let mut samples = vec![0.0; crate::stream::FRAME * 8];
            synth.add_tube(&controls, &tube, &mut []);
            for frame in samples.chunks_exact_mut(crate::stream::FRAME) {
                synth.add_tube(&controls, &tube, frame);
            }
            assert!(samples.iter().all(|x| x.is_finite()) && samples.iter().any(|x| *x != 0.0));
            samples.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        };
        for over in [1, 2] {
            assert_eq!(sound(sampled.clone(), over), sound(scanned.clone(), over));
        }
    }

    /*
        (the plate laid by default only where it can be: with the wave law, the squeezed air's own inertia left out)

        (the law from measured larynges lays the paper's model whole: its cover as measured, its own contact; the
        table's row and 2.4's contact where asked, each alone or together; its cover alone keeps the row)

        (each note's muscles and the upper margin's wave carried off: the law from measured larynges' alone)

        (the law's body stepped as one body with the air: the cover as measured, its contact the spring's)

        (and there lumped from their section's own modes; stepped centred, on a cover held to the table's row or
        with its fibres strung between the cartilages, the rules' three masses)

        (the folds' strain paced wherever a law is laid, at once where asked, and no law's where none is) */
    #[test]
    fn the_masses_each_checked_against_the_others_the_last_asked_holding() {
        let none = masses_asked(&args("version=2.4")).unwrap();
        assert!(!none.on && !none.centred && !none.exact && !none.wave && none.law.is_none());
        let exact = masses_asked(&args("masses=exact acoustics=vocalwind")).unwrap();
        assert!(exact.on && exact.centred && exact.exact && exact.wave && !exact.escape && exact.plate);
        let plated = masses_asked(&args("masses=exact acoustics=vocalwind medial=plate")).unwrap();
        assert!(plated.exact && plated.wave && !plated.escape && plated.plate);
        assert!(!masses_asked(&args("masses=exact acoustics=vocalwind medial=steps")).unwrap().plate);
        assert!(!masses_asked(&args("masses=exact acoustics=vocalwind medial=plate medial=steps")).unwrap().plate, "the later asked holds");
        for asked in ["masses=centred", "masses=exact acoustics=vocalwind film=area", "masses=exact acoustics=vocalwind inertia=escape"] {
            assert!(!masses_asked(&args(asked)).unwrap().plate, "{asked}: the steps");
        }
        assert!(!masses_asked(&args("masses=1 masses=0")).unwrap().on, "the later asked holds");
        let measured = masses_asked(&args("masses=centred tension=measured:0.3:0.5 closure=paper")).unwrap();
        assert_eq!(measured.law, Some((true, vec![0.3, 0.5])));
        assert!(measured.paper_contact);
        let whole = masses_asked(&args("masses=centred tension=measured")).unwrap();
        assert!(whole.cover_measured && whole.paper_contact);
        let table = masses_asked(&args("masses=centred tension=measured covertissue=table")).unwrap();
        assert!(!table.cover_measured && !table.paper_contact);
        let spring = masses_asked(&args("masses=centred tension=measured closure=spring")).unwrap();
        assert!(spring.cover_measured && !spring.paper_contact);
        let cover = masses_asked(&args("masses=centred tension=cover")).unwrap();
        assert!(!cover.cover_measured && !cover.paper_contact);
        assert!(masses_asked(&args("masses=centred tension=cover covertissue=measured")).unwrap().cover_measured);
        assert!(whole.muscles.is_none() && !whole.margin_radiates && !whole.strung_to_wall);
        let found = masses_asked(&args("masses=centred tension=measured fibres=cartilages margin=radiating muscles=110:0:0.4:0.5:1:0:0.45,220:0:0.3:0.5")).unwrap();
        assert!(found.strung_to_wall && found.margin_radiates && found.muscles.as_ref().is_some_and(|m| m.rows() == 2));
        assert!(!masses_asked(&args("masses=centred tension=measured margin=radiating margin=free")).unwrap().margin_radiates);
        let bodied = masses_asked(&args("masses=exact acoustics=vocalwind tension=measured")).unwrap();
        assert!(bodied.exact && bodied.law.as_ref().is_some_and(|(body, _)| *body) && bodied.cover_measured && !bodied.paper_contact);
        assert!(bodied.sectioned && !whole.sectioned && !found.sectioned);
        assert!(!masses_asked(&args("masses=exact acoustics=vocalwind tension=measured covertissue=table")).unwrap().sectioned);
        assert!(!masses_asked(&args("masses=exact acoustics=vocalwind tension=measured fibres=cartilages")).unwrap().sectioned);
        assert!(!masses_asked(&args("masses=exact acoustics=vocalwind tension=cover")).unwrap().sectioned);
        assert!(bodied.paced && !masses_asked(&args("masses=exact acoustics=vocalwind tension=measured posture=instant")).unwrap().paced);
        assert!(!masses_asked(&args("masses=exact acoustics=vocalwind")).unwrap().paced);
        for (asked, refused) in [
            ("masses=centred posture=paced", "posture=paced: paced or instant, with tension=measured or tension=cover"),
            ("masses=centred tension=measured posture=slow", "posture=slow: paced or instant"),
            ("masses=centred muscles=110:0:0.4:0.5", "muscles= is the law from measured larynges'"),
            ("masses=centred tension=cover muscles=110:0:0.4:0.5", "muscles= is the law from measured larynges'"),
            ("masses=centred tension=measured muscles=110:0:0.4", "muscles: 110:0:0.4: a pitch and one or more registers"),
            ("masses=centred muscles=W02", "muscles= is the law from measured larynges'"),
            ("masses=centred tension=cover margin=radiating", "margin=radiating: radiating or free, with tension=measured"),
            ("masses=centred tension=measured margin=open", "margin=open: radiating or free"),
            ("masses=exact acoustics=vocalwind tension=measured margin=radiating", "margin=radiating is the rules' three masses'"),
            ("masses=2", "masses=2: 0, 1"),
            ("masses=exact", "on the passive core"),
            ("masses=exact acoustics=vocalwind velocity=0", "not velocity=0"),
            ("masses=1 film=wave", "film=wave: area, or wave"),
            ("masses=centred medial=plate", "medial=plate: steps, or plate with masses=exact and the wave law"),
            ("masses=exact acoustics=vocalwind film=area medial=plate", "medial=plate: steps, or plate with masses=exact and the wave law"),
            ("masses=exact acoustics=vocalwind inertia=escape medial=plate", "not inertia=escape"),
            ("masses=exact acoustics=vocalwind medial=bent", "medial=bent: steps, or plate"),
            ("pitchhold=1", "pitchhold=1: 0, or 1 with the masses"),
            ("pitchmap=196:1000:0", "pitchmap= is the masses'"),
            ("masses=1 tension=measured", "stepped centred"),
            ("masses=1 tension=tight", "tension=tight: measured"),
            ("masses=centred tension=measured:x", "the activities"),
            ("masses=centred tension=cover closure=paper", "closure=paper: paper or spring, with tension=measured"),
            ("masses=exact acoustics=vocalwind tension=measured closure=paper", "a pressure no air's energy pays for"),
            ("masses=centred covertissue=measured", "covertissue=measured: table or measured, with tension="),
            ("masses=classical pitchhold=1", "masses=classical takes none"),
        ] {
            let e = masses_asked(&args(asked)).err().unwrap_or_else(|| panic!("{asked}: taken"));
            assert!(e.contains(refused), "{asked}: {e}");
        }
    }

    #[test]
    fn the_larynx_refused_on_the_masses_and_out_of_its_ranges() {
        assert!(larynx_asked(&args("contact=0.01"), true).err().unwrap().starts_with("contact=0.01 acts on a glottis laid by a formula"));
        let sung = larynx_asked(&args("foldlaw=JD2:1 sungfolds=JD2:1 contact=0.02 jitter=0.0196"), false).unwrap();
        assert!(sung.sung.is_some() && sung.fold_law.is_some(), "the sung folds' law, over the fold law");
        assert_eq!((sung.contact, sung.jitter), (Some(0.02), Some(0.0196)));
        for (asked, refused) in [("contact=-1", "a length in cm"), ("contact=soft", "contact=CM"), ("jitter=-1", "a percent a hertz"), ("jitter=x", "PERCENT_PER_HZ")] {
            assert!(larynx_asked(&args(asked), false).err().unwrap().contains(refused), "{asked}");
        }
    }

    #[test]
    fn a_body_laid_as_asked_and_its_folds_moved_by_the_air() {
        let Some((mut sp, file)) = jd2() else { return };
        let asked = args("fossa=2.1,1.7 ventricle=0.4 subglottal=16");
        let laid = lay_body(&mut sp, &asked, &masses_asked(&asked).unwrap(), &file).unwrap();
        assert_eq!(laid.own, laid.now, "no anatomy asked: the speaker's own");
        let a = &sp.tract.anatomy;
        assert_eq!((a.fossae, a.ventricle_cm3, a.subglottal_cavity_length_cm), (Fossae::Horn(Pocket { length_cm: 2.1, volume_cm3: 1.7 }), 0.4, 16.0));
        assert!(sp.glottis.masses.is_none());
        let refused = |text: &str| {
            let (mut sp, file) = jd2().unwrap();
            let asked = args(text);
            lay_body(&mut sp, &asked, &masses_asked(&asked).unwrap(), &file).err().unwrap_or_else(|| panic!("{text}: laid"))
        };
        assert!(refused("airways=men").contains("on the passive core"));
        assert!(refused("acoustics=vocalwind airways=women subglottal=16").contains("their own length"));
        assert!(refused("fossa=2").contains("fossa=LENGTH_CM,VOLUME_CM3"));
        assert!(refused("fossa=2.1,1.2,1.9,0.9").contains("two pockets are laid on the passive core"));
        let (mut two, file) = jd2().unwrap();
        let asked = args("acoustics=vocalwind fossa=2.1,1.2,1.9,0.9");
        lay_body(&mut two, &asked, &masses_asked(&asked).unwrap(), &file).unwrap();
        assert_eq!(two.tract.anatomy.fossae.pockets().len(), 2);
        let (mut sp, file) = jd2().unwrap();
        let asked = args("masses=centred pitchhold=1");
        lay_body(&mut sp, &asked, &masses_asked(&asked).unwrap(), &file).unwrap();
        let m = sp.glottis.masses.as_ref().expect("the triangular glottis's masses laid");
        assert!(m.centred && !m.exact && m.hold.is_some());
    }

    /**
        The fold law on frames held in the modal shape makes their controls the law's at their pitch and pressure, as on
        a score's curves; frames in another shape are left as they are. */
    #[test]
    fn the_fold_law_on_frames_is_the_laws_controls_at_their_pitch_and_pressure() {
        let Some((sp, _)) = jd2() else { return };
        let larynx = larynx_asked(&args("sungfolds=JD2:1"), false).unwrap();
        let modal = sp.glottis.shape("modal").expect("a modal shape").to_vec();
        let mut frames: Vec<(Vec<f64>, Vec<f64>)> = [(110.0, 6000.0), (196.0, 9000.0), (330.0, 12000.0)]
            .iter()
            .map(|&(f0, dpa)| {
                let mut g = modal.clone();
                (g[FREQUENCY], g[PRESSURE]) = (f0, dpa);
                (Vec::new(), g)
            })
            .collect();
        let before = frames.clone();
        larynx.lay_on_frames(&mut frames, 0.0, &sp.glottis);
        assert_eq!(frames, before, "out of the modal shape: as they were");
        larynx.lay_on_frames(&mut frames, 1.0, &sp.glottis);
        let law = larynx.fold_law.as_ref().unwrap();
        let (gap, _, _) = law.sung().unwrap();
        for (_, g) in &frames {
            let at = law.at4(g[FREQUENCY], g[PRESSURE]);
            for (k, &c) in crate::fold_law::CONTROLS.iter().enumerate() {
                assert!((g[c] - at[k]).abs() < 1e-12, "control {c}: {} against the law's {}", g[c], at[k]);
            }
            assert!((g[CHINK_AREA] - at[3]).abs() < 1e-12 && (g[LOWER_END_X] - gap).abs() < 1e-12 && (g[UPPER_END_X] - gap).abs() < 1e-12);
        }
    }
}
