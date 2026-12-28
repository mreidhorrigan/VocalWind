/**
    A step's pieces: the acoustics' thread's own; a part's four stages, whoever steps them; the waits; one core's.

    `Empty`: An empty bracket: what a bracket costs.

    `Front`: The step's record waited for from the front's thread (src/v24/pipeline.rs), and then copied for the crew.

    `GlottisFrom`: The glottis's step before the acoustics' and after it (synth.rs glottis_from, glottis_after).

    `Take`: The noise given the step before's branch currents (each smoothed: TdsModel::take_flows), then its sources stepped
    and posted for the parts.

    `Laid`: A part's stages (passive/parallel.rs).

    `WaitLaid`: What the acoustics' thread waits on, by spins: its neighbours' terms, their flows, the parts' currents, their
    outputs; and a worker's waits: for the step's record, and for each stage it could take (to lay, to correct, to
    solve, to finish).

    `RelaidMoving`: A part's elements laid anew, counted (as a wait's spins) each time its elements are laid: of the pharynx and
    the mouth, and the others.

    `LayTract`: One core's step: the tract laid, the rest laid (the glottis's edge, the joins, the noise's sources), and the
    step on what is laid, in its parts (PassiveModel::step_laid).

    `PartLay`: A part's stages in their pieces (passive/parallel.rs laid, corrected, solved, finished): its tract laid, its
    flows held, its drives, its terms posted and scattered; theirs read and gathered, its pressures corrected; the
    noise added, its flows solved, posted, its currents, its flows scattered, the next step's elements laid ahead;
    theirs read and gathered, its nodes stepped, its outputs.

    `Folds`: The folds' own step, as one body with the air's (Glottis2025::step_exchange).

    `Posture`: Of the folds' step on their measured section (masses/wedged.rs): its posture read and what it is solved with
    made; then its face's two passes, `Face` where the losses are laid and `Stands` each time it is asked where it stands.

    `Answers`: A sample-long step's (passive/sampled.rs), beside the tract laid, the noise and the joins: what it is solved
    with laid again, the network gathered to the glottis, and its answers completed and read.

    `Speaker` through `Flesh` count entire calls. The speaker, text, planning and sound are the calling thread's.
    Geometry counts its workers separately. Surfaces, centre line, profiles and sections include all frames, on
    every thread. Covers through tissue sample the planes independently of the sound's steps. Coefficients and
    motion, history and gathering, completion and advance are inside Answers, Gathered and Scattered respectively. */
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Piece {
    Empty,
    Front,
    Record,
    GlottisFrom,
    GlottisAfter,
    Take,
    Noise,
    Laid,
    Corrected,
    Solved,
    Finished,
    WaitLaid,
    WaitSolved,
    WaitCurrents,
    WaitTotal,
    WaitReady,
    WaitToLay,
    WaitToCorrect,
    WaitToSolve,
    WaitToFinish,
    RelaidMoving,
    RelaidStill,
    LayTract,
    LayRest,
    Held,
    Correct,
    Force,
    Elements,
    Lumped,
    Nodes,
    Joins,
    Flows,
    PartLay,
    PartHold,
    PartTmp,
    PostTerms,
    ScatterTerms,
    ReadTerms,
    GatherTerms,
    PartForce,
    PartNoise,
    PartSolve,
    PostFlows,
    PartCurrents,
    ScatterFlows,
    LayAhead,
    ReadFlows,
    GatherFlows,
    PartFinish,
    Outputs,
    Folds,
    Posture,
    Face,
    Stands,
    Answers,
    Gathered,
    Scattered,
    Speaker,
    Reading,
    Planning,
    Sound,
    Geometry,
    Surfaces,
    Center,
    Profiles,
    Sections,
    Flesh,
    Covers,
    Margins,
    Tongue,
    Tissue,
    Coefficients,
    Motion,
    History,
    Gather,
    Complete,
    Advance,
    Enclosing,
}

/// Every piece, in order, with its name as `counted` writes it.
pub const PIECES: [(Piece, &str); Piece::Enclosing as usize + 1] = [
    (Piece::Empty, "empty"),
    (Piece::Front, "front"),
    (Piece::Record, "record"),
    (Piece::GlottisFrom, "glottis_from"),
    (Piece::GlottisAfter, "glottis_after"),
    (Piece::Take, "take"),
    (Piece::Noise, "noise"),
    (Piece::Laid, "laid"),
    (Piece::Corrected, "corrected"),
    (Piece::Solved, "solved"),
    (Piece::Finished, "finished"),
    (Piece::WaitLaid, "wait_laid"),
    (Piece::WaitSolved, "wait_solved"),
    (Piece::WaitCurrents, "wait_currents"),
    (Piece::WaitTotal, "wait_total"),
    (Piece::WaitReady, "wait_ready"),
    (Piece::WaitToLay, "wait_to_lay"),
    (Piece::WaitToCorrect, "wait_to_correct"),
    (Piece::WaitToSolve, "wait_to_solve"),
    (Piece::WaitToFinish, "wait_to_finish"),
    (Piece::RelaidMoving, "relaid_moving"),
    (Piece::RelaidStill, "relaid_still"),
    (Piece::LayTract, "lay_tract"),
    (Piece::LayRest, "lay_rest"),
    (Piece::Held, "held"),
    (Piece::Correct, "correct"),
    (Piece::Force, "force"),
    (Piece::Elements, "elements"),
    (Piece::Lumped, "lumped"),
    (Piece::Nodes, "nodes"),
    (Piece::Joins, "joins"),
    (Piece::Flows, "flows"),
    (Piece::PartLay, "part_lay"),
    (Piece::PartHold, "part_hold"),
    (Piece::PartTmp, "part_tmp"),
    (Piece::PostTerms, "post_terms"),
    (Piece::ScatterTerms, "scatter_terms"),
    (Piece::ReadTerms, "read_terms"),
    (Piece::GatherTerms, "gather_terms"),
    (Piece::PartForce, "part_force"),
    (Piece::PartNoise, "part_noise"),
    (Piece::PartSolve, "part_solve"),
    (Piece::PostFlows, "post_flows"),
    (Piece::PartCurrents, "part_currents"),
    (Piece::ScatterFlows, "scatter_flows"),
    (Piece::LayAhead, "lay_ahead"),
    (Piece::ReadFlows, "read_flows"),
    (Piece::GatherFlows, "gather_flows"),
    (Piece::PartFinish, "part_finish"),
    (Piece::Outputs, "outputs"),
    (Piece::Folds, "folds"),
    (Piece::Posture, "posture"),
    (Piece::Face, "face"),
    (Piece::Stands, "stands"),
    (Piece::Answers, "answers"),
    (Piece::Gathered, "gathered"),
    (Piece::Scattered, "scattered"),
    (Piece::Speaker, "speaker"),
    (Piece::Reading, "reading"),
    (Piece::Planning, "planning"),
    (Piece::Sound, "sound"),
    (Piece::Geometry, "geometry"),
    (Piece::Surfaces, "surfaces"),
    (Piece::Center, "center"),
    (Piece::Profiles, "profiles"),
    (Piece::Sections, "sections"),
    (Piece::Flesh, "flesh"),
    (Piece::Covers, "covers"),
    (Piece::Margins, "margins"),
    (Piece::Tongue, "tongue"),
    (Piece::Tissue, "tissue"),
    (Piece::Coefficients, "coefficients"),
    (Piece::Motion, "motion"),
    (Piece::History, "history"),
    (Piece::Gather, "gather"),
    (Piece::Complete, "complete"),
    (Piece::Advance, "advance"),
    (Piece::Enclosing, "enclosing"),
];
