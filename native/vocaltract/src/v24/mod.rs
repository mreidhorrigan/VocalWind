/*
    VocalTractLab 2.4 (the owner, 11 November 2026: "Without breaking 2.3 (which we'll preserve for various purposes as an
    alternative), you are free to proceed with the port of 2.4"): its release of 5 December 2025 (vocaltractlab.de,
    VTL2.4.zip, its API's source; GPL-3.0), ported beside 2.3 (the crate's root modules, which stay as they are) and held to
    it sample for sample as 2.3's are (reference/v24_*.c against the strict build in the synthesis home's
    vocaltractlab-2.4). What 2.4 changed is here: the tract's geometry (its tongue, center line and cross-sections, a tube of
    50 sections where 2.3's has 40), the tube, the acoustics at 48 kHz with their new losses, noise and radiation, the
    "Geometric glottis 2025", the synthesizer and the gestural score; what it left as it was is shared with 2.3 (geometry,
    surfaces, splines -- with 2.4's two intersections added -- the filters, the XML).
      tract, tongue, sections -- the vocal tract's geometry, as 2.4 makes it
      exports                 -- that geometry written out: its cross-sections, its contour as text and drawn, its mesh
      leaps                   -- VocalWind's own: where the air in that geometry leaps along a movement, and what makes it
      tube                    -- the branched tube, as 2.4 lays it
      constants, tds          -- 2.4's constants, and its tube's acoustics in the time domain at 48 kHz
      jet                     -- the glottis's breath noise by its jet's own laws, where asked in 2.4's rule's place
      lf_pulse                -- its glottal pulse by Liljencrants and Fant's model (LfPulse.cpp)
      voice_quality           -- its voice-quality estimator, Kane and Gobl's peak slope (VoiceQualityEstimator.cpp)
      section                 -- VocalWind's own: the folds' section as a continuum, and the two masses its modes lay
      wedge                   -- VocalWind's own: that section as MRI measures it, and the motions it answers the air with
      plate, face             -- VocalWind's own: the glottis's air along the folds' faces, on one straight plate and on
                                 the measured section's
      pace                    -- VocalWind's own: the folds' length as their muscles move it
      two_mass                -- VocalTractLab's classical two-mass model (its backend's TwoMassModel.cpp), the
                                 triangular glottis's witness
      vowel_lf                -- the vowel on that pulse, a still tube played by it (its backend's VowelLf.cpp)
      tl_model                -- its tract in frequency as a transmission line (TlModel.cpp)
      synth_frequency         -- its synthesizer's frequency side: impedances, transfers and their export
      solve                   -- the tube's system each step, solved for its currents
      pipeline                -- the frames' part of each step made ahead on its own thread, the acoustics on another
      glottis, synth, speaker -- the Geometric glottis 2025, the synthesizer's radiation, 2.4's speaker files
      voice                   -- a speaker's voice set up as asked, and a score sounded on it
      performed               -- (feature espeak) a document performed on that voice
      gestural                -- its gestural score: its tiers, their targets and curves
      segments                -- its rules for making a score of phones and their F0 */
pub mod anatomy;
pub mod constants;
pub mod ema;
pub mod exports;
pub mod face;
pub mod gestural;
pub mod glottis;
pub mod jet;
pub mod leaps;
pub mod tissue;
pub mod lf_pulse;
pub mod masses;
pub mod pace;
pub mod flesh;
pub mod passive;
#[cfg(feature = "espeak")]
pub mod performed;
pub mod pipeline;
pub mod plate;
pub mod section;
pub mod sections;
pub mod segments;
pub mod setup;
pub mod solve;
pub mod speaker;
pub mod swings;
pub mod synth;
pub mod synth_frequency;
pub mod tongue;
pub mod tds;
pub mod tl_model;
pub mod tract;
pub mod tube;
pub mod two_mass;
pub mod voice;
pub mod voice_quality;
pub mod vowel_lf;
pub mod wedge;
pub mod weighed;

/// VocalTractLab tension at a pitch, with each mass model's own bounds and comparison order.
fn tension(f0: f64, natural: f64, mut f0_div_q: f64, least_div: f64, least_q: f64) -> f64 {
    if f0_div_q < least_div {
        f0_div_q = least_div;
    }
    let q = 1.0 + (f0 - natural) / f0_div_q;
    if q < least_q { least_q } else { q }
}
