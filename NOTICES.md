# Notices

VocalWind is free software under the GNU General Public License, version 3 or (at your option) any later version
(`COPYING`). It is made from others' work, each under its own terms.

## Code

- **VocalTractLab** (Peter Birkholz and others, TU Dresden; GPL-3.0-or-later). `native/vocaltract/` is a port of it to
  Rust, distributed under its licence: 2.3 from its backend, TUD-STKS/VocalTractLabBackend-dev at commit df30392 (API
  2.4.2), and 2.4 from VocalTractLab 2.4 (vocaltractlab.de, `VTL2.4.zip`, 5 December 2025). Its rules for gestural
  scores (`languages/rules-2.3.json` (archived), `rules-2.4.json`) and its German phones (`languages/phones.json`) are read from
  its code.
- **OpenWInD** (Inria; GPL-3.0-or-later). VocalFork's and VocalWind's tube is discretized as OpenWInD discretizes a
  duct, and takes its diffusive representation of the boundary layer's losses (`native/vocaltract/src/v24/passive.rs`).
- **d3-contour**, with **d3-array** and **internmap** bundled in it (Mike Bostock; ISC):
  `public/vendor/voice-fx/d3-contour.mjs`, their licences in `public/vendor/voice-fx/LICENSES/`.
- The Rust crates cargo fetches, each under its own licence (`Cargo.lock` lists them; serde and serde_json are MIT or
  Apache-2.0).

## Speakers

`synthesis/vocaltractlab-2.4/JD2.speaker`, `M01.speaker` and `W02.speaker` are VocalTractLab 2.4's own speakers
(GPL-3.0-or-later), each made from MRI of a native German speaker's vocal tract, M01 and W02 with T. Zhang
(VocalTractLab 2.4's manual, B.1). The children among the speakers are made from them by `vtl-child`
(`native/vocaltract/voices/children/`).

## Data measured by others

Each data file says where its numbers come from. These are measures read from datasets whose licences ask for credit,
or that give their contents away; no recording is here:

- **VocalSet** (J. Wilkins, P. Seetharaman, A. Wahl & B. Pardo 2018, "VocalSet: A Singing Voice Dataset", ISMIR 2018,
  doi:10.5281/zenodo.1193957; CC BY 4.0): `native/vocaltract/voices/close-vowels.json`, `measured-cycles.json`,
  `measured-cycles-exercises.json`, `measured-long-tones.json` and `measured-singers.json` hold measures of its
  singers' recordings.
- **Dataset of Speech-To-Vocal Tract** (R. Picinini Méxas, Y. Chu & U. Park, Zenodo, 25 May 2025,
  doi:10.5281/zenodo.15510640; CC BY 4.0): `native/vocaltract/languages/speech2vocaltract.json`,
  `speech2vocaltract-speaker.json`, `speech2vocaltract-JD2.json` and `phones.json` hold its phones, their durations
  and the tract shapes fitted to its frames on this engine (changed: fitted, not copied).
- **CLTS, Cross-Linguistic Transcription Systems** (J.-M. List, C. Anderson, T. Tresoldi, C. Rzymski & R. Forkel 2024,
  v2.3.0, doi:10.5281/zenodo.10997741; CC BY 4.0): `native/vocaltract/languages/ipa-chart.json` holds the features
  its BIPA tables give the letters and marks of the International Phonetic Alphabet (changed: the chart's alone, in its
  own order, with what the engine is asked to do for each manner beside them). The chart itself is the International
  Phonetic Association's, revised to 2020 (CC BY-SA 3.0).
- **Printable 3D vocal tract shapes** (P. Birkholz, S. Kurbis, S. Stone, P. Hasner, R. Blandin & M. Fleischer 2020,
  Scientific Data 7, 255, doi:10.6084/m9.figshare.11897187.v1; CC0) and the resonances' bandwidths measured of printed
  tracts (P. Birkholz, R. Blandin & S. Kürbis 2023, "Bandwidths of vocal tract resonances in physical models compared
  to transmission-line simulations", JASA 153(6), 3281-3291, doi:10.1121/10.0019682; CC BY 4.0):
  `native/vocaltract/acoustics/printed-tracts.json` and `voices/measured-tracts.json`.
- **Singers' lower vocal tracts** (A. Mainka, A. Poznyakovskiy, I. Platzek, M. Fleischer, J. Sundberg & D. Mürbe 2015,
  "Lower vocal tract
  morphologic adjustments are relevant for voice timbre in singing", PLoS ONE 10(7), e0132241,
  doi:10.1371/journal.pone.0132241; CC BY 4.0, its S1 Table): `native/vocaltract/voices/lower-tract.json`.
- **A soprano's vocal folds, imaged** (Z. Zhang, A. Wisniowiecki, M. Treinkman, B. Wo, E. Glenane, D. E. Razura,
  M. E. Castro, B. E. Applegate & M. M. Johns 2026, "Imaging vocal fold medial surface vibration across chest, head,
  whistle, and creaky voice production using optical coherence tomography: A single subject study", JASA Express
  Letters 6(6), 065202, doi:10.1121/10.0044145; CC BY): the folds' thicknesses in
  `native/vocaltract/voices/measured-singing.json`.
- **VocalSound** (Y. Gong, J. Yu & J. Glass 2022, "VocalSound: a dataset for improving human vocal sounds recognition",
  ICASSP 2022, 151-155, doi:10.1109/ICASSP43922.2022.9746828; its packaging doi:10.5281/zenodo.14649751; CC BY-SA 4.0):
  `native/vocaltract/acoustics/laughs.json` holds when each call of 25 of its laughs came, how long its voice lasted, how
  loud it was and at what pitch (changed: measured, no sound copied).
- **Recorded speakers of English:** `native/vocaltract/languages/corpora.json` names them and holds what was measured of
  them (changed: measured, no sound copied). CMU ARCTIC (J. Kominek & A. W. Black 2003, CMU-LTI-03-177; copyright 2003
  Carnegie Mellon University, free for any purpose with this notice kept); USC-TIMIT (S. Narayanan, A. Toutios,
  V. Ramanarayanan, A. Lammert, J. Kim, S. Lee et al. 2014, JASA 136(3), 1307-1311, doi:10.1121/1.4890284; CC BY 4.0);
  the English accents of the British Isles (I. Demirsahin, O. Kjartansson, A. Gutkin & C. Rivera 2020, LREC
  2020, 6532-6541, https://www.openslr.org/83/; CC BY-SA 4.0).
- **Where readers part a sentence:** `native/vocaltract/languages/phrasing.json` is fitted on the Helsinki Prosody Corpus
  (A. Talman et al. 2019, https://github.com/Helsinki-NLP/prosody; CC BY 4.0) and LibriSpeech Alignments (L. Lugosch et
  al. 2019, doi:10.5281/zenodo.2619474; CC BY 4.0), both of LibriSpeech's readers (changed: fitted, not copied).
- **The MakeHuman base mesh** (the MakeHuman community; CC0 1.0): `render/print/head-profile.json` is its outline, cut
  by its plane of symmetry.

The other measures -- of vocal tracts, singers, children and the air -- are numbers read from the papers and
recordings each file cites. `public/voice-fx/text-widths.json` holds the widths of Times New Roman's and Arial's
characters, read from the fonts: numbers, no font.
