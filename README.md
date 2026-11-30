# VocalWind

An articulatory voice synthesizer: VocalTractLab (Peter Birkholz and others, TU Dresden), versions 2.3 and 2.4, ported
to Rust and held to its own output sample for sample; new acoustics for its tract; and tools that draw the tract. It
sings for the Musebots, software musicians who listen to one another and play together.

This repository is published from the Musebots repository, where VocalWind is made, as a snapshot of its files at the
same paths: each commit here is one snapshot. Comments in the code cite documents of that repository, which is
private.

## The engines

Each is asked for by name, as a setting of the programs in `native/vocaltract/src/bin/`:

| Engine | Setting | What it is |
| --- | --- | --- |
| VocalTractLab 2.3 | `version=2.3` | the backend's network (API 2.4.2), its speaker JD3, 44.1 kHz |
| VocalTractLab 2.4 | `version=2.4` | 2.4's own network, ported and mended: lumped sections, the trapezoid rule, 48 kHz |
| VocalFork 3.0 | `acoustics=vocalfork` | 2.4's speaker, articulation, glottis and noise on the duct's own equations, as OpenWInD discretizes them, with 2.4's loss laws |
| VocalWind 4.0 | `acoustics=vocalwind` | the same core, with wall losses fitted to measured tracts and OpenWInD's radiation: the first two of its four steps |

## What is here

| Path | What it is |
| --- | --- |
| `native/vocaltract/` | the engine: VocalTractLab's tube, glottis, vocal tract and speakers, 2.4 in `src/v24/` beside 2.3; its programs in `src/bin/`, each saying at its top how it is run (`vtl-stream` plays the voice live, `vtl-sing` sings a score, `vtl-blend` makes a singer's body); the data it reads in `languages/`, `voices/` and `acoustics/`, each file saying where its numbers come from |
| `native/voice-spectra/` | the tract solved in frequency: a speaker's vowel answered at every frequency under changes of its anatomy and length, as JSON (`src/main.rs`); `solve.mjs` runs it from JavaScript |
| `render/print/tract-figures.mjs` | the tract drawn as line art in SVG, sized for a page: in profile with a head around it, as the tube it sounds, vowels sung on it with their spectra and envelopes, the spacing of its formants, a speaker's vowel space |
| `render/print/`, `public/voice-fx/` | the marks and the measures those drawings use |
| `synthesis/vocaltractlab-2.4/` | VocalTractLab 2.4's speakers: JD2 and M01, men, and W02, a woman |

## Building, and drawing the tract

Rust (cargo) and Node 20 or later:

```sh
cargo build --release --manifest-path native/vocaltract/Cargo.toml   # the engine and its programs
export MUSEBOTS_SYNTHESIS_HOME="$PWD/synthesis"                      # where the programs find the speakers
node render/print/tract-figures.mjs render/print/tract-figure-examples.json --out figures
```

The last command builds `native/voice-spectra` (in `CARGO_TARGET_DIR`, or the user's cache) and draws one figure of
each kind into `figures/`, each with its measures as JSON. `render/print/tract-figures.mjs` says what a figure asks
for. VocalTractLab 2.3's speaker, JD3, is in its backend's repository (TUD-STKS/VocalTractLabBackend-dev, `resources/`).

## Licence

GPL-3.0-or-later (`COPYING`), as VocalTractLab's is. What VocalWind is made from, and under what terms: `NOTICES.md`.
