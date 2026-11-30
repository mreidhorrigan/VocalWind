// VocalWind's tract solved in frequency, from JavaScript (docs/VOICE_EFFECTS.md): this crate built where its checkout
// builds crates (scripts/lib/build-folder.mjs), asked for a speaker's vowels under each variant, its JSON read. The
// voice's spectra command (scripts/voice-spectra.mjs), the print-visualization service (render/print/print-service.mjs)
// and VocalWind's own figures (render/print/tract-figures.mjs) solve the tract by it. A speaker is found as the program
// finds it (src/main.rs): its file in the synthesis folder (MUSEBOTS_SYNTHESIS_HOME), or a path.
//   tractSpectra({speaker, vowels, variants, to, step}) -> the program's JSON (src/lib.rs says what it answers)
//   tractCache() -> solve({speaker, vowel, variant}), each answered once and kept while it runs
//   VOICE_SPECTRA_TARGET   the crate's build tree: CARGO_TARGET_DIR, else this checkout's in the user's cache
import {execFileSync} from 'node:child_process';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {CARGO_CACHE,checkoutFolder} from '../../scripts/lib/build-folder.mjs';

const CRATE=fileURLToPath(new URL('.',import.meta.url));
// The crate's build tree, in the user's cache (the checkout may be synced), this checkout's own.
export const VOICE_SPECTRA_TARGET=process.env.CARGO_TARGET_DIR||join(CARGO_CACHE,checkoutFolder('voice-spectra'));
const BINARY=join(VOICE_SPECTRA_TARGET,'release','voice-spectra');
// The tract's answer read every 10 Hz up to 24 kHz, the Nyquist frequency of the voices sung through it (48 kHz): all
// of what they can sound (the owner, 19 November 2026, of the voices cut off at 8 kHz: "That seems wrong").
const TRACT_TO_HZ=24000;
const TRACT_STEP_HZ=10;
// Cargo niced, two jobs at most: the machine is shared.
const NICENESS='10';
const JOBS='2';
// The answer's JSON may be large (a row of numbers a variant and vowel): 256 MB allowed.
const MAX_ANSWER_BYTES=2**28;

/** VocalWind's network in frequency for a speaker's vowels under each variant, its JSON. */
export function tractSpectra({speaker,vowels,variants,to=TRACT_TO_HZ,step=TRACT_STEP_HZ}){
  execFileSync('nice',['-n',NICENESS,'cargo','build','--release','-j',JOBS,'--manifest-path',join(CRATE,'Cargo.toml')],
    {stdio:['ignore','ignore','inherit'],env:{...process.env,CARGO_TARGET_DIR:VOICE_SPECTRA_TARGET}});
  const out=execFileSync('nice',['-n',NICENESS,BINARY,`speaker=${speaker}`,`vowels=${vowels.join(',')}`,
    ...variants.map(v=>`variant=${v}`),`to=${to}`,`step=${step}`],{encoding:'utf8',maxBuffer:MAX_ANSWER_BYTES});
  return JSON.parse(out);
}

/** The tract solved once a speaker's vowel and variant, kept. */
export function tractCache(){
  const kept=new Map();
  return ({speaker,vowel,variant})=>{
    const key=`${speaker}\n${vowel}\n${variant}`;
    if(!kept.has(key))kept.set(key,tractSpectra({speaker,vowels:[vowel],variants:[variant]}));
    return kept.get(key);
  };
}
