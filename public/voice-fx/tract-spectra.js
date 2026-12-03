// VocalWind's tract in frequency in a page (docs/VOICE_EFFECTS.md): native/voice-spectra built for wasm32 (src/wasm.rs),
// the engine's own network answering a speaker's vowels under changes to the tract, as the command line answers them
// (scripts/voice-spectra.mjs) -- the same numbers, its file's text handed in where the command line reads it. And a vowel
// sung through what it answers, so that the tract's changes and the voice's effects are heard and measured alike.
//   tractSolver(wasmBytes) -> {answer({name, text, vowels, variants, from, to, step}) -> the answer's JSON, parsed}
//   singTransfer({hz, db}, {f0, seconds, sampleRate}) -> Float32Array; f0 a frequency, or a contour (f0Contour)
//   f0Contour({points, vibratoHz, vibratoCents}) -> seconds => Hz: a sung line's pitch, for what corrects one
import {CENTS_PER_OCTAVE,DB_AMPLITUDE as DB_PER_DECADE} from '../shared/units.js';
import VOCALWIND_AREA from '../../registry/method/vocalwind.json' with {type:'json'};
import {settingsIn} from '../../registry/area.js';
// Its choices, the registry's (registry/method/vocalwind.json: tract-spectra).
export const TRACT_SPECTRA_SETTINGS=settingsIn(VOCALWIND_AREA,'tract-spectra');

// A sung vowel's harmonics stop this far short of the Nyquist frequency (as a fraction of it), so the resampling and
// shifting effects have room above them.
const HARMONIC_CEILING=TRACT_SPECTRA_SETTINGS.harmonicCeiling;
// Its onset and its ending, each a raised-cosine ramp this long (seconds), so neither clicks.
const RAMP_SECONDS=TRACT_SPECTRA_SETTINGS.rampSeconds;
// The glottis's flow, the source the tract is sung on: its harmonics fall as 1 / k^2, 12 dB an octave (G. Fant, Acoustic
// Theory of Speech Production, Mouton 1960, the source of the source-filter model; the radiated transfer below adds
// the lips' +6 dB an octave, so the sung vowel falls 6 dB an octave, as voices do). Without it the vowel's power climbs
// with frequency: WORLD's D4C then judges every frame unvoiced (its LoveTrain weighs the power below 4 kHz against that
// up to 7.9 kHz), and linear prediction spends its poles on the slope.
const GLOTTAL_ROLLOFF_POWER=TRACT_SPECTRA_SETTINGS.glottalRolloffPower;
// Its peak, as a fraction of full scale.
const PEAK=TRACT_SPECTRA_SETTINGS.peak;
// Levels in dB to amplitudes.
const DECADE=10;
const HALF=0.5;
const TAU=2*Math.PI;
// A contour's harmonics are weighed by the transfer once a block of this many samples, at the block's own pitch.
const CONTOUR_BLOCK=TRACT_SPECTRA_SETTINGS.contourBlock;

/** The tract's solver from the bytes of native/voice-spectra's wasm32 build. */
export async function tractSolver(wasmBytes){
  const {instance}=await WebAssembly.instantiate(wasmBytes,{});
  const {memory,alloc,dealloc,answer,answer_length}=instance.exports;
  const encoder=new TextEncoder(),decoder=new TextDecoder();
  return {
    /**
     * A speaker's vowels under each variant: `text` the speaker file's text, `variants` ['LABEL:CHANGE;CHANGE', ...]
     * (own, MEASURE=VALUE, length=FACTOR; a page has no anatomy=, whose tables are files the command line reads).
     */
    answer({name,text,vowels,variants=[],from,to,step}){
      const args=[vowels&&`vowels=${vowels.join(',')}`,...variants.map(v=>`variant=${v}`),
        from!=null&&`from=${from}`,to!=null&&`to=${to}`,step!=null&&`step=${step}`].filter(Boolean);
      const bytes=encoder.encode(`${[name,...args].join('\n')}\n\n${text}`);
      const pointer=alloc(bytes.length);
      new Uint8Array(memory.buffer,pointer,bytes.length).set(bytes);
      const at=answer(pointer,bytes.length),length=answer_length();
      const json=JSON.parse(decoder.decode(new Uint8Array(memory.buffer,at,length)));
      dealloc(pointer,bytes.length);
      if(json.error)throw new Error(`the tract's solver: ${json.error}`);
      return json;
    },
  };
}

/** The transfer's level (dB) at `f`, read linearly between its grid's points; outside the grid, its nearest end's. */
function levelAt(hz,db,f){
  if(f<=hz[0])return db[0];
  if(f>=hz[hz.length-1])return db[db.length-1];
  let lo=0,hi=hz.length-1;
  while(hi-lo>1){const mid=(lo+hi)>>1;if(hz[mid]<=f)lo=mid;else hi=mid}
  const t=(f-hz[lo])/(hz[hi]-hz[lo]);
  return (db[lo]??db[hi])*(1-t)+(db[hi]??db[lo])*t;
}

/**
 * A sung line's pitch: `points` [[seconds, Hz], ...] joined by straight lines in log frequency (held beyond the first
 * and last), with a vibrato of `vibratoCents` either way at `vibratoHz` over it. Returns seconds => Hz.
 */
export function f0Contour({points,vibratoHz=0,vibratoCents=0}){
  const at=t=>{
    if(t<=points[0][0])return points[0][1];
    const i=points.findIndex(([s])=>s>t);
    if(i<0)return points[points.length-1][1];
    const [s0,f0]=points[i-1],[s1,f1]=points[i];
    return f0*(f1/f0)**((t-s0)/(s1-s0));
  };
  return t=>at(t)*2**(vibratoCents*Math.sin(TAU*vibratoHz*t)/CENTS_PER_OCTAVE);
}

/**
 * A vowel sung through a transfer: every harmonic of `f0` below the ceiling, each as loud as the glottis's flow falling
 * 12 dB an octave and the transfer at it make it (the radiated transfer is the tract's answer to a flow at the glottis),
 * in sine phase, ramped in and out. `f0` is a frequency, or a function of the time (f0Contour): then each harmonic's
 * phase follows it, and its level is the transfer's where it stands, block by block.
 */
export function singTransfer({hz,db},{f0,seconds,sampleRate}){
  const frames=Math.round(seconds*sampleRate),out=new Float32Array(frames);
  const top=Math.min(hz[hz.length-1],HARMONIC_CEILING*sampleRate*HALF);
  const ramp=Math.max(1,Math.round(RAMP_SECONDS*sampleRate));
  const amplitudeAt=(k,f)=>k*f>top?0:DECADE**(levelAt(hz,db,k*f)/DB_PER_DECADE)/k**GLOTTAL_ROLLOFF_POWER;
  if(typeof f0==='function'){
    const pitch=Float64Array.from({length:frames},(_,n)=>f0(n/sampleRate));
    const lowest=pitch.reduce((a,b)=>Math.min(a,b),Infinity);
    for(let k=1;k*lowest<=top;k++){
      let phase=0;
      for(let start=0;start<frames;start+=CONTOUR_BLOCK){
        const end=Math.min(frames,start+CONTOUR_BLOCK),amplitude=amplitudeAt(k,pitch[start]);
        for(let n=start;n<end;n++){out[n]+=amplitude*Math.sin(phase);phase+=TAU*k*pitch[n]/sampleRate}
      }
    }
  }else for(let k=1;k*f0<=top;k++){
    const amplitude=amplitudeAt(k,f0),step=TAU*k*f0/sampleRate;
    for(let n=0;n<frames;n++)out[n]+=amplitude*Math.sin(step*n);
  }
  let peak=0;
  for(const x of out)peak=Math.max(peak,Math.abs(x));
  const scale=peak>0?PEAK/peak:0;
  for(let n=0;n<frames;n++){
    const edge=Math.min(n,frames-1-n),gain=edge<ramp?HALF*(1-Math.cos(Math.PI*edge/ramp)):1;
    out[n]*=scale*gain;
  }
  return out;
}
