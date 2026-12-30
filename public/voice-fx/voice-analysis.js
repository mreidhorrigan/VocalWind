// What a voice's spectrum is, measured the same way before and after an effect, in Node and on a page
// (docs/VOICE_EFFECTS.md): its spectrogram, its long-term average spectrum, its formants by linear prediction and its
// fundamental by YIN. Each is a standard method, written once here and used by the line art (line-art.js), the
// command (scripts/voice-spectra.mjs), the standalone page and the tests:
//   spectrogram   short-time Fourier transform, Hann windows (public/shared/grains/fft.js)
//   averageSpectrum   the long-term average spectrum: the frames' mean power
//   lpcPoles      autocorrelation LPC (Levinson-Durbin), its roots by Durand-Kerner, each pole's frequency and
//                 bandwidth; until 19 November 2026 test/lpc.mjs's, which the phone engine's tests read (they still do,
//                 through it)
//   lpcEnvelope   the same fit read as a spectral envelope, the level of 1 / |A| over frequency, lying over the voice's
//                 own spectrum (its pre-emphasis and its decimation taken back out)
//   harmonicLevels   each harmonic's level, read off a spectrum at the multiples of the fundamental
//   f0Track       YIN (de Cheveigné and Kawahara 2002, doi:10.1121/1.1458024) on public/shared/estimation's kernel
import {fftInPlace} from '../shared/grains/fft.js';
import {yinFixedDifferences} from '../shared/estimation/yin-correlation.js';
import VOCALWIND_AREA from '../../registry/method/vocalwind.json' with {type:'json'};
import {settingsIn} from '../../registry/area.js';
import TABLES from './voice-analysis.json' with {type:'json'};
import {dbOfPower,powerOfDb,DB_AMPLITUDE as DB_PER_AMPLITUDE_DECADE} from '../shared/units.js';
import {parabolicPeak} from '../shared/parabola.js';
import {median as medianOf} from '../shared/order-statistics.js';
// Its choices, the registry's (registry/method/vocalwind.json: voice-analysis).
export const VOICE_ANALYSIS_SETTINGS=settingsIn(VOCALWIND_AREA,'voice-analysis');

// ---- units ----
const RADIANS_PER_TURN=2*Math.PI;
// A power under this is taken as this (-200 dB), so that silence has a level.
const POWER_FLOOR=VOICE_ANALYSIS_SETTINGS.powerFloor;
// ---- the spectrogram's defaults: a 40 ms window every 5 ms, read up to 8 kHz ----
const WINDOW_SECONDS=VOICE_ANALYSIS_SETTINGS.windowSeconds;
const HOP_SECONDS=VOICE_ANALYSIS_SETTINGS.hopSeconds;
const MAX_HZ=VOICE_ANALYSIS_SETTINGS.maxHz;
// ---- linear prediction (test/lpc.mjs's settings, kept): decimated to 11025 Hz, order 12, pre-emphasis 0.97, a Hamming
// window; Durand-Kerner's start on a circle of radius 0.9, turned 0.4 rad off the axis, and its 500 sweeps; a pole is a
// formant above 150 Hz and narrower than 600 Hz ----
const LPC_RATE=VOICE_ANALYSIS_SETTINGS.lpcRate;
const LPC_ORDER=VOICE_ANALYSIS_SETTINGS.lpcOrder;
const PRE_EMPHASIS=VOICE_ANALYSIS_SETTINGS.preEmphasis;
const HAMMING_A=TABLES.HAMMING_A;
const HAMMING_B=TABLES.HAMMING_B;
const ROOT_START_RADIUS=VOICE_ANALYSIS_SETTINGS.rootStartRadius;
const ROOT_START_TURN=VOICE_ANALYSIS_SETTINGS.rootStartTurn;
const ROOT_SWEEPS=VOICE_ANALYSIS_SETTINGS.rootSweeps;
const FORMANT_MIN_HZ=VOICE_ANALYSIS_SETTINGS.formantMinHz;
const FORMANT_MAX_BANDWIDTH_HZ=VOICE_ANALYSIS_SETTINGS.formantMaxBandwidthHz;
// ---- the linear-prediction envelope: read at this many frequencies, from the lowest a formant is looked for at to the
// fit's Nyquist frequency; a level is 20 log10 of an amplitude ----
const ENVELOPE_POINTS=VOICE_ANALYSIS_SETTINGS.envelopePoints;
// A harmonic's level is the spectrum's highest within this share of the fundamental either side of its multiple.
const HARMONIC_SEARCH=VOICE_ANALYSIS_SETTINGS.harmonicSearch;
// ---- the formant track's defaults: a 30 ms window every 10 ms, four formants, frames within 30 dB of the loudest ----
const FORMANT_WINDOW_SECONDS=VOICE_ANALYSIS_SETTINGS.formantWindowSeconds;
const FORMANT_HOP_SECONDS=VOICE_ANALYSIS_SETTINGS.formantHopSeconds;
const FORMANT_COUNT=VOICE_ANALYSIS_SETTINGS.formantCount;
const VOICED_WITHIN_DB=VOICE_ANALYSIS_SETTINGS.voicedWithinDb;
// ---- YIN: a 40 ms window every 10 ms, 60 to 1200 Hz, its absolute threshold 0.15 (de Cheveigné and Kawahara's 0.1 to
// 0.15) ----
const F0_WINDOW_SECONDS=VOICE_ANALYSIS_SETTINGS.f0WindowSeconds;
const F0_HOP_SECONDS=VOICE_ANALYSIS_SETTINGS.f0HopSeconds;
const F0_MIN_HZ=VOICE_ANALYSIS_SETTINGS.f0MinHz;
const F0_MAX_HZ=VOICE_ANALYSIS_SETTINGS.f0MaxHz;
const YIN_THRESHOLD=VOICE_ANALYSIS_SETTINGS.yinThreshold;
// The period is the first dip under the threshold that is within this of the deepest such dip: a dip at a harmonic's
// period is shallower than the fundamental's by the share of the voice's power its other harmonics hold (0.1 and more
// where it passes the threshold at all), while the fundamental's own dip and those at its multiples differ by far less.
const NEAR_DEEPEST=VOICE_ANALYSIS_SETTINGS.nearDeepest;

export const decibels=power=>dbOfPower(Math.max(POWER_FLOOR,power));
// (A window's transform size: the least power of two at least n, and at least one doubling -- two points.)
const powerOfTwoAtLeast=n=>2**Math.max(1,Math.ceil(Math.log2(n)));

/**
 * The spectrogram: frames of power in dB (re a full-scale sine's 0 dB), each `hopSeconds` apart, bins up to `maxHz`.
 * Returns {sampleRate, size, binHz, hopSeconds, windowSeconds, times, bins, frames: [Float32Array]}.
 */
export function spectrogram(samples,sampleRate,{windowSeconds=WINDOW_SECONDS,hopSeconds=HOP_SECONDS,maxHz=MAX_HZ}={}){
  const length=Math.round(windowSeconds*sampleRate),hop=Math.max(1,Math.round(hopSeconds*sampleRate)),size=powerOfTwoAtLeast(length);
  const window=new Float64Array(length);let sum=0;
  for(let i=0;i<length;i++){window[i]=(1-Math.cos(RADIANS_PER_TURN*i/(length-1)))/2;sum+=window[i]}
  // A sine of amplitude 1 reads 0 dB at its peak bin: |X| = sum(w) / 2.
  const reference=(sum/2)**2,bins=Math.min(size/2,Math.floor(maxHz*size/sampleRate))+1;
  const re=new Float64Array(size),im=new Float64Array(size),frames=[],times=[];
  for(let start=-Math.floor(length/2);start+length/2<=samples.length;start+=hop){
    re.fill(0);im.fill(0);
    for(let i=0;i<length;i++)re[i]=(samples[start+i]??0)*window[i];
    fftInPlace(re,im);
    const frame=new Float32Array(bins);
    for(let k=0;k<bins;k++)frame[k]=decibels((re[k]*re[k]+im[k]*im[k])/reference);
    frames.push(frame);times.push((start+length/2)/sampleRate);
  }
  return {sampleRate,size,binHz:sampleRate/size,hopSeconds:hop/sampleRate,windowSeconds:length/sampleRate,times,bins,frames};
}

/** The long-term average spectrum of a spectrogram (or of `frames` of it): each bin's mean power, in dB. */
export function averageSpectrum(spec,{from=0,to=spec.frames.length}={}){
  const power=new Float64Array(spec.bins);let count=0;
  for(let f=from;f<to;f++){const frame=spec.frames[f];for(let k=0;k<spec.bins;k++)power[k]+=powerOfDb(frame[k]);count++}
  const hz=Array.from({length:spec.bins},(_,k)=>k*spec.binHz);
  return {hz,db:Array.from(power,p=>decibels(p/Math.max(1,count)))};
}

/**
 * The poles of a linear-prediction fit to samples[from, to): the signal decimated to `rate` by a moving average,
 * pre-emphasized and Hamming-windowed, its autocorrelation solved by Levinson-Durbin, the predictor's roots found by
 * Durand-Kerner. Each pole above the real axis as {hz, bandwidthHz}, by frequency.
 */
export function lpcPoles(samples,from,to,sourceRate,options={}){
  const {a,actual}=lpcPredictor(samples,from,to,sourceRate,options);
  const deg=a.length-1,re=[],im=[];
  for(let i=0;i<deg;i++){const angle=RADIANS_PER_TURN*i/deg+ROOT_START_TURN;re.push(ROOT_START_RADIUS*Math.cos(angle));im.push(ROOT_START_RADIUS*Math.sin(angle))}
  const evaluate=(zr,zi)=>{let pr=1,pi=0;for(let j=1;j<=deg;j++){const nr=pr*zr-pi*zi+a[j],ni=pr*zi+pi*zr;pr=nr;pi=ni}return [pr,pi]};
  for(let sweep=0;sweep<ROOT_SWEEPS;sweep++)for(let i=0;i<deg;i++){
    const [nr,ni]=evaluate(re[i],im[i]);let dr=1,di=0;
    for(let j=0;j<deg;j++)if(j!==i){const tr=re[i]-re[j],ti=im[i]-im[j],ur=dr*tr-di*ti,ui=dr*ti+di*tr;dr=ur;di=ui}
    const den=dr*dr+di*di,qr=(nr*dr+ni*di)/den,qi=(ni*dr-nr*di)/den;re[i]-=qr;im[i]-=qi;
  }
  const poles=[];
  for(let i=0;i<deg;i++)if(im[i]>0)poles.push({hz:Math.atan2(im[i],re[i])*actual/RADIANS_PER_TURN,bandwidthHz:-Math.log(Math.hypot(re[i],im[i]))*actual/Math.PI});
  return poles.sort((p,q)=>p.hz-q.hz);
}

/**
 * The predictor of a linear-prediction fit to samples[from, to), as lpcPoles and lpcEnvelope read it: the signal
 * decimated to `rate` itself by a moving average (parts of samples counted, so that a voice moved in pitch is read as
 * it was), pre-emphasized and Hamming-windowed, its autocorrelation solved by Levinson-Durbin. -> {a, actual, factor}:
 * its coefficients (a[0] is 1), the rate it was fitted at, and the samples averaged into each of the fit's.
 */
function lpcPredictor(samples,from,to,sourceRate,{rate=LPC_RATE,order=LPC_ORDER}={}){
  const factor=Math.max(1,sourceRate/rate),actual=sourceRate/factor,x=[],whole=(a,b)=>{let s=0;for(let i=a;i<b;i++)s+=samples[i];return s};
  for(let a=from,b;(b=from+factor*(x.length+1))<=to;a=b){const i=Math.floor(a),j=Math.min(Math.floor(b),to-1);x.push((whole(i,j)-(a-i)*samples[i]+(b-j)*samples[j])/factor)}
  for(let i=x.length-1;i>0;i--)x[i]-=PRE_EMPHASIS*x[i-1];
  const n=x.length;for(let i=0;i<n;i++)x[i]*=HAMMING_A-HAMMING_B*Math.cos(RADIANS_PER_TURN*i/(n-1));
  const r=Array.from({length:order+1},(_,k)=>{let s=0;for(let i=k;i<n;i++)s+=x[i]*x[i-k];return s});
  let a=[1],e=r[0];
  for(let i=1;i<=order;i++){let k=-r[i];for(let j=1;j<i;j++)k-=a[j]*r[i-j];k/=e;const next=[...a,0];for(let j=1;j<i;j++)next[j]=a[j]+k*a[i-j];next[i]=k;a=next;e*=1-k*k}
  return {a,actual,factor};
}

/**
 * The envelope a linear-prediction fit gives samples[from, to): the level of 1 / |A| at `points` frequencies from
 * `fromHz` to half the rate it was fitted at, with what was done to the voice before the fit taken back out -- the
 * pre-emphasis (1 - 0.97 / z) and the decimation's moving average -- so that it lies over the voice's own spectrum; in
 * dB from its highest point. -> {hz, db, formants}: `formants` the fit's own poles that are formants ({hz,
 * bandwidthHz}: lpcFormants' test), the envelope's peaks.
 */
export function lpcEnvelope(samples,from,to,sourceRate,{fromHz=FORMANT_MIN_HZ,points=ENVELOPE_POINTS,...lpc}={}){
  const {a,actual,factor}=lpcPredictor(samples,from,to,sourceRate,lpc),top=actual/2,hz=[],db=[];
  for(let k=0;k<points;k++){
    const f=fromHz+(top-fromHz)*k/(points-1),w=RADIANS_PER_TURN*f/actual;
    let re=0,im=0;
    for(let j=0;j<a.length;j++){re+=a[j]*Math.cos(w*j);im-=a[j]*Math.sin(w*j)}
    const emphasis=Math.hypot(1-PRE_EMPHASIS*Math.cos(w),PRE_EMPHASIS*Math.sin(w));
    const turn=Math.PI*f/sourceRate,averaged=factor>1?Math.abs(Math.sin(turn*factor)/(factor*Math.sin(turn))):1;
    hz.push(f);db.push(-DB_PER_AMPLITUDE_DECADE*Math.log10(Math.max(Number.EPSILON,Math.hypot(re,im)*emphasis*averaged)));
  }
  const peak=Math.max(...db);
  const formants=lpcPoles(samples,from,to,sourceRate,lpc).filter(p=>p.hz>FORMANT_MIN_HZ&&p.bandwidthHz<FORMANT_MAX_BANDWIDTH_HZ);
  return {hz,db:db.map(level=>level-peak),formants};
}

/**
 * Each harmonic's level in a spectrum ({hz, db}, as averageSpectrum gives it): the spectrum's highest within a quarter
 * of the fundamental either side of each multiple of `f0`, up to `maxHz`. -> [{harmonic, hz, db}]
 */
export function harmonicLevels({hz,db},f0,{maxHz=MAX_HZ}={}){
  const binHz=hz[1]-hz[0],levels=[];
  for(let k=1;k*f0<=Math.min(maxHz,hz[hz.length-1]);k++){
    const from=Math.max(0,Math.ceil((k-HARMONIC_SEARCH)*f0/binHz)),to=Math.min(hz.length-1,Math.floor((k+HARMONIC_SEARCH)*f0/binHz));
    let best=from;
    for(let i=from+1;i<=to;i++)if(db[i]>db[best])best=i;
    if(to>=from)levels.push({harmonic:k,hz:hz[best],db:db[best]});
  }
  return levels;
}

/** The formants of samples[from, to), to the hertz: the poles above 150 Hz and narrower than 600 Hz. */
export function lpcFormants(samples,from,to,sourceRate,options={}){
  return lpcPoles(samples,from,to,sourceRate,options).filter(p=>p.hz>FORMANT_MIN_HZ&&p.bandwidthHz<FORMANT_MAX_BANDWIDTH_HZ).map(p=>Math.round(p.hz));
}

/**
 * Formants frame by frame: {times, formants: [[F1..Fcount] or null]}, a frame left null where it is more than
 * `withinDb` below the loudest frame (no voice there to have formants).
 */
export function formantTrack(samples,sampleRate,{windowSeconds=FORMANT_WINDOW_SECONDS,hopSeconds=FORMANT_HOP_SECONDS,count=FORMANT_COUNT,withinDb=VOICED_WITHIN_DB,...lpc}={}){
  const length=Math.round(windowSeconds*sampleRate),hop=Math.round(hopSeconds*sampleRate),levels=[],starts=[];
  for(let start=0;start+length<=samples.length;start+=hop){
    let energy=0;for(let i=start;i<start+length;i++)energy+=samples[i]*samples[i];
    levels.push(decibels(energy/length));starts.push(start);
  }
  const loudest=Math.max(...levels);
  return {times:starts.map(s=>(s+length/2)/sampleRate),formants:starts.map((start,i)=>{
    if(levels[i]<loudest-withinDb)return null;
    const found=lpcFormants(samples,start,start+length,sampleRate,lpc).slice(0,count);
    return found.length?found:null;
  })};
}

// (YIN's normalized differences count from a lag of one: a dip lies below the lag before it, so the first lag a dip can
// be at is the one after.)
const FIRST_LAG=1;
/**
 * The fundamental frame by frame by YIN: {times, hz: [number or null]} -- null where no dip in the cumulative mean
 * normalized difference falls under `threshold`.
 */
export function f0Track(samples,sampleRate,{windowSeconds=F0_WINDOW_SECONDS,hopSeconds=F0_HOP_SECONDS,minHz=F0_MIN_HZ,maxHz=F0_MAX_HZ,threshold=YIN_THRESHOLD}={}){
  const width=Math.round(windowSeconds*sampleRate),hop=Math.round(hopSeconds*sampleRate);
  const maxLag=Math.ceil(sampleRate/minHz),minLag=Math.floor(sampleRate/maxHz),times=[],hz=[];
  for(let start=0;start+width+maxLag<=samples.length;start+=hop){
    times.push((start+width/2)/sampleRate);
    const frame=samples.subarray(start,start+width+maxLag);
    let silent=true;for(let i=0;i<width;i++)if(frame[i]!==0){silent=false;break}
    if(silent){hz.push(null);continue}
    const {differences:d}=yinFixedDifferences(frame,width,maxLag);
    // The cumulative mean normalized difference; its dips under the threshold; the period the first of them within
    // NEAR_DEEPEST of the deepest, refined by a parabola. (A vowel whose formant makes one harmonic far the strongest
    // dips under the threshold at that harmonic's period too, short of the fundamental's: VocalWind's /i/ (JD2, F3 and
    // F4 at 3.2 and 3.5 kHz) sung at 117.3 Hz dipped to 0.097 at a lag 14 samples short of its period, where it dipped
    // to 0.001, and was read at 121.5 Hz; W02's /a/ sung at 226.5 Hz, its third harmonic on its first resonance (694
    // Hz), dipped at a third of its period and was read a twelfth too high, at 680 Hz, in 47 of 235 frames -- found
    // 24 November 2026, drawing its pitch for print. The fundamental's own dip is the deepest but for those at its
    // multiples, which come after it and are no deeper: so the first dip as deep as the deepest is the period.)
    const cmnd=new Float64Array(maxLag+1);cmnd[0]=1;let running=0;
    for(let lag=FIRST_LAG;lag<=maxLag;lag++){running+=d[lag];cmnd[lag]=running>0?d[lag]*lag/running:1}
    const dips=[];
    for(let lag=Math.max(FIRST_LAG+1,minLag);lag<maxLag;lag++)if(cmnd[lag]<threshold&&cmnd[lag]<cmnd[lag-1]&&cmnd[lag]<=cmnd[lag+1])dips.push(lag);
    const deepest=Math.min(...dips.map(lag=>cmnd[lag]));
    const found=dips.find(lag=>cmnd[lag]<=deepest+NEAR_DEEPEST)??null;
    if(found===null){hz.push(null);continue}
    const {offset,curvature}=parabolicPeak(cmnd[found-1],cmnd[found],cmnd[found+1]);
    hz.push(sampleRate/(found+(curvature>0?offset:0)));
  }
  return {times,hz};
}

/** The median of the numbers among `values` (nulls and non-finite ones left out), or null if there are none. */
export function median(values){return medianOf(values.filter(Number.isFinite))}

/** A voice in a few numbers: its median fundamental, each formant's median, and its length. */
export function voiceSummary(samples,sampleRate,options={}){
  const f0=f0Track(samples,sampleRate,options.f0),formants=formantTrack(samples,sampleRate,options.formants);
  const count=options.formants?.count??FORMANT_COUNT;
  return {seconds:samples.length/sampleRate,f0Hz:median(f0.hz),
    formantsHz:Array.from({length:count},(_,i)=>median(formants.formants.map(f=>f?.[i]??null)))};
}
