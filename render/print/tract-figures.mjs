#!/usr/bin/env node
// VocalWind's own figures (docs/PRINT_FIGURES.md, "VocalWind's own figures"): its tract in profile, a head around it;
// its tract as the tube it sounds; vowels sung on it, each spectrum with its envelope; its formants' spacing; a
// speaker's vowel space -- each drawn from its tract solved in frequency (native/voice-spectra) as line art in SVG sized
// for a page. The print-visualization service draws them (print-figures.mjs) beside the music book's other kinds, and
// VocalWind's public repository carries this module and what it reads (bash scripts/musebots.sh vocalwind).
//
//   {id, kind, title, style, voices: [{label, tract: {speaker, vowel, variant}, sing: {f0 | contour, seconds},
//    formantCeilingHz}], maxHz, widthMm}
//
//   style  the figure's style (print-style.mjs, styles.json): `plain` where none is named; `book` the music book's
//   kind  profile       every voice's tract in midsagittal profile as its vowel lays it (line-art.js profileSvg): layout
//                       'overlay' (one panel, each its dash) or 'panels' (a row), centreLine to draw the tube's centre
//                       line; its voices need no sing, being drawn, not sung; `head` draws a head's profile around
//                       each (an open model's: head-profile.json): true or 'whole' all of it, 'face' its face alone,
//                       from the bridge of the nose down, with no skull, crown or nape; `labels` names the tract's
//                       parts
//         tube          every voice's tract as the tube its model sounds, its sections' lengths and areas from the
//                       glottis to the lips on one scale (tube-art.mjs tubeSvg); its voices need no sing
//         envelope      every voice's spectrum with its envelope over it (envelope-art.mjs envelopeSvg): its harmonics
//                       as upright strokes, the envelope by linear prediction (or, `envelope: 'transfer'`, the tract's
//                       own transfer under the glottis's slope), its formants named, each with its frequency;
//                       layout 'panels' or 'overlay'; `guides` (a voice's place, or a list a panel) rules that
//                       voice's formants down the panels, where a figure asks it
//         formants      every voice's tract's first resonances as dots on one frequency axis, a row a voice, each
//                       with its frequency and (two voices) joined to the other's, each row's mean gap said
//                       (envelope-art.mjs formantSpacingSvg): `count` of them (five), to `maxHz`; its voices need
//                       no sing, being read off the tract, not sung
//         vowelspace    `groups` of a speaker's vowels by their first two resonances, each group's times its `speed`
//                       (a voice played that many times as fast), on logarithmic axes (envelope-art.mjs vowelSpaceSvg)
//   tract   VocalWind's network in frequency (native/voice-spectra): a speaker's vowel, under a variant's changes
//   sing    the tract's transfer sung (tract-spectra.js singTransfer): at f0 Hz, or along a contour (f0Contour)
//   formantCeilingHz  the highest formant the voice's linear prediction looks for, as Praat's formant ceiling (its
//           defaults: 5000 Hz for a man, 5500 for a woman, 8000 for a young child): the voice analysed at twice it.
//           Without one, voice-analysis.js's 11025 Hz rate holds
//
//   tractFigureKinds -> the kinds and what each draws; READ_OFF_THE_TRACT, those that sing no voice
//   sungTract(voice, solve) -> {samples, answer, row}: a voice sung on its tract
//   renderTractFigure(figure, {solve}) -> {id, kind, title, svg, measures, said, table, sources}: `solve({speaker,
//     vowel, variant})` answers the tract (native/voice-spectra's JSON); an envelope's voices here are tracts sung (the
//     service's own also mix voices, play recordings and put them through effects)
//
//   node render/print/tract-figures.mjs FIGURE.json... --out FOLDER
//     each file a figure, a list of them or {figures}; each figure's drawing written as <id>.svg and the rest of its
//     answer as <id>.json in FOLDER, the tract solved by native/voice-spectra (solve.mjs), which finds a speaker by
//     its name in MUSEBOTS_SYNTHESIS_HOME's vocaltractlab-2.4/ (tract-figure-examples.json: one of each kind)
import {mkdirSync,readFileSync,writeFileSync} from 'node:fs';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {parseArgs} from 'node:util';
import {averageSpectrum,f0Track,harmonicLevels,lpcEnvelope,median,spectrogram,voiceSummary} from '../../public/voice-fx/voice-analysis.js';
import {HEAD_SHOWN,profileSvg} from '../../public/voice-fx/line-art.js';
import {f0Contour,singTransfer} from '../../public/voice-fx/tract-spectra.js';
import {tractCache} from '../../native/voice-spectra/solve.mjs';
import {ENVELOPE_WORDS,envelopeSvg,formantSpacingSvg,vowelSpaceSvg} from './envelope-art.mjs';
import {filled as fillWord,wordsOf} from '../../public/shared/drawn-words.js';
import {tubeSvg} from './tube-art.mjs';
import {FUNDAMENTAL} from './art.mjs';
import {pageOf,styleOf,styled} from './print-style.mjs';
import {PERCENT} from '../../public/shared/units.js';

// The rate every voice is made at.
export const SAMPLE_RATE=48000;
// A variant with no changes: the speaker as measured.
export const OWN_VARIANT='own:own';
// The tract's resonances reported of each voice.
const MARKED_FORMANTS=3;
// The resonances a chart of formants' spacing shows of each voice where it names no count: F1 to F5, what a tract of
// a grown speaker's length holds under 5 kHz.
const SPACED_FORMANTS=5;
// The analysis's rate is twice the formant ceiling (its Nyquist frequency).
const TWO=2;
// ---- a spectrum with its envelope: read by long windows (the charts' own, 16384 samples every 50 ms) over the voice's
// middle half, where its harmonics stand apart; a voice without harmonics by the spectrogram's short ones; the envelope
// fitted over the half second at the voice's middle, laid on the spectrum by the harmonics within 30 dB of the
// strongest; the glottis's flow falls 12 dB an octave (tract-spectra.js GLOTTAL_ROLLOFF_POWER), 40 dB a decade ----
const SPECTRUM_WINDOW_SAMPLES=16384;
const SPECTRUM_HOP_SECONDS=0.05;
const QUARTER=0.25;
const ENVELOPE_SECONDS=0.5;
const ALIGN_WITHIN_DB=30;
const GLOTTAL_DB_PER_DECADE=40;
export const ENVELOPE_MAX_HZ=5000;
// A voice's pitch said in its panel's name: to a tenth of a hertz.
const PITCH_DECIMALS=1;
const ENVELOPE_LAYOUTS=Object.freeze(['panels','overlay']);
export const ENVELOPES=Object.freeze(['lpc','transfer']);
// What an envelope figure's 0 dB is: each voice's strongest harmonic, or its envelope's highest point.
const LEVELS_FROM=Object.freeze(['harmonic','envelope']);
// How a voice's harmonics are drawn under its envelope: a stroke up to each one's level, or the spectrum itself, in
// which each is a spike (as the music book's charts draw a spectrum).
const HARMONICS=Object.freeze(['strokes','spikes']);
const SPIKES_RANGE_DB=90;
// The vowels a vowel space joins where a group names none, in the order a vowel chart is walked: front to back, close to open and up again.
const SPACE_VOWELS=Object.freeze(['i','e','a','o','u']);
const PROFILE_LAYOUTS=Object.freeze(['overlay','panels']);
// The exit status of a command asked wrongly.
const USAGE_STATUS=2;

// A head's profile to draw around a tract (scripts/make-head-profile.mjs: an open model's, CC0).
const HEAD=JSON.parse(readFileSync(new URL('./head-profile.json',import.meta.url),'utf8'));
// What a figure with the head declares of it (a figure's `sources`: what in it is from elsewhere, where from, under
// what licence and how it was changed).
const HEAD_CHANGED='the mesh cut by its plane of symmetry (scripts/make-head-profile.mjs); laid around the tract at the mesh\'s own size, its lips and chin taken to the tract\'s, its neck moved to hold the tract\'s larynx (docs/PRINT_FIGURES.md, "A head around the tract")';
// (What a figure draws of the head: all of it, or its face alone, as the figure's `head` says.)
const headSource=shown=>({what:shown==='face'?'the outline of the face (the head\'s, from the bridge of the nose down)':'the head\'s outline',source:HEAD.source,licence:HEAD.licence,
  changed:shown==='face'?`${HEAD_CHANGED}; only its face drawn, without its skull, crown or nape`:HEAD_CHANGED});

export const tractFigureKinds=Object.freeze({
  profile:'every voice: its vocal tract in midsagittal profile, as its vowel lays it (overlaid, or a row of panels)',
  envelope:'every voice: its spectrum (harmonics as strokes) with its envelope over it and its formants named, in stacked panels or overlaid',
  vowelspace:'groups of a speaker\'s vowels by their first two resonances, each group\'s times its speed, on logarithmic axes',
  formants:'every voice: its tract\'s first resonances as dots on one frequency axis, a row a voice, with their frequencies and the mean gap between them',
  tube:'every voice: its tract as the tube its model sounds, from the glottis to the lips, length and width on one scale',
});
// The kinds read off the tract alone, no voice sung.
export const READ_OFF_THE_TRACT=Object.freeze(['profile','tube','formants','vowelspace']);
// What a voice of the service's own carries that a tract sung does not: VocalWind's own figures sing no other.
const SERVICE_VOICES=Object.freeze(['mix','recording','bursts','effects']);

/** A voice sung on VocalWind's tract: its speaker's vowel answered in frequency, its transfer sung at its pitch or along its contour. */
export async function sungTract(voice,solve){
  if(!voice.tract||!voice.sing)throw new Error(`${voice.label??'a voice'}: a tract and how it is sung`);
  const {speaker,vowel,variant=OWN_VARIANT}=voice.tract;
  const answer=await solve({speaker,vowel,variant}),row=answer.rows[0];
  if(row.closed)throw new Error(`${speaker} /${vowel}/ ${variant}: the tract is closed, nothing to sing`);
  const f0=voice.sing.contour?f0Contour(voice.sing.contour):voice.sing.f0;
  return {samples:singTransfer({hz:answer.hz,db:row.radiatedDb},{f0,seconds:voice.sing.seconds,sampleRate:SAMPLE_RATE}),answer,row};
}

export const lpcOf=voice=>voice.formantCeilingHz?{rate:TWO*voice.formantCeilingHz}:{};

export const measuresOf=({voice,samples,answer,row})=>{
  const summary=voiceSummary(samples,SAMPLE_RATE,{formants:lpcOf(voice)});
  return {label:voice.label,speaker:answer?.speaker??null,vowel:row?.vowel??null,variant:row?.variant??null,effects:voice.effects??null,
    ...Number.isFinite(voice.sing?.f0)&&{sungHz:voice.sing.f0},...voice.sungAtPitchOf!==undefined&&{sungAtPitchOf:voice.sungAtPitchOf},
    formantCeilingHz:voice.formantCeilingHz??null,tubeLengthCm:row?.tubeLengthCm??null,tractResonancesHz:row?.resonances.slice(0,MARKED_FORMANTS).map(p=>p.hz)??null,
    f0Hz:summary.f0Hz,formantsHz:summary.formantsHz,seconds:summary.seconds};
};

/** The tract's profile of each voice, as its vowel lays it, and where its tongue, lips and larynx stand (cm). */
async function renderProfile(figure,solve,{style,page}){
  const layout=figure.layout??PROFILE_LAYOUTS[0];
  if(!PROFILE_LAYOUTS.includes(layout))throw new Error(`${figure.id}: no layout ${layout} (${PROFILE_LAYOUTS.join(', ')})`);
  const laid=[];
  for(const voice of figure.voices){
    const {speaker,vowel,variant=OWN_VARIANT}=voice.tract;
    const answer=await solve({speaker,vowel,variant}),row=answer.rows[0];
    if(!row.profile)throw new Error(`${speaker} /${vowel}/: the tract's answer has no profile`);
    laid.push({voice,answer,row});
  }
  const title=figure.title??figure.id;
  // A head around the tract: `head` true or 'whole' draws all of it, 'face' its face alone (line-art.js HEAD_SHOWN).
  const headShown=figure.head===true?HEAD_SHOWN[0]:figure.head||null;
  if(headShown&&!HEAD_SHOWN.includes(headShown))throw new Error(`${figure.id}: a head is drawn ${HEAD_SHOWN.join(' or ')} (head: true is whole): no ${JSON.stringify(figure.head)}`);
  if(figure.labels&&layout==='panels'&&laid.length>1)throw new Error(`${figure.id}: the tract's parts are named where the profiles share one panel (layout overlay, or one profile)`);
  const svg=profileSvg({profiles:laid.map(({voice,row})=>({label:voice.label,...row.profile})),title,layout,centreLine:!!figure.centreLine,
    width:page.canvasWidth,titled:page.titled,...figure.columns&&{columns:figure.columns},...figure.panelHeight&&{panelHeight:figure.panelHeight},...headShown&&{aroundHead:HEAD,headScale:figure.headScale??1,headShown},
    ...figure.labels&&{labels:figure.labels},words:figure.words,scaleBarCm:figure.scaleBarCm});
  const measures=laid.map(({voice,answer,row})=>{
    const {tongue,...rest}=row.profile,outlines=[tongue,rest.upper,rest.lower,rest.epiglottis].flat();
    return {label:voice.label,speaker:answer.speaker,vowel:row.vowel,variant:row.variant,tubeLengthCm:row.tubeLengthCm,
      tongueHighestCm:tongue.reduce((m,q)=>q[1]>m[1]?q:m),frontCm:Math.max(...outlines.map(q=>q[0])),lowestCm:Math.min(...outlines.map(q=>q[1]))};
  });
  return {id:figure.id,kind:figure.kind,title,svg:styled(svg,style,page),pdf:null,measures,...headShown&&{sources:[headSource(headShown)]}};
}

/** The level a curve ({hz, db}) has at `f`, read linearly between its points. */
function levelAt({hz,db},f){
  if(f<=hz[0])return db[0];
  if(f>=hz[hz.length-1])return db[db.length-1];
  let lo=0,hi=hz.length-1;
  while(hi-lo>1){const mid=(lo+hi)>>1;if(hz[mid]<=f)lo=mid;else hi=mid}
  return db[lo]+(db[hi]-db[lo])*(f-hz[lo])/(hz[hi]-hz[lo]);
}

/**
 * A voice as an envelope figure shows it: its harmonics' levels from its strongest (or, where it has no pitch or is
 * asked as `spectrum: 'curve'`, its average spectrum), its envelope laid over them, and its formants on the envelope.
 * `envelope` 'lpc' fits it to the voice as it sounds (voice-analysis.js lpcEnvelope); 'transfer' is the tract's own
 * radiated transfer under the glottis's slope, for a voice sung dry.
 */
export function envelopeView({voice,samples,answer,row},{maxHz,envelope,harmonics=HARMONICS[0],formantName=n=>fillWord(ENVELOPE_WORDS.formant,{n})}){
  const f0=median(f0Track(samples,SAMPLE_RATE).hz),pitched=Number.isFinite(f0)&&voice.spectrum!=='curve';
  const read=options=>{const spec=spectrogram(samples,SAMPLE_RATE,{maxHz,...options}),frames=spec.frames.length;
    return averageSpectrum(spec,{from:Math.floor(frames*QUARTER),to:Math.max(Math.floor(frames*QUARTER)+1,Math.ceil(frames*(1-QUARTER)))})};
  let stems=null,curve=null,reference;
  if(pitched){
    const fine=read({windowSeconds:SPECTRUM_WINDOW_SAMPLES/SAMPLE_RATE,hopSeconds:SPECTRUM_HOP_SECONDS}),levels=harmonicLevels(fine,f0,{maxHz}),peak=Math.max(...levels.map(h=>h.db));
    reference=levels.map(h=>({...h,db:h.db-peak}));
    // (As spikes: the spectrum itself, read by the long windows, each harmonic the spike it is there; as strokes, a line to each one's level.)
    if(harmonics==='spikes')curve={hz:fine.hz,db:fine.db.map(level=>level-peak)};else stems=reference;
  }else{
    const average=read({}),peak=Math.max(...average.db);
    curve={hz:average.hz,db:average.db.map(level=>level-peak)};
    reference=curve.hz.map((hz,i)=>({hz,db:curve.db[i]}));
  }
  let fitted,poles;
  if(envelope==='transfer'){
    if(!row||voice.effects)throw new Error(`${voice.label}: a transfer is the envelope of a tract sung dry; a voice with effects, a mix or a recording is fitted (envelope: 'lpc')`);
    const from=answer.hz.findIndex(hz=>hz>=(pitched?f0:answer.hz[0]));
    const hz=answer.hz.slice(from).filter(f=>f<=maxHz);
    fitted={hz,db:hz.map((f,i)=>row.radiatedDb[from+i]-GLOTTAL_DB_PER_DECADE*Math.log10(f/hz[0]))};
    poles=row.resonances;
  }else{
    const middle=samples.length/TWO,half=Math.min(middle,ENVELOPE_SECONDS*SAMPLE_RATE/TWO);
    const fit=lpcEnvelope(samples,Math.round(middle-half),Math.round(middle+half),SAMPLE_RATE,{...lpcOf(voice),...pitched&&{fromHz:f0}});
    fitted={hz:fit.hz,db:fit.db};poles=fit.formants;
  }
  // The envelope laid on the spectrum: by the mean of what the strong harmonics (or the strong part of the curve) stand over it.
  const strong=reference.filter(point=>point.db>-ALIGN_WITHIN_DB&&point.hz>=fitted.hz[0]&&point.hz<=fitted.hz[fitted.hz.length-1]);
  const lift=strong.length?strong.reduce((sum,point)=>sum+point.db-levelAt(fitted,point.hz),0)/strong.length:0;
  const laid={hz:fitted.hz,db:fitted.db.map(level=>level+lift)};
  const formants=poles.filter(pole=>pole.hz<=maxHz).slice(0,figureFormants(voice)).map((pole,i)=>({label:formantName(i+1),hz:pole.hz,db:levelAt(laid,pole.hz)}));
  return {label:voice.label,f0Hz:pitched?f0:null,stems,curve,envelope:laid,formants};
}
const figureFormants=voice=>voice.formants??MARKED_FORMANTS;

/**
 * A voice's view with its levels from its envelope's highest point, where they were from its strongest harmonic: so
 * that voices under one envelope show one curve in one place, however their harmonics sample it.
 */
function fromEnvelope(view){
  const top=Math.max(...view.envelope.db),lowered=points=>points&&points.map(point=>({...point,db:point.db-top}));
  return {...view,stems:lowered(view.stems),formants:lowered(view.formants),envelope:{hz:view.envelope.hz,db:view.envelope.db.map(level=>level-top)},
    curve:view.curve&&{hz:view.curve.hz,db:view.curve.db.map(level=>level-top)}};
}

/** Every voice's spectrum with its envelope: in panels on one frequency axis, each formant named with its frequency, or overlaid. */
export function renderEnvelope(figure,made,{style,page}){
  const layout=figure.layout??ENVELOPE_LAYOUTS[0],envelope=figure.envelope??ENVELOPES[0],maxHz=figure.maxHz??ENVELOPE_MAX_HZ;
  if(!ENVELOPE_LAYOUTS.includes(layout))throw new Error(`${figure.id}: no layout ${layout} (${ENVELOPE_LAYOUTS.join(', ')})`);
  if(!ENVELOPES.includes(envelope))throw new Error(`${figure.id}: no envelope ${envelope} (${ENVELOPES.join(', ')})`);
  const harmonics=figure.harmonics??HARMONICS[0];
  if(!HARMONICS.includes(harmonics))throw new Error(`${figure.id}: its harmonics are drawn as ${HARMONICS.join(' or ')}; got ${harmonics}`);
  const levelsFrom=figure.levelsFrom??LEVELS_FROM[0];
  if(!LEVELS_FROM.includes(levelsFrom))throw new Error(`${figure.id}: its levels are from the ${LEVELS_FROM.join(' or the ')}; got ${levelsFrom}`);
  // (`pitchSaid`: each voice's name ends with its pitch as measured, so that voices set at one pitch are seen to be:
  // the owner, 25 November 2026, "same pitch needs to match pitch exactly".)
  const word=wordsOf(ENVELOPE_WORDS,figure.words);
  const views=made.map(voice=>envelopeView(voice,{maxHz,envelope:voice.voice.envelope??envelope,harmonics,formantName:n=>fillWord(word.formant,{n})}))
    .map(view=>figure.pitchSaid&&view.f0Hz?{...view,label:fillWord(word.pitchLabel,{label:view.label,f0:FUNDAMENTAL,hz:view.f0Hz.toFixed(PITCH_DECIMALS)})}:view)
    .map(view=>levelsFrom==='envelope'?fromEnvelope(view):view);
  // (Whose formants are ruled down each panel, where the figure asks guides at all: one voice's down them all, or each
  // panel's own voice's -- `guides` a voice's place, or a list a panel, a voice's place or null.)
  const ruled=panel=>Array.isArray(figure.guides)?figure.guides[panel]??null:Number.isInteger(figure.guides)?figure.guides:null;
  const guides=layout==='overlay'?[]:views.map((_,panel)=>{
    const of=ruled(panel);
    if(of===null)return [];
    if(!views[of])throw new Error(`${figure.id}: panel ${panel+1}'s guides are voice ${of}'s, of ${views.length} voices`);
    return views[of].formants.map(({label,hz})=>({label,hz}));
  });
  const title=figure.title??figure.id;
  // (Spikes are drawn down to where the music book's charts draw a spectrum, 90 dB under its peak: a spike's shape is its skirts.)
  const rangeDb=figure.rangeDb??(harmonics==='spikes'?SPIKES_RANGE_DB:null);
  const svg=envelopeSvg({voices:views,title,layout,maxHz,guides,width:page.canvasWidth,titled:page.titled,...rangeDb&&{rangeDb},...figure.emphasis&&{emphasis:figure.emphasis},words:figure.words});
  const measures=made.map((voice,i)=>({...measuresOf(voice),envelope:voice.voice.envelope??envelope,envelopeFormantsHz:views[i].formants.map(f=>f.hz),
    harmonics:views[i].stems?.length??0}));
  return {id:figure.id,kind:figure.kind,title,svg:styled(svg,style,page),pdf:null,measures};
}

/**
 * The spacing of each voice's formants: its tract's first resonances, read off the tract (no singing), and the mean
 * gap between neighbours -- the last less the first, over the gaps between them.
 */
async function renderFormants(figure,solve,{style,page}){
  const count=figure.count??SPACED_FORMANTS,maxHz=figure.maxHz??ENVELOPE_MAX_HZ,voices=[],word=wordsOf(ENVELOPE_WORDS,figure.words);
  for(const voice of figure.voices){
    if(!voice.tract)throw new Error(`${figure.id}: ${voice.label??'a voice'} is a tract's (speaker, vowel): its formants are read off it`);
    const {speaker,vowel,variant=OWN_VARIANT}=voice.tract,answer=await solve({speaker,vowel,variant}),row=answer.rows[0];
    const poles=row.resonances.filter(pole=>pole.hz<=maxHz).slice(0,count);
    if(row.closed||poles.length<TWO)throw new Error(`${speaker} /${vowel}/: no two resonances under ${maxHz} Hz to space`);
    voices.push({label:voice.label,speaker:answer.speaker,vowel:row.vowel,variant:row.variant,tubeLengthCm:row.tubeLengthCm,
      formants:poles.map((pole,index)=>({label:fillWord(word.formant,{n:index+1}),hz:pole.hz,bandwidthHz:pole.bandwidthHz})),meanGapHz:(poles.at(-1).hz-poles[0].hz)/(poles.length-1)});
  }
  const title=figure.title??figure.id;
  if(figure.pitchHz!==undefined&&!(figure.pitchHz>0&&figure.pitchHz<maxHz))throw new Error(`${figure.id}: the pitch its voices are taken at is a frequency under ${maxHz} Hz`);
  const svg=formantSpacingSvg({voices,title,maxHz,width:page.canvasWidth,titled:page.titled,...figure.pitchHz&&{pitchHz:figure.pitchHz},words:figure.words});
  // (What a caption may say of it: the first and the second voice's mean gaps and their tracts' lengths. Its numbers as a table: a row a voice.)
  const most=Math.max(...voices.map(voice=>voice.formants.length));
  return {id:figure.id,kind:figure.kind,title,svg:styled(svg,style,page),pdf:null,
    measures:voices.map(({formants,...voice})=>({...voice,...figure.pitchHz&&{pitchHz:figure.pitchHz},tractResonancesHz:formants.map(f=>f.hz),bandwidthsHz:formants.map(f=>f.bandwidthHz)})),
    said:{firstGapHz:voices[0].meanGapHz,...voices[1]&&{secondGapHz:voices[1].meanGapHz},firstTubeCm:voices[0].tubeLengthCm,...voices[1]&&{secondTubeCm:voices[1].tubeLengthCm},
      ...voices[1]&&risesOf(voices[0].formants,voices[1].formants)},
    table:{columns:['',...Array.from({length:most},(_,index)=>`F${index+1} (Hz)`),'mean gap (Hz)','tract length (cm)'],
      rows:voices.map(voice=>[voice.label,...Array.from({length:most},(_,index)=>voice.formants[index]?voice.formants[index].hz.toFixed(0):''),voice.meanGapHz.toFixed(0),voice.tubeLengthCm.toFixed(1)])}};
}

/**
 * Each voice's tract as the tube the model sounds: its sections' lengths and areas as its vowel lays them, read off
 * the tract (no singing). What a caption may say of it: the first and the second voice's lengths.
 */
async function renderTube(figure,solve,{style,page}){
  const tubes=[];
  for(const voice of figure.voices){
    if(!voice.tract)throw new Error(`${figure.id}: ${voice.label??'a voice'} is a tract's (speaker, vowel): its tube is read off it`);
    const {speaker,vowel,variant=OWN_VARIANT}=voice.tract,answer=await solve({speaker,vowel,variant}),row=answer.rows[0];
    if(!row.tube)throw new Error(`${speaker} /${vowel}/: the tract's answer has no tube`);
    tubes.push({label:voice.label,speaker:answer.speaker,vowel:row.vowel,variant:row.variant,lengthCm:row.tube.lengthCm,areaCm2:row.tube.areaCm2,tubeLengthCm:row.tubeLengthCm});
  }
  const title=figure.title??figure.id;
  const svg=tubeSvg({tubes,title,width:page.canvasWidth,titled:page.titled});
  const measures=tubes.map(({lengthCm,areaCm2,...tube})=>{
    const narrowest=areaCm2.indexOf(Math.min(...areaCm2)),before=lengthCm.slice(0,narrowest).reduce((sum,length)=>sum+length,0);
    return {...tube,sections:lengthCm.length,narrowestCm2:areaCm2[narrowest],narrowestAtCm:before+lengthCm[narrowest]/TWO,widestCm2:Math.max(...areaCm2)};
  });
  return {id:figure.id,kind:figure.kind,title,svg:styled(svg,style,page),pdf:null,measures,
    said:{firstTubeCm:tubes[0].tubeLengthCm,...tubes[1]&&{secondTubeCm:tubes[1].tubeLengthCm}},
    table:{columns:['','length (cm)','narrowest (cm\u00b2)','at (cm from the glottis)','widest (cm\u00b2)'],
      rows:measures.map(m=>[m.label,m.tubeLengthCm.toFixed(1),m.narrowestCm2.toFixed(TWO),m.narrowestAtCm.toFixed(1),m.widestCm2.toFixed(TWO)])}};
}

/** How far a second voice's formants stand over the first's, the least and the most of them (percent): what a caption may say. */
function risesOf(first,second){
  const rises=first.slice(0,second.length).map((formant,index)=>(second[index].hz/formant.hz-1)*PERCENT);
  return {leastRise:Math.min(...rises),mostRise:Math.max(...rises)};
}

/** Groups of a speaker's vowels by their first two resonances, each group's times its speed. */
async function renderVowelSpace(figure,solve,{style,page}){
  if(!figure.groups?.length)throw new Error(`${figure.id}: no groups`);
  const groups=[];
  for(const group of figure.groups){
    const vowels=[];
    for(const vowel of group.vowels??SPACE_VOWELS){
      const answer=await solve({speaker:group.speaker,vowel,variant:group.variant??OWN_VARIANT}),row=answer.rows[0];
      if(row.closed||row.resonances.length<TWO)throw new Error(`${group.speaker} /${vowel}/: no two resonances to place it by`);
      const speed=group.speed??1;
      vowels.push({vowel,f1:row.resonances[0].hz*speed,f2:row.resonances[1].hz*speed});
    }
    groups.push({label:group.label,speaker:group.speaker,speed:group.speed??1,vowels});
  }
  const title=figure.title??figure.id;
  const svg=vowelSpaceSvg({groups,arrows:figure.arrows??[],title,width:page.canvasWidth,titled:page.titled,words:figure.words});
  return {id:figure.id,kind:figure.kind,title,svg:styled(svg,style,page),pdf:null,measures:groups};
}

/**
 * One of VocalWind's own figures drawn: `solve({speaker, vowel, variant})` answers the tract (native/voice-spectra's
 * JSON). Returns its SVG for print, in its style, and its measures.
 */
export async function renderTractFigure(figure,{solve}){
  if(!Object.hasOwn(tractFigureKinds,figure.kind))throw new Error(`no figure kind ${figure.kind} of VocalWind's own (${Object.keys(tractFigureKinds).join(', ')})`);
  if(figure.kind!=='vowelspace'&&!figure.voices?.length)throw new Error(`${figure.id}: no voices`);
  const style=styleOf(figure.style),page=pageOf(style,figure),on={style,page};
  if(figure.kind==='profile')return renderProfile(figure,solve,on);
  if(figure.kind==='tube')return renderTube(figure,solve,on);
  if(figure.kind==='formants')return renderFormants(figure,solve,on);
  if(figure.kind==='vowelspace')return renderVowelSpace(figure,solve,on);
  const made=[];
  for(const voice of figure.voices){
    if(SERVICE_VOICES.some(key=>voice[key]!==undefined)||voice.sing?.pitchOf!==undefined)
      throw new Error(`${figure.id}: ${voice.label??'a voice'} is a tract sung here (tract, sing); a mix, a recording, bursts, effects and another voice's pitch are the print-visualization service's`);
    made.push({voice,...await sungTract(voice,solve)});
  }
  return renderEnvelope(figure,made,on);
}

async function main(){
  const {values,positionals}=parseArgs({allowPositionals:true,options:{out:{type:'string'}}});
  if(!positionals.length||!values.out){
    console.error('usage: node render/print/tract-figures.mjs FIGURE.json... --out FOLDER');
    process.exit(USAGE_STATUS);
  }
  mkdirSync(values.out,{recursive:true});
  const solve=tractCache();
  for(const file of positionals){
    const read=JSON.parse(readFileSync(file,'utf8'));
    for(const figure of [read.figures??read].flat()){
      const {svg,...answered}=await renderTractFigure(figure,{solve});
      const name=String(figure.id??figure.kind).replace(/[^A-Za-z0-9 ._-]/g,'_');
      writeFileSync(join(values.out,`${name}.svg`),svg);
      writeFileSync(join(values.out,`${name}.json`),`${JSON.stringify(answered,null,2)}\n`);
      console.log(join(values.out,`${name}.svg`));
    }
  }
}

if(process.argv[1]===fileURLToPath(import.meta.url))await main();
