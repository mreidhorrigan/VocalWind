// A voice's spectra drawn as line art, in SVG, for print and for comparing voices side by side (docs/VOICE_EFFECTS.md):
// strokes alone, no fill and no colour, each voice or level told apart by its dash. Two drawings:
//   spectrogramSvg  time across, frequency up: the spectrogram's level lines (d3-contour's marching squares, ISC), with
//                   the formant tracks and the fundamental over them
//   spectrumSvg     frequency across, level up: long-term average spectra and VocalWind's transfer functions, with the
//                   formants marked
//   pitchSvg        time across, pitch up in cents: fundamentals' tracks over a tuning's steps, as a pitch corrector
//                   pulls a voice to them
//   flowSvg         a voice's signal flow: its voice module, then each effect, a row each, its stages in boxes
//                   left to right, joined by arrows, what enters from beside it (a carrier, a tuning) from above
//   profileSvg      the vocal tract's midsagittal profile (VocalWind's outlines, cm, the lips to the right) as each
//                   vowel lays it: overlaid, each its own dash, or a row of panels, at one scale, with a centimetre;
//                   each outline true to the model's points (outlinePath: straight where the model is, a tooth's
//                   edges and the larynx's walls, curved only where its points stand close and turn gently)
// What each line stands for is written on it (class and data- attributes: its level, its formant, its voice's label,
// its median), so that a drawing is checked by reading it, not by looking at it. Each drawing takes `titled`: false
// leaves its title out of the artwork (a printed figure's caption is its book's), the room it stood in given back.
import {contours} from '../vendor/voice-fx/d3-contour.mjs';
import {median} from './voice-analysis.js';
import {layoutWidth} from './text-measure.js';
import {SHARED_WORDS,filled,wordsOf} from '../shared/drawn-words.js';
import {placeLabel,segmentsOf} from './label-place.js';
import {CENTS_PER_OCTAVE,CENTS_PER_SEMITONE as SEMITONE_CENTS,DEGREES_PER_RADIAN,DECADE,MIDI_A4 as A4_KEY} from '../shared/units.js';
import VOCALWIND_AREA from '../../registry/method/vocalwind.json' with {type:'json'};
import {settingsIn,constantIn} from '../../registry/area.js';
import TABLES from './line-art.json' with {type:'json'};
import {deepFrozen} from '../shared/frozen.js';
import PHYSICS_CONSTANTS from '../../registry/physics/constants.json' with {type:'json'};
// Its choices, the registry's (registry/method/vocalwind.json: line-art).
export const LINE_ART_SETTINGS=settingsIn(VOCALWIND_AREA,'line-art');

// ---- the page: 720 by 360 points, margins for the axes' labels ----
const WIDTH=LINE_ART_SETTINGS.width;
const HEIGHT=LINE_ART_SETTINGS.height;
const MARGIN=LINE_ART_SETTINGS.margin;
// Where a drawing begins when its title is not drawn.
const UNTITLED_TOP=LINE_ART_SETTINGS.untitledTop;
const FONT_SIZE=LINE_ART_SETTINGS.fontSize;
const TITLE_SIZE=LINE_ART_SETTINGS.titleSize;
const TICK_LENGTH=LINE_ART_SETTINGS.tickLength;
const LABEL_GAP=LINE_ART_SETTINGS.labelGap;
// (The title two label gaps over the plot, a marker two ticks into it, an arrow's entry two label gaps clear of a title.)
const TITLE_GAPS=LINE_ART_SETTINGS.titleGaps,MARKER_TICKS=LINE_ART_SETTINGS.markerTicks,ENTRY_CLEAR_GAPS=LINE_ART_SETTINGS.entryClearGaps;
const AXIS_LABEL_GAP=LINE_ART_SETTINGS.axisLabelGap;
// Coordinates to a tenth of a point.
const PRECISION=LINE_ART_SETTINGS.precision;
// ---- strokes: the level lines thin, the tracks heavier; each later voice or level its own dash ----
const CONTOUR_STROKE=LINE_ART_SETTINGS.contourStroke;
const TRACK_STROKE=LINE_ART_SETTINGS.trackStroke;
const CURVE_STROKE=1;
const DASHES=Object.freeze(['', '6 3', '2 2', '8 3 2 3', '1 3', '12 4']);
// ---- the spectrogram's level lines: every 10 dB from -20 down to -70 (re a full-scale sine), to 5 kHz ----
const CONTOUR_LEVELS_DB=LINE_ART_SETTINGS.contourLevelsDb;
const SPECTROGRAM_MAX_HZ=LINE_ART_SETTINGS.spectrogramMaxHz;
// ---- the spectrum's view: 50 Hz to 5 kHz on a log axis, 70 dB from the top curve's peak ----
const SPECTRUM_MIN_HZ=LINE_ART_SETTINGS.spectrumMinHz;
const SPECTRUM_MAX_HZ=LINE_ART_SETTINGS.spectrumMaxHz;
const SPECTRUM_RANGE_DB=LINE_ART_SETTINGS.spectrumRangeDb;
const SPECTRUM_TICKS_HZ=LINE_ART_SETTINGS.spectrumTicksHz;
const DB_TICK_STEP=LINE_ART_SETTINGS.dbTickStep;
const HZ_TICK_STEP=LINE_ART_SETTINGS.hzTickStep;
const TIME_TICKS=LINE_ART_SETTINGS.timeTicks;
// ---- the tract's profile: a centimetre's bar, the panels' gap and the room under each for its label (points) ----
const SCALE_BAR_CM=1;
const PANEL_GAP=LINE_ART_SETTINGS.panelGap;
const PANEL_LABEL_ROOM=LINE_ART_SETTINGS.panelLabelRoom;
// A panel at most this high, where no head is drawn (points; a figure's 360, less its margins), and panels at most three across.
const PROFILE_PANEL_HEIGHT=HEIGHT-MARGIN.top-MARGIN.bottom;
const PROFILE_COLUMNS=LINE_ART_SETTINGS.profileColumns;
// ---- the signal flow: boxes' padding and text, the gaps between them and between modules, the arrows' heads (points) ----
const FLOW_PAD=LINE_ART_SETTINGS.flowPad;
const FLOW_LINE=LINE_ART_SETTINGS.flowLine;
const FLOW_GAP=LINE_ART_SETTINGS.flowGap;
const FLOW_ROW_GAP=LINE_ART_SETTINGS.flowRowGap;
const FLOW_HEADER=LINE_ART_SETTINGS.flowHeader;
const FLOW_SIDE_GAP=LINE_ART_SETTINGS.flowSideGap;
const ARROW_HEAD=LINE_ART_SETTINGS.arrowHead;
const MODULE_DASH='4 3';
const PROFILE_PARTS=Object.freeze(['upper','lower','tongue','epiglottis']);
// A curve through its points, as Catmull-Rom's: each segment's handles a sixth of the way to its neighbours' points.
const CATMULL_ROM=TABLES.CATMULL_ROM;
// ---- an outline of the tract is the model's own: straight where the model is (a tooth's edges, the larynx's walls, the
// tongue's front dropping to the mouth's floor), curved only through points that stand close and turn gently. A point
// where the outline turns more than 40 degrees is a corner; a stretch longer than 1.2 cm is straight; a curved
// stretch's handles reach a third of its own length along its ends' tangents (so that unequal spacing bows nothing) ----
const CORNER_DEGREES=LINE_ART_SETTINGS.cornerDegrees;
const STRAIGHT_OVER_CM=LINE_ART_SETTINGS.straightOverCm;
const HANDLE_SHARE=LINE_ART_SETTINGS.handleShare;
// ---- a head around the tract (headAround): the tract's upper incisor is drawn by its upper outline's points 21 to 27
// and its lower incisor by its lower outline's points 15 to 21 (VocalTractLab's outlines: the gum, the tooth's
// corners, the gum again), the upper one's edge its front and lowest corner, the lower one's its front and highest; the
// lower outline's points before point 8 (where the mouth's floor begins) are the larynx's and the hyoid's front walls,
// which with the epiglottis the neck holds inside it. The skin stands at least 1.4 cm before and under them (designed:
// no measure of this speaker's neck is in the model): the model's own neck and the line under its chin are moved
// forward and down as little as gives that room, found in steps of a millimetre up to 6 cm forward and 3 cm down. The
// head is drawn whole or from the bridge of its nose down (HEAD_SHOWN: its face, with no skull, crown or nape), cut
// 1 cm under the tract's lowest point ----
const TOOTH_POINTS=deepFrozen(TABLES.TOOTH_POINTS);
const LOWER_TOOTH_POINTS=deepFrozen(TABLES.LOWER_TOOTH_POINTS);
const FLOOR_POINT=TABLES.FLOOR_POINT;
const NECK_TISSUE_CM=LINE_ART_SETTINGS.neckTissueCm;
const NECK_STEP_CM=LINE_ART_SETTINGS.neckStepCm;
const NECK_FORWARD_CM=LINE_ART_SETTINGS.neckForwardCm;
const NECK_DOWN_CM=LINE_ART_SETTINGS.neckDownCm;
const HEAD_BELOW_CM=1;
// How much of a head a profile may draw around its tract: all of it, or its face alone (below, faceFrom).
export const HEAD_SHOWN=Object.freeze(['whole','face']);
// Far under the drawing (cm): where the head's two lines are joined, for asking what lies inside it.
const FAR_BELOW_CM=LINE_ART_SETTINGS.farBelowCm;
// ---- the tract's parts named on its first profile (profileSvg, `labels`): each name where it belongs -- the hard
// palate's 0.7 cm over the palate's highest point, the soft palate's 0.4 cm over the velum (point 12 of the upper
// outline), the tongue's in the tongue, the lips' 0.4 cm before them, the pharynx's and the vocal folds' 0.4 cm behind
// the pharynx's back wall (its point 7, and the glottis), the epiglottis's behind the wall with a thin stroke to its tip
// -- or as near as stands clear of every line (label-place.js). The view keeps room for them, 3.5 cm behind the tract,
// 2.2 before it and 1.4 over it ----
export const PART_NAMES=Object.freeze({hardPalate:'hard palate',softPalate:'soft palate',tongue:'tongue',lips:'lips',pharynx:'pharynx',epiglottis:'epiglottis',vocalFolds:'vocal folds'});
const NAME_CLEAR_CM=LINE_ART_SETTINGS.nameClearCm;
const NAME_OVER_PALATE_CM=LINE_ART_SETTINGS.nameOverPalateCm;
const NAME_ROOM_CM=LINE_ART_SETTINGS.nameRoomCm;
const WALL_POINT=TABLES.WALL_POINT;
const VELUM_POINT=TABLES.VELUM_POINT;
// A name may move this far from where it belongs to stand clear (cm).
const NAME_REACH_CM=LINE_ART_SETTINGS.nameReachCm;
// ---- the centimetre's bar: a rule with a tick at each end this high (points), so that it is not read as a line of the legend ----
const SCALE_TICK=LINE_ART_SETTINGS.scaleTick;
// A time axis's step: 1, 2 or 5 times a power of ten.
const NICE_STEPS=LINE_ART_SETTINGS.niceSteps;
// Formants are counted from F1.
const ORDINALS_FROM=1;
// ---- the pitch drawing: a tuning's steps a half step beyond the tracks, cents ticked every step ----
const STEP_DASH='1 2';
const TOLERANCE_DASH='5 3';
// The view holds the tracks from their 2nd to their 98th hundredth: a few frames a tracker reads far off (a glide's
// jump, a voice's first frame) are not drawn, and do not stretch the view.
const VIEW_QUANTILE=LINE_ART_SETTINGS.viewQuantile;
// A twelve-tone step's name (noteNames): the pitch classes from C, a semitone 100 cents, A4 the 69th key at 440 Hz.
const NOTE_NAMES=Object.freeze(['C','C#','D','Eb','E','F','F#','G','Ab','A','Bb','B']);
// The words these drawings write besides a figure's own labels, each registered here once and each a figure's own to
// give again (its `words`; public/shared/drawn-words.js; the tract's part names are profileSvg's `labels`, PART_NAMES):
// {hz} and {cm} stand for the number drawn there.
export const LINE_ART_WORDS=Object.freeze({time:SHARED_WORDS.time,frequency:SHARED_WORDS.frequency,level:SHARED_WORDS.level,levelFromPeak:'level (dB re peak)',
  pitch:'pitch',cents:'cents from {hz} Hz',scaleBar:'{cm} cm',notes:NOTE_NAMES});
// (A4: its 440 Hz the registry's physical constant, read by registry/area.js as VocalWind's public copy carries them --
// scripts/lib/vocalwind-files.mjs; its key, 69, MIDI's, units.js's MIDI_A4.)
const A4_HZ=constantIn(PHYSICS_CONSTANTS,'a4');
// The view reaches half a step beyond the highest and lowest steps the tracks come near.
const HALF_STEP=LINE_ART_SETTINGS.halfStep;
// The legend's sample line and its rows' pitch: under the plot's time or frequency axis, its entries side by side.
const LEGEND_LINE=LINE_ART_SETTINGS.legendLine;
const LEGEND_ROW=FONT_SIZE+LABEL_GAP;

const round=v=>Math.round(v*PRECISION)/PRECISION;
const topOf=titled=>titled?MARGIN.top:UNTITLED_TOP;
const titleText=(title,titled)=>titled?`<text x="${MARGIN.left}" y="${MARGIN.top-LABEL_GAP*TITLE_GAPS}" font-size="${TITLE_SIZE}" fill="black" stroke="none">${escape(title)}</text>`:'';
const escape=text=>String(text).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
const dash=index=>DASHES[index%DASHES.length]?` stroke-dasharray="${DASHES[index%DASHES.length]}"`:'';
function niceStep(span,count){
  const raw=Math.max(span,Number.EPSILON)/count,magnitude=DECADE**Math.floor(Math.log10(raw));
  return NICE_STEPS.map(m=>m*magnitude).find(step=>step>=raw);
}
// (`below`: room under the drawing's axis, for its legend.)
function frame({title,width,height,titled=true,below=0}){
  const plot={left:MARGIN.left,top:topOf(titled),right:width-MARGIN.right,bottom:height-MARGIN.bottom},whole=round(height+below);
  const open=`<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${whole}" viewBox="0 0 ${width} ${whole}" `+
    `font-family="Helvetica, Arial, sans-serif" font-size="${FONT_SIZE}" fill="none" stroke="black">`+
    `<title>${escape(title)}</title>${titleText(title,titled)}`+
    `<rect class="plot" x="${plot.left}" y="${plot.top}" width="${round(plot.right-plot.left)}" height="${round(plot.bottom-plot.top)}" stroke-width="${CURVE_STROKE}"/>`;
  return {plot,open};
}
function xTicks(plot,ticks,x,label,name){
  const marks=ticks.map(value=>{const at=round(x(value));return `<line x1="${at}" y1="${plot.bottom}" x2="${at}" y2="${plot.bottom+TICK_LENGTH}"/>`+
    `<text x="${at}" y="${plot.bottom+TICK_LENGTH+FONT_SIZE}" text-anchor="middle" fill="black" stroke="none">${escape(label(value))}</text>`}).join('');
  return `<g class="x-axis">${marks}<text x="${round((plot.left+plot.right)/2)}" y="${plot.bottom+AXIS_LABEL_GAP}" text-anchor="middle" fill="black" stroke="none">${escape(name)}</text></g>`;
}
function yTicks(plot,ticks,y,label,name){
  const marks=ticks.map(value=>{const at=round(y(value));return `<line x1="${plot.left-TICK_LENGTH}" y1="${at}" x2="${plot.left}" y2="${at}"/>`+
    `<text x="${plot.left-TICK_LENGTH-LABEL_GAP}" y="${round(at+FONT_SIZE/2-1)}" text-anchor="end" fill="black" stroke="none">${escape(label(value))}</text>`}).join('');
  const middle=round((plot.top+plot.bottom)/2);
  return `<g class="y-axis">${marks}<text x="${MARGIN.left-AXIS_LABEL_GAP-TICK_LENGTH-LABEL_GAP}" y="${middle}" text-anchor="middle" fill="black" stroke="none" `+
    `transform="rotate(-90 ${MARGIN.left-AXIS_LABEL_GAP-TICK_LENGTH-LABEL_GAP} ${middle})">${escape(name)}</text></g>`;
}
/**
 * A legend under a plot's axis, from `top` down: each entry ({label, width, dash}) its sample stroke and its label, side by
 * side, a new row where one would pass the plot's right edge. -> {room (points), svg}
 */
function legendBelow(left,right,top,entries){
  let at=left,row=0;
  const placed=entries.map(entry=>{const wide=LEGEND_LINE+LABEL_GAP+layoutWidth(entry.label,FONT_SIZE);
    if(at>left&&at+wide>right){row++;at=left}
    const spot={...entry,left:at,row};at+=wide+LEGEND_LINE/2;return spot});
  const svg=placed.map(entry=>{const baseline=round(top+(entry.row+1)*LEGEND_ROW-LABEL_GAP),mid=round(baseline-FONT_SIZE/2+1),x=round(entry.left);
    return `<g class="legend-entry"><line x1="${x}" y1="${mid}" x2="${round(x+LEGEND_LINE)}" y2="${mid}" stroke-width="${entry.width}"${entry.dash}/>`+
      `<text x="${round(x+LEGEND_LINE+LABEL_GAP)}" y="${baseline}" fill="black" stroke="none">${escape(entry.label)}</text></g>`}).join('');
  return {room:placed.length?(row+1)*LEGEND_ROW:0,svg};
}
// A track as strokes: one path, broken where a value is missing or out of view.
function trackPath(xs,ys,x,y,inView){
  let d='',drawing=false;
  for(let i=0;i<xs.length;i++){
    const value=ys[i];
    if(value===null||value===undefined||!Number.isFinite(value)||!inView(value)){drawing=false;continue}
    d+=`${drawing?'L':'M'}${round(x(xs[i]))} ${round(y(value))}`;drawing=true;
  }
  return d;
}

/**
 * The spectrogram as level lines, with tracks over it. `spec` is voice-analysis.js's spectrogram; `formants` its
 * formantTrack; `f0` its f0Track. Returns the SVG's text.
 */
export function spectrogramSvg({spec,formants=null,f0=null,title='Spectrogram',levelsDb=CONTOUR_LEVELS_DB,maxHz=SPECTROGRAM_MAX_HZ,width=WIDTH,height=HEIGHT,titled=true,words={}}){
  const said=wordsOf(LINE_ART_WORDS,words);
  const {plot,open}=frame({title,width,height,titled});
  const bins=Math.min(spec.bins,Math.floor(maxHz/spec.binHz)+1),columns=spec.frames.length;
  const duration=spec.times.length?spec.times.at(-1)+spec.hopSeconds/2:0,start=spec.times.length?spec.times[0]-spec.hopSeconds/2:0;
  const x=t=>plot.left+(t-start)/Math.max(duration-start,Number.EPSILON)*(plot.right-plot.left);
  const y=hz=>plot.bottom-hz/maxHz*(plot.bottom-plot.top);
  // The grid, time along x and frequency along y: d3-contour's value at (i, j) is values[i + j columns], its
  // coordinates the cells' corners, so cell i spans [i, i + 1) -- frame i's time, less half a hop, onward.
  const values=new Float64Array(columns*bins);
  for(let i=0;i<columns;i++)for(let j=0;j<bins;j++)values[i+j*columns]=spec.frames[i][j];
  const gridX=gx=>plot.left+gx/Math.max(1,columns)*(plot.right-plot.left);
  const gridY=gy=>plot.bottom-gy*spec.binHz/maxHz*(plot.bottom-plot.top);
  const levels=[...levelsDb].sort((a,b)=>a-b);
  const lines=columns&&bins>1?contours().size([columns,bins]).thresholds(levels)(values):[];
  const contourPaths=lines.map((contour,index)=>{
    const d=contour.coordinates.map(polygon=>polygon.map(ring=>`M${ring.map(([gx,gy])=>`${round(gridX(gx))} ${round(gridY(gy))}`).join('L')}Z`).join('')).join('');
    return `<path class="contour" data-level-db="${contour.value}" stroke-width="${CONTOUR_STROKE}"${dash(levels.length-1-index)} d="${d}"/>`;
  }).join('');
  let tracks='';
  if(formants){
    const count=Math.max(0,...formants.formants.map(f=>f?.length??0));
    for(let k=0;k<count;k++){
      const ys=formants.formants.map(f=>f?.[k]??null);
      tracks+=`<path class="formant" data-formant="F${k+ORDINALS_FROM}" data-median-hz="${round(median(ys)??NaN)}" stroke-width="${TRACK_STROKE}"`+
        ` d="${trackPath(formants.times,ys,x,y,hz=>hz<=maxHz)}"/>`;
    }
  }
  if(f0)tracks+=`<path class="f0" data-median-hz="${round(median(f0.hz)??NaN)}" stroke-width="${TRACK_STROKE}"${dash(1)}`+
    ` d="${trackPath(f0.times,f0.hz,x,y,hz=>hz<=maxHz)}"/>`;
  const step=niceStep(duration-start,TIME_TICKS),timeTicks=[];
  for(let t=Math.ceil(start/step)*step;t<=duration+Number.EPSILON;t+=step)timeTicks.push(t);
  const hzTicks=[];for(let hz=0;hz<=maxHz;hz+=HZ_TICK_STEP)hzTicks.push(hz);
  return `${open}<g class="contours">${contourPaths}</g><g class="tracks">${tracks}</g>`+
    xTicks(plot,timeTicks,x,t=>round(t),said.time)+yTicks(plot,hzTicks,y,hz=>hz,said.frequency)+'</svg>';
}

/**
 * Spectra as curves: `curves` [{label, hz, db, kind}] (kind: 'average' for a long-term average spectrum, 'transfer'
 * for a tract's transfer function), each normalized so its peak in view is at 0 dB when `normalize`; `markers`
 * [{label, hz}] drawn as ticks along the top. Returns the SVG's text.
 */
export function spectrumSvg({curves,markers=[],title='Spectrum',minHz=SPECTRUM_MIN_HZ,maxHz=SPECTRUM_MAX_HZ,rangeDb=SPECTRUM_RANGE_DB,normalize=true,width=WIDTH,height=HEIGHT,titled=true,words={}}){
  const said=wordsOf(LINE_ART_WORDS,words);
  const legend=legendBelow(MARGIN.left,width-MARGIN.right,height,curves.map((curve,index)=>({label:curve.label,width:CURVE_STROKE,dash:dash(index)})));
  const {plot,open}=frame({title,width,height,titled,below:legend.room});
  const inView=hz=>hz>=minHz&&hz<=maxHz;
  const shown=curves.map(curve=>{
    const peak=Math.max(...curve.hz.map((hz,i)=>inView(hz)?curve.db[i]:-Infinity));
    return {...curve,offset:normalize&&Number.isFinite(peak)?-peak:0,peak};
  });
  const top=normalize?0:Math.max(...shown.map(c=>c.peak)),bottom=top-rangeDb;
  const x=hz=>plot.left+Math.log(hz/minHz)/Math.log(maxHz/minHz)*(plot.right-plot.left);
  const y=db=>plot.top+(top-Math.max(bottom,Math.min(top,db)))/rangeDb*(plot.bottom-plot.top);
  // (A point out of view is left out: the stroke stops there.)
  const clipped=shown.map((curve,index)=>{
    const ys=curve.hz.map((hz,i)=>inView(hz)?curve.db[i]+curve.offset:null);
    return `<path class="spectrum ${escape(curve.kind??'average')}" data-label="${escape(curve.label)}" data-peak-db="${round(curve.peak)}"`+
      ` stroke-width="${CURVE_STROKE}"${dash(index)} d="${trackPath(curve.hz,ys,x,y,()=>true)}"/>`;
  }).join('');
  const marks=markers.filter(m=>inView(m.hz)).map(m=>{const at=round(x(m.hz));
    return `<g class="marker" data-label="${escape(m.label)}" data-hz="${round(m.hz)}"><line x1="${at}" y1="${plot.top}" x2="${at}" y2="${plot.top+TICK_LENGTH*MARKER_TICKS}"/>`+
      `<text x="${at}" y="${plot.top+TICK_LENGTH*MARKER_TICKS+FONT_SIZE}" text-anchor="middle" fill="black" stroke="none">${escape(m.label)}</text></g>`}).join('');
  const dbTicks=[];for(let db=top;db>=bottom;db-=DB_TICK_STEP)dbTicks.push(db);
  return `${open}<g class="curves">${clipped}</g><g class="markers">${marks}</g><g class="legend">${legend.svg}</g>`+
    xTicks(plot,SPECTRUM_TICKS_HZ.filter(inView),x,hz=>hz,said.frequency)+yTicks(plot,dbTicks,y,db=>round(db),normalize?said.levelFromPeak:said.level)+'</svg>';
}

/**
 * How far a fundamental's track (`hz`, a frame each) stands from a tuning's steps (`stepCents` apart, from
 * `referenceHz`): the root mean square of each sounding frame's distance from its nearest step (cents), and, with
 * `toleranceCents`, the share of those frames within it.
 */
export function offStep(hz,{referenceHz,stepCents,toleranceCents=null}){
  const off=hz.filter(f=>Number.isFinite(f)&&f>0).map(f=>{const cents=CENTS_PER_OCTAVE*Math.log2(f/referenceHz);return cents-Math.round(cents/stepCents)*stepCents});
  return {rmsCents:Math.sqrt(off.reduce((sum,d)=>sum+d*d,0)/Math.max(1,off.length)),
    within:toleranceCents?off.filter(d=>Math.abs(d)<=toleranceCents).length/Math.max(1,off.length):null};
}

/**
 * Fundamentals' tracks against a tuning: `tracks` [{label, times, hz}] (voice-analysis.js's f0Track, labelled), drawn in
 * cents from `referenceHz`, over a dotted line at each step `stepCents` apart. Each track carries its median and its
 * root-mean-square distance from its nearest step (data-rms-off-step-cents), each step its cents. With `toleranceCents`,
 * each track says the share of its frames within that of a step (data-within-tolerance); the tolerance itself is
 * drawn -- a dashed line that far above and below each step -- only with `toleranceLines` (the owner, 24 November
 * 2026: "just one horizontal line per note would be correct"). With `noteNames` (a tuning of semitones), each step is named as a note (A3, Bb3) in place
 * of its cents. The view holds the tracks but for their farthest frames (VIEW_QUANTILE). Returns the SVG's text.
 */
export function pitchSvg({tracks,referenceHz,stepCents,toleranceCents=null,toleranceLines=false,noteNames=false,title='Pitch',width=WIDTH,height=HEIGHT,titled=true,words={}}){
  const said=wordsOf(LINE_ART_WORDS,words),notes=said.notes;
  if(notes.length!==NOTE_NAMES.length)throw new Error(`the notes are named ${NOTE_NAMES.length}, from C; got ${notes.length}`);
  const legend=legendBelow(MARGIN.left,width-MARGIN.right,height,tracks.map((track,index)=>({label:track.label,width:TRACK_STROKE,dash:dash(index)})));
  const {plot,open}=frame({title,width,height,titled,below:legend.room});
  const cents=hz=>CENTS_PER_OCTAVE*Math.log2(hz/referenceHz);
  const shown=tracks.map(track=>({...track,cents:track.hz.map(hz=>Number.isFinite(hz)&&hz>0?cents(hz):null)}));
  const all=shown.flatMap(t=>t.cents.filter(c=>c!==null)).sort((a,b)=>a-b),cut=Math.floor(all.length*VIEW_QUANTILE);
  const low=(Math.floor(all[cut]/stepCents)-HALF_STEP)*stepCents,high=(Math.ceil(all[all.length-1-cut]/stepCents)+HALF_STEP)*stepCents;
  const named=noteNames&&stepCents%SEMITONE_CENTS===0;
  const noteOf=c=>{const key=Math.round(A4_KEY+(CENTS_PER_OCTAVE*Math.log2(referenceHz/A4_HZ)+c)/SEMITONE_CENTS),octave=Math.floor(key/notes.length)-1;
    return `${notes[(key%notes.length+notes.length)%notes.length]}${octave}`};
  const end=Math.max(...shown.map(t=>t.times.at(-1)??0));
  const x=t=>plot.left+t/Math.max(end,Number.EPSILON)*(plot.right-plot.left);
  const y=c=>plot.bottom-(c-low)/(high-low)*(plot.bottom-plot.top);
  const steps=[];for(let c=Math.ceil(low/stepCents)*stepCents;c<=high;c+=stepCents)steps.push(c);
  const grid=steps.map(c=>`<line class="step" data-cents="${round(c)}" x1="${plot.left}" y1="${round(y(c))}" x2="${plot.right}" y2="${round(y(c))}" stroke-width="${CONTOUR_STROKE}" stroke-dasharray="${STEP_DASH}"/>`).join('')+
    (toleranceCents&&toleranceLines?steps.flatMap(c=>[c-toleranceCents,c+toleranceCents]).filter(c=>c>low&&c<high).map(c=>`<line class="tolerance" data-cents="${round(c)}" x1="${plot.left}" y1="${round(y(c))}" x2="${plot.right}" y2="${round(y(c))}" stroke-width="${CONTOUR_STROKE}" stroke-dasharray="${TOLERANCE_DASH}"/>`).join(''):'');
  const paths=shown.map((track,index)=>{
    const {rmsCents:rms,within:share}=offStep(track.hz,{referenceHz,stepCents,toleranceCents});
    const within=toleranceCents?` data-within-tolerance="${Number(share.toFixed(2))}"`:'';
    return `<path class="pitch" data-label="${escape(track.label)}" data-median-hz="${round(median(track.hz.filter(hz=>Number.isFinite(hz)&&hz>0))??NaN)}"`+
      ` data-rms-off-step-cents="${round(rms)}"${within} stroke-width="${TRACK_STROKE}"${dash(index)} d="${trackPath(track.times,track.cents,x,y,c=>c>=low&&c<=high)}"/>`;
  }).join('');
  const step=niceStep(end,TIME_TICKS),timeTicks=[];
  for(let t=0;t<=end+Number.EPSILON;t+=step)timeTicks.push(t);
  return `${open}<g class="steps">${grid}</g><g class="tracks">${paths}</g><g class="legend">${legend.svg}</g>`+
    xTicks(plot,timeTicks,x,t=>round(t),said.time)+yTicks(plot,steps,y,c=>named?noteOf(c):round(c),named?said.pitch:filled(said.cents,{hz:round(referenceHz)}))+'</svg>';
}

/** A smooth path through points (Catmull-Rom as cubic Beziers), mapped by `at` ([x, y] cm -> [x, y] points). */
function smoothPath(points,at){
  const p=points.map(at);
  if(p.length<=1)return '';
  let d=`M${round(p[0][0])},${round(p[0][1])}`;
  for(let i=0;i<p.length-1;i++){
    const a=p[Math.max(0,i-1)],b=p[i],c=p[i+1],next=Math.min(p.length-1,i+1),e=p[Math.min(p.length-1,next+1)];
    const h1=[b[0]+(c[0]-a[0])/CATMULL_ROM,b[1]+(c[1]-a[1])/CATMULL_ROM],h2=[c[0]-(e[0]-b[0])/CATMULL_ROM,c[1]-(e[1]-b[1])/CATMULL_ROM];
    d+=`C${round(h1[0])},${round(h1[1])} ${round(h2[0])},${round(h2[1])} ${round(c[0])},${round(c[1])}`;
  }
  return d;
}

/**
 * An outline of the tract as a path, true to its points ([x, y] cm, mapped by `at` to points on the page): doubled
 * points taken once; a stretch straight where it is long or where either end is a corner or the outline's end; the
 * other stretches cubic curves whose tangent at each point runs along the line joining its neighbours.
 */
export function outlinePath(points,at){
  const p=points.filter((q,i)=>i===0||q[0]!==points[i-1][0]||q[1]!==points[i-1][1]);
  if(p.length<=1)return '';
  const length=(a,b)=>Math.hypot(b[0]-a[0],b[1]-a[1]);
  // A point is smooth where the outline passes through it turning gently, between stretches short enough to curve.
  const smooth=p.map((q,i)=>{
    if(i===0||i===p.length-1)return false;
    const a=p[i-1],c=p[i+1],u=[q[0]-a[0],q[1]-a[1]],v=[c[0]-q[0],c[1]-q[1]],n=Math.hypot(...u)*Math.hypot(...v);
    const turn=Math.acos(Math.max(-1,Math.min(1,(u[0]*v[0]+u[1]*v[1])/n)))*DEGREES_PER_RADIAN;
    return turn<=CORNER_DEGREES&&length(a,q)<=STRAIGHT_OVER_CM&&length(q,c)<=STRAIGHT_OVER_CM;
  });
  const tangent=i=>{const a=p[i-1],c=p[i+1],n=length(a,c)||1;return [(c[0]-a[0])/n,(c[1]-a[1])/n]};
  const on=q=>{const [x,y]=at(q);return `${round(x)},${round(y)}`};
  let d=`M${on(p[0])}`;
  for(let i=0;i+1<p.length;i++){
    const b=p[i],c=p[i+1],reach=length(b,c)*HANDLE_SHARE;
    if(!smooth[i]&&!smooth[i+1]){d+=`L${on(c)}`;continue}
    // (A corner's or an end's handle lies along the stretch itself.)
    const along=[(c[0]-b[0])/(length(b,c)||1),(c[1]-b[1])/(length(b,c)||1)],from=smooth[i]?tangent(i):along,to=smooth[i+1]?tangent(i+1):along;
    d+=`C${on([b[0]+from[0]*reach,b[1]+from[1]*reach])} ${on([c[0]-to[0]*reach,c[1]-to[1]*reach])} ${on(c)}`;
  }
  return d;
}

/** A line's parts within a rectangle ([[minX, minY], [maxX, maxY]]): each run of its points inside, cut where it crosses the edge. */
function within(points,[[minX,minY],[maxX,maxY]]){
  const inside=q=>q[0]>=minX&&q[0]<=maxX&&q[1]>=minY&&q[1]<=maxY;
  // Where the stretch from an inside point `a` to an outside point `b` leaves the rectangle.
  const leaves=(a,b)=>{
    let t=1;
    for(const [k,low,high] of [[0,minX,maxX],[1,minY,maxY]]){
      if(b[k]<low)t=Math.min(t,(low-a[k])/(b[k]-a[k]));
      if(b[k]>high)t=Math.min(t,(high-a[k])/(b[k]-a[k]));
    }
    return [a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t];
  };
  const runs=[];let run=null;
  points.forEach((q,i)=>{
    if(inside(q)){
      if(!run){run=[];runs.push(run);if(i>0)run.push(leaves(q,points[i-1]))}
      run.push(q);
    }else if(run){run.push(leaves(points[i-1],q));run=null}
  });
  return runs;
}

/**
 * A head's profile laid around a tract (`head`: render/print/head-profile.json, an open model's profile in cm from
 * its upper incisors' edge, from the back of its neck over its crown and face to its lips, and from its lower lip down
 * the front of its neck; `scale` its size against the model's own): its skull and face stand where the tract's upper
 * incisor puts them; its upper lip is drawn out to the tract's own upper lip, from nothing under the nose; its chin goes
 * with the tract's jaw, moved whole by what its lower incisor is from the model's, and its lower lip is drawn from the
 * tract's own lower lip to the fold over the chin, where it goes with the jaw. The line under its chin leaves the jaw
 * to meet its neck, and its neck stands `neck` ({dx, dy} cm: neckFor) forward and down of the model's own, which
 * stands behind a speaker's larynx; under the model's neck it runs straight down. Context for the eye: the tract
 * inside it is the model's, the head is not.
 * -> {upper, lower, underNose, neckFrom}: two lines of [x, y] cm in the tract's coordinates, the upper from the back
 * of the neck to the lips, the lower from the lips down the neck; and where in each the part of the head that is the
 * same whatever the tract's shape ends (the upper's point under the nose) and begins (the lower's neck).
 */
export function headAround(profile,head,scale=1,neck={dx:0,dy:0}){
  const tooth=profile.upper.slice(...TOOTH_POINTS).reduce((best,q)=>q[0]-q[1]>best[0]-best[1]?q:best);
  const lowerTooth=profile.lower.slice(...LOWER_TOOTH_POINTS).reduce((best,q)=>q[0]+q[1]>best[0]+best[1]?q:best);
  const placed=([x,y])=>[tooth[0]+scale*x,tooth[1]+scale*y];
  const {underNose,lipsMeet,foldUnderLip,underChin}=head.landmarks;
  const upper=head.upper.map(placed),lipEnd=profile.upper.at(-1),drawn=[lipEnd[0]-upper[lipsMeet][0],lipEnd[1]-upper[lipsMeet][1]];
  for(let i=underNose+1;i<=lipsMeet;i++){const share=(i-underNose)/(lipsMeet-underNose);upper[i]=[upper[i][0]+drawn[0]*share,upper[i][1]+drawn[1]*share]}
  const rest=head.lower.slice(0,underChin+1).map(placed),modelTooth=placed(head.lowerIncisor),lowerLipEnd=profile.lower.at(-1);
  const jaw=[lowerTooth[0]-modelTooth[0],lowerTooth[1]-modelTooth[1]],lip=[lowerLipEnd[0]-rest[0][0],lowerLipEnd[1]-rest[0][1]];
  const lower=rest.map(([x,y],i)=>{const share=Math.min(1,i/foldUnderLip);return [x+lip[0]+(jaw[0]-lip[0])*share,y+lip[1]+(jaw[1]-lip[1])*share]});
  // Under the chin to the neck: the jaw's move giving way to the neck's along the line, by its length; the neck after.
  const after=head.lower.slice(underChin).map(placed);
  const turns=after.findIndex((q,i)=>i+1<after.length&&Math.abs(after[i+1][1]-q[1])>Math.abs(after[i+1][0]-q[0]));
  const corner=turns<0?after.length-1:turns,along=[0];
  for(let i=1;i<=corner;i++)along.push(along[i-1]+Math.hypot(after[i][0]-after[i-1][0],after[i][1]-after[i-1][1]));
  for(let i=1;i<after.length;i++){
    const share=i<=corner?along[i]/(along[corner]||1):1;
    lower.push([after[i][0]+jaw[0]*(1-share)+neck.dx*share,after[i][1]+jaw[1]*(1-share)+neck.dy*share]);
  }
  return {upper,lower,underNose,neckFrom:underChin+corner};
}

/**
 * Where a head's face begins in its upper line (`upper`: from the back of the neck over the crown to the lips): the
 * bridge of its nose, the point farthest back between its brow and the tip of its nose, found going up from the tip
 * while the line still runs backward. Everything before it -- the brow, the crown, the back of the head and the nape --
 * is no part of the face.
 */
export function faceFrom(upper,landmarks){
  let bridge=landmarks.noseTip;
  while(bridge>0&&upper[bridge-1][0]<=upper[bridge][0])bridge--;
  return bridge;
}

/** The tract's parts its neck holds: the larynx's and the hyoid's front walls (the lower outline before the mouth's floor) and the epiglottis. */
const heldInNeck=profile=>[...profile.lower.slice(0,FLOOR_POINT),...(profile.epiglottis??[])];

/** Whether `point` lies within the head whose lines are `upper` and `lower`, joined far under the drawing. */
function withinHead(point,upper,lower){
  const outline=[[upper[0][0],upper[0][1]-FAR_BELOW_CM],...upper,...lower,[lower.at(-1)[0],lower.at(-1)[1]-FAR_BELOW_CM]];
  let found=false;
  for(let k=0;k<outline.length;k++){const [ax,ay]=outline[k],[bx,by]=outline[(k+1)%outline.length];
    if((ay>point[1])!==(by>point[1])&&point[0]<ax+(point[1]-ay)*(bx-ax)/(by-ay))found=!found}
  return found;
}
const toPolyline=(c,points)=>Math.min(...points.slice(1).map((q,k)=>{const p=points[k],vx=q[0]-p[0],vy=q[1]-p[1],l=vx*vx+vy*vy,u=l?Math.max(0,Math.min(1,((c[0]-p[0])*vx+(c[1]-p[1])*vy)/l)):0;
  return Math.hypot(p[0]+u*vx-c[0],p[1]+u*vy-c[1])}));

/**
 * How far forward and down the head's neck stands from the model's own ({dx, dy} cm), the least that keeps every one of
 * `profiles`' larynx, hyoid and epiglottis inside the neck with NECK_TISSUE_CM of it before and under them -- one neck
 * for every shape the figure draws, as one speaker's.
 */
export function neckFor(profiles,head,scale=1){
  const steps=n=>Array.from({length:Math.round(n/NECK_STEP_CM)+1},(_,k)=>k*NECK_STEP_CM);
  const tried=steps(NECK_FORWARD_CM).flatMap(dx=>steps(NECK_DOWN_CM).map(down=>({dx,dy:-down}))).sort((a,b)=>a.dx-a.dy-(b.dx-b.dy));
  const holds=neck=>profiles.every(profile=>{
    const {upper,lower}=headAround(profile,head,scale,neck),under=[...lower.slice(head.landmarks.underChin),[lower.at(-1)[0],lower.at(-1)[1]-FAR_BELOW_CM]];
    return heldInNeck(profile).every(q=>withinHead(q,upper,lower)&&toPolyline(q,under)>=NECK_TISSUE_CM);
  });
  return tried.find(holds)??tried.at(-1);
}

/**
 * The tract's midsagittal profile for each of `profiles` ([{label, upper, lower, tongue, epiglottis, centreLine}],
 * VocalWind's outlines, [x, y] cm): `layout` 'overlay' draws them in one panel, each its own dash; 'panels' in rows of
 * `columns`, each solid, its label under it. Each tract is closed at its glottis, a stroke across its tube's lowest end
 * (the vocal folds, seen from the side). Every panel is at one scale, the largest that fits a panel `width` points wide
 * and at most `panelHeight` points high (with a head, by default, as high as its width gives it); under them, a
 * centimetre's bar and the legend. The tongue's line says where its highest point stands (data-highest-cm), each
 * profile how far its lips reach forward and its larynx down. `aroundHead` (render/print/head-profile.json) draws a
 * head's profile around each tract (headAround, one neck for all: neckFor), at `headScale` times the model's size, cut
 * 1 cm under the tract: all of it (`headShown` 'whole'), or its face alone ('face': from the bridge of the nose down
 * the nose, the lips and the chin to the front of the neck, with no skull, crown or nape, for a drawing that is about
 * the tract and needs the head only to say which way it faces). Overlaid, what the shapes share of it -- the skull and
 * face, the neck -- is drawn once, solid, and what each moves -- the lips, the chin -- in its own dash. `labels` (true, or names of its own by part:
 * PART_NAMES) names the tract's parts on the first profile, where the profiles share one panel, each clear of the lines.
 */
export function profileSvg({profiles,title='Vocal tract',layout='overlay',columns=PROFILE_COLUMNS,centreLine=false,width=WIDTH,panelHeight=null,titled=true,
  aroundHead=null,headScale=1,headShown=HEAD_SHOWN[0],labels=null,scaleBarCm=SCALE_BAR_CM,words={}}){
  const barSaid=filled(wordsOf(LINE_ART_WORDS,words).scaleBar,{cm:scaleBarCm});
  if(!HEAD_SHOWN.includes(headShown))throw new Error(`a head is drawn ${HEAD_SHOWN.join(' or ')}: no ${headShown}`);
  const head=topOf(titled);
  const parts=profile=>PROFILE_PARTS.filter(k=>profile[k]?.length);
  const tract=profiles.flatMap(profile=>parts(profile).flatMap(k=>profile[k]));
  const cutAt=Math.min(...tract.map(q=>q[1]))-HEAD_BELOW_CM;
  // Each head's lines, cut under the tract: what the shapes share of it, and what each moves.
  const neck=aroundHead?neckFor(profiles,aroundHead,headScale):null;
  const cut=line=>within(line,[[-Infinity,cutAt],[Infinity,Infinity]]);
  const heads=aroundHead?profiles.map(profile=>{
    const {upper,lower,underNose,neckFrom}=headAround(profile,aroundHead,headScale,neck);
    const down=[...lower,[lower.at(-1)[0],cutAt-HEAD_BELOW_CM]];
    // (Its face alone: the upper line from the bridge of the nose, where its skull's line would have come round.)
    const from=headShown==='face'?faceFrom(upper,aroundHead.landmarks):0;
    return {skull:cut(upper.slice(from,underNose+1)),lips:cut(upper.slice(underNose)),chin:cut(down.slice(0,neckFrom+1)),neck:cut(down.slice(neckFrom))};
  }):[];
  const shared=layout==='overlay';
  const headRuns=(h,index)=>[...(!shared||index===0?[...h.skull,...h.neck]:[]),...h.lips,...h.chin];
  // (The names' room: two corners of what they may reach, counted with the lines.)
  const named=labels?[[Math.min(...tract.map(q=>q[0]))-NAME_ROOM_CM.behind,Math.max(...tract.map(q=>q[1]))+NAME_ROOM_CM.over],[Math.max(...tract.map(q=>q[0]))+NAME_ROOM_CM.before,Math.min(...tract.map(q=>q[1]))]]:[];
  const all=[...tract,...heads.flatMap((h,i)=>headRuns(h,i)).flat(),...named];
  const minX=Math.min(...all.map(q=>q[0])),maxX=Math.max(...all.map(q=>q[0]));
  const minY=Math.min(...all.map(q=>q[1])),maxY=Math.max(...all.map(q=>q[1]));
  const panels=layout==='panels'?profiles.length:1,across=Math.min(panels,columns),rows=Math.ceil(panels/across);
  const inner=width-MARGIN.left-MARGIN.right,room=(inner-(across-1)*PANEL_GAP)/across;
  const highest=panelHeight??(aroundHead?Infinity:PROFILE_PANEL_HEIGHT);
  const scale=Math.min(room/(maxX-minX),highest/(maxY-minY));
  const panelWidth=(maxX-minX)*scale,tall=(maxY-minY)*scale,label=layout==='panels'?PANEL_LABEL_ROOM:0;
  const first=MARGIN.left+(inner-(across*panelWidth+(across-1)*PANEL_GAP))/2,bottom=head+rows*(tall+label)+(rows-1)*PANEL_GAP;
  const height=round(bottom+MARGIN.bottom);
  const open=`<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" `+
    `font-family="Helvetica, Arial, sans-serif" font-size="${FONT_SIZE}" fill="none" stroke="black">`+
    `<title>${escape(title)}</title>${titleText(title,titled)}`;
  const lines=[];
  const drawn=profiles.map((profile,index)=>{
    const panel=layout==='panels'?index:0,column=panel%across,row=Math.floor(panel/across);
    const left=first+column*(panelWidth+PANEL_GAP),top=head+row*(tall+label+PANEL_GAP);
    const at=([x,y])=>[left+(x-minX)*scale,top+(maxY-y)*scale];
    const style=layout==='panels'?'':dash(index);
    const highestPoint=profile.tongue?.length?profile.tongue.reduce((m,q)=>q[1]>m[1]?q:m):null;
    const mine=parts(profile).flatMap(k=>profile[k]),glottis=[profile.upper[0],profile.lower[0]];
    for(const k of parts(profile))lines.push(profile[k].map(at));
    lines.push(glottis.map(at));
    const outlines=parts(profile).map(k=>`<path class="outline" data-part="${k}"`+
      (k==='tongue'&&highestPoint?` data-highest-cm="${round(highestPoint[0])},${round(highestPoint[1])}"`:'')+
      ` stroke-width="${k==='tongue'?TRACK_STROKE:CURVE_STROKE}"${style} d="${outlinePath(profile[k],at)}"/>`).join('')+
      `<path class="outline" data-part="glottis" stroke-width="${CURVE_STROKE}"${style} d="${outlinePath(glottis,at)}"/>`;
    const centre=centreLine&&profile.centreLine?.length?`<path class="centre-line" stroke-width="${CONTOUR_STROKE}" stroke-dasharray="${STEP_DASH}" d="${smoothPath(profile.centreLine,at)}"/>`:'';
    if(centre)lines.push(profile.centreLine.map(at));
    // (What the shapes share of the head is drawn solid, with the first; what each moves, in its own dash.)
    const h=heads[index],around=h?[...(!shared||index===0?[...h.skull,...h.neck].map(run=>[run,'']):[]),...[...h.lips,...h.chin].map(run=>[run,style])]
      .map(([run,how])=>{lines.push(run.map(at));return `<path class="head" stroke-width="${CONTOUR_STROKE}"${how} d="${outlinePath(run,at)}"/>`}).join(''):'';
    const name=layout==='panels'?`<text x="${round(left+panelWidth/2)}" y="${round(top+tall+label)}" text-anchor="middle" fill="black" stroke="none">${escape(profile.label)}</text>`:'';
    return `<g class="profile" data-label="${escape(profile.label)}" data-front-cm="${round(Math.max(...mine.map(q=>q[0])))}" data-lowest-cm="${round(Math.min(...mine.map(q=>q[1])))}">${around}${outlines}${centre}${name}</g>`;
  }).join('');
  // The tract's parts named on the first profile: each name where it belongs, or as near as stands clear of the lines
  // and of the names before it; the epiglottis's from behind the pharynx's wall, a thin stroke to its tip.
  let names='';
  if(labels){
    const said={...PART_NAMES,...(labels===true?{}:labels)},one=profiles[0],segments=segmentsOf(lines),taken=[];
    const at=([x,y])=>[first+(x-minX)*scale,head+(maxY-y)*scale];
    const bounds=[0,0,width,height];
    const name=(key,[x,y],anchor)=>{
      if(!said[key])return '';
      const [px,py]=at([x,y]),spot=placeLabel(said[key],{x:px,y:py+FONT_SIZE/2-1,size:FONT_SIZE,anchor,segments,taken,bounds,reach:NAME_REACH_CM*scale});
      taken.push(spot.box);
      return `<text class="part-name" data-part="${key}" x="${round(spot.x)}" y="${round(spot.y)}" text-anchor="${anchor}" fill="black" stroke="none">${escape(said[key])}</text>`;
    };
    const top=one.upper.reduce((m,q)=>q[1]>m[1]?q:m),velum=one.upper[VELUM_POINT],wall=one.upper[WALL_POINT];
    const centre=[one.tongue.reduce((sum,q)=>sum+q[0],0)/one.tongue.length,one.tongue.reduce((sum,q)=>sum+q[1],0)/one.tongue.length];
    const lipsAt=[Math.max(one.upper.at(-1)[0],one.lower.at(-1)[0])+NAME_CLEAR_CM,(one.upper.at(-1)[1]+one.lower.at(-1)[1])/2];
    const tip=one.epiglottis?.length?one.epiglottis.reduce((m,q)=>q[1]>m[1]?q:m):null,folds=one.upper[0];
    const behind=Math.min(...one.upper.map(q=>q[0]))-NAME_CLEAR_CM;
    // (The epiglottis's stroke first, so that the names stand clear of it too.)
    let leader='';
    if(tip&&said.epiglottis){
      const from=at([behind,tip[1]]),to=at(tip);
      leader=`<line class="part-leader" data-part="epiglottis" x1="${round(from[0]+LABEL_GAP/2)}" y1="${round(from[1])}" x2="${round(to[0])}" y2="${round(to[1])}" stroke-width="${CONTOUR_STROKE}"/>`;
      names+=name('epiglottis',[behind,tip[1]],'end');
      segments.push([from[0]+LABEL_GAP/2,from[1],to[0],to[1]]);
    }
    names+=leader+name('hardPalate',[top[0],top[1]+NAME_OVER_PALATE_CM],'middle')+name('softPalate',[velum[0],velum[1]+NAME_CLEAR_CM],'end')+name('tongue',centre,'middle')+
      name('lips',lipsAt,'start')+name('pharynx',[behind,wall[1]],'end')+name('vocalFolds',[Math.min(behind,folds[0]-NAME_CLEAR_CM),folds[1]],'end');
  }
  // Under the drawing: the centimetre's bar, a tick at each end, its length under it; then (overlaid) each profile's
  // dash and label, and the centre line's where it is drawn.
  const barY=round(bottom+MARGIN.bottom/2-FONT_SIZE/2),barEnd=round(first+scaleBarCm*scale);
  const bar=`<g class="scale-bar" data-cm="${scaleBarCm}"><path stroke-width="${CURVE_STROKE}" d="M${round(first)},${round(barY-SCALE_TICK/2)}V${round(barY+SCALE_TICK/2)}M${round(first)},${barY}H${barEnd}M${barEnd},${round(barY-SCALE_TICK/2)}V${round(barY+SCALE_TICK/2)}"/>`+
    `<text x="${round((first+barEnd)/2)}" y="${round(barY+SCALE_TICK/2+FONT_SIZE)}" text-anchor="middle" fill="black" stroke="none">${escape(barSaid)}</text></g>`;
  // (Each entry after the one before, as wide as its line and its label.)
  let legendAt=Math.max(barEnd,(first+barEnd)/2+layoutWidth(barSaid,FONT_SIZE)/2)+LEGEND_LINE;
  const entries=[...(layout==='panels'?[]:profiles.map((profile,index)=>({label:profile.label,width:TRACK_STROKE,dash:dash(index)}))),
    ...(centreLine&&profiles.some(p=>p.centreLine?.length)?[{label:'centre line',width:CONTOUR_STROKE,dash:` stroke-dasharray="${STEP_DASH}"`}]:[])];
  const legend=entries.map(entry=>{const left=round(legendAt),mid=barY;
    legendAt+=LEGEND_LINE+LABEL_GAP+layoutWidth(entry.label,FONT_SIZE)+LEGEND_LINE/2;
    return `<g class="legend-entry"><line x1="${left}" y1="${mid}" x2="${left+LEGEND_LINE}" y2="${mid}" stroke-width="${entry.width}"${entry.dash}/>`+
      `<text x="${left+LEGEND_LINE+LABEL_GAP}" y="${round(mid+FONT_SIZE/2-1)}" fill="black" stroke="none">${escape(entry.label)}</text></g>`}).join('');
  return `${open}<g class="profiles" data-layout="${layout}" data-points-per-cm="${round(scale)}"${neck?` data-neck-cm="${round(neck.dx)},${round(neck.dy)}" data-head="${headShown}"`:''}>${drawn}</g><g class="part-names">${names}</g>${bar}<g class="legend">${legend}</g></svg>`;
}

/** Text wrapped at word boundaries into lines no wider than `room` points (text-measure.js). */
function wrapped(text,room){
  const lines=[];let line='';
  for(const word of String(text).split(/\s+/)){
    if(line&&layoutWidth(`${line} ${word}`,FONT_SIZE)>room){lines.push(line);line=word}else line=line?`${line} ${word}`:word;
  }
  if(line)lines.push(line);
  return lines;
}
const arrow=(d,from,to)=>`<path class="flow" data-from="${escape(from)}" data-to="${escape(to)}" stroke-width="${CURVE_STROKE}" d="${d}"/>`;
// An arrow's head at (x, y), pointing along (dx, dy), filled.
function head(x,y,dx,dy){
  const n=Math.hypot(dx,dy)||1,ux=dx/n,uy=dy/n,back=[x-ux*ARROW_HEAD,y-uy*ARROW_HEAD],side=ARROW_HEAD/2;
  return `<path class="arrow-head" fill="black" stroke="none" d="M${round(x)},${round(y)}L${round(back[0]-uy*side)},${round(back[1]+ux*side)}L${round(back[0]+uy*side)},${round(back[1]-ux*side)}Z"/>`;
}

/**
 * A voice's signal flow: `modules` [{kind, title, subtitle, stages: [text], side: {text, into} | null}] in order, the
 * signal through each one's stages left to right and on down into the next, entering the next one's first stage at its
 * middle -- or, where the module's title stands there, the title set after it, or the arrow after the title, whichever
 * fits; where what enters from beside stands over the first stage, from its left -- the last stage's out is `output`. Every box says what it is (data-module, data-stage) and every arrow what it
 * joins (data-from, data-to).
 */
export function flowSvg({modules,title='Signal flow',output='out',width=WIDTH,titled=true}){
  const inner=width-MARGIN.left-MARGIN.right;
  let y=topOf(titled),body='';
  const ends=[];
  modules.forEach((module,m)=>{
    const n=module.stages.length,boxWidth=(inner-(n-1)*FLOW_GAP-FLOW_PAD-FLOW_PAD)/n;
    const room=boxWidth-FLOW_PAD-FLOW_PAD;
    const texts=module.stages.map(t=>wrapped(t,room));
    const sideText=module.side?wrapped(module.side.text,room):null;
    const sideHeight=sideText?sideText.length*FLOW_LINE+FLOW_PAD+FLOW_PAD:0;
    const boxHeight=Math.max(...texts.map(t=>t.length))*FLOW_LINE+FLOW_PAD+FLOW_PAD;
    const top=y,boxesTop=top+FLOW_HEADER+(sideText?sideHeight+FLOW_SIDE_GAP:0),bottom=boxesTop+boxHeight+FLOW_PAD;
    const left=i=>MARGIN.left+FLOW_PAD+i*(boxWidth+FLOW_GAP);
    const box=(x,yy,w,h,lines,attrs)=>`<g ${attrs}><rect x="${round(x)}" y="${round(yy)}" width="${round(w)}" height="${round(h)}" stroke-width="${CURVE_STROKE}"/>`+
      lines.map((line,k)=>`<text x="${round(x+FLOW_PAD)}" y="${round(yy+FLOW_PAD+(k+1)*FLOW_LINE-LABEL_GAP/2)}" fill="black" stroke="none">${escape(line)}</text>`).join('')+'</g>';
    // (The title, and where the arrow from the module before enters its first stage: clear of each other.)
    const subtitle=module.subtitle?`\u00a0(${module.subtitle})`:'';
    const titleWidth=layoutWidth(module.title,FONT_SIZE,{bold:true})+(subtitle?layoutWidth(subtitle,FONT_SIZE):0);
    const firstLeft=left(0),firstRight=left(0)+boxWidth,frameRight=MARGIN.left+inner-FLOW_PAD,clear=LABEL_GAP*ENTRY_CLEAR_GAPS;
    let titleAt=MARGIN.left+FLOW_PAD,entry=(firstLeft+firstRight)/2;
    if(m>0&&titleAt+titleWidth+clear>entry){
      if(entry+clear+titleWidth<=frameRight)titleAt=entry+clear;
      else entry=Math.min(firstRight-FLOW_PAD,titleAt+titleWidth+clear);
    }
    body+=`<g class="module" data-module="${escape(module.kind)}" data-index="${m}">`+
      `<rect class="module-frame" x="${MARGIN.left}" y="${round(top)}" width="${inner}" height="${round(bottom-top)}" stroke-width="${CONTOUR_STROKE}" stroke-dasharray="${MODULE_DASH}"/>`+
      `<text x="${round(titleAt)}" y="${round(top+FLOW_HEADER-LABEL_GAP)}" font-weight="bold" fill="black" stroke="none">${escape(module.title)}`+
      (subtitle?`<tspan font-weight="normal">${escape(subtitle)}</tspan>`:'')+'</text>';
    texts.forEach((lines,i)=>{body+=box(left(i),boxesTop,boxWidth,boxHeight,lines,`class="stage" data-module="${escape(module.kind)}" data-stage="${i}"`)});
    for(let i=0;i+1<n;i++){
      const x0=left(i)+boxWidth,x1=left(i+1),yy=round(boxesTop+boxHeight/2);
      body+=arrow(`M${round(x0)},${yy}H${round(x1)}`,`${module.kind}.${i}`,`${module.kind}.${i+1}`)+head(x1,yy,1,0);
    }
    if(sideText){
      const into=Math.min(module.side.into??0,n-1),x=left(into),sideTop=top+FLOW_HEADER;
      body+=box(x,sideTop,boxWidth,sideHeight,sideText,`class="side" data-module="${escape(module.kind)}" data-into="${into}"`);
      const cx=round(x+boxWidth/2);
      body+=arrow(`M${cx},${round(sideTop+sideHeight)}V${round(boxesTop)}`,`${module.kind}.side`,`${module.kind}.${into}`)+head(cx,boxesTop,0,1);
    }
    body+='</g>';
    const overFirst=sideText&&Math.min(module.side.into??0,n-1)===0;
    ends.push({first:overFirst?{x:left(0),y:boxesTop+boxHeight/2,fromLeft:true}:{x:entry,y:boxesTop},last:{x:left(n-1)+boxWidth/2,y:boxesTop+boxHeight},kind:module.kind,n,top});
    y=bottom+FLOW_ROW_GAP;
  });
  // Each module's last stage down into the next one's first: down, across, down.
  for(let m=0;m+1<ends.length;m++){
    const a=ends[m].last,b=ends[m+1].first,mid=round(ends[m+1].top-FLOW_ROW_GAP/2),aside=round(MARGIN.left+FLOW_PAD/2);
    body+=b.fromLeft?arrow(`M${round(a.x)},${round(a.y)}V${mid}H${aside}V${round(b.y)}H${round(b.x)}`,`${ends[m].kind}.${ends[m].n-1}`,`${ends[m+1].kind}.0`)+head(b.x,b.y,1,0):
      arrow(`M${round(a.x)},${round(a.y)}V${mid}H${round(b.x)}V${round(b.y)}`,`${ends[m].kind}.${ends[m].n-1}`,`${ends[m+1].kind}.0`)+head(b.x,b.y,0,1);
  }
  // The last stage out.
  const last=ends.at(-1).last,outY=round(y-FLOW_ROW_GAP/2+FLOW_LINE);
  body+=arrow(`M${round(last.x)},${round(last.y)}V${outY}`,`${ends.at(-1).kind}.${ends.at(-1).n-1}`,'out')+head(last.x,outY,0,1)+
    `<text class="output" x="${round(last.x)}" y="${round(outY+FLOW_LINE)}" text-anchor="middle" fill="black" stroke="none">${escape(output)}</text>`;
  const height=round(outY+FLOW_LINE+MARGIN.bottom/2);
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" `+
    `font-family="Helvetica, Arial, sans-serif" font-size="${FONT_SIZE}" fill="none" stroke="black">`+
    `<title>${escape(title)}</title>${titleText(title,titled)}`+
    `<g class="flowchart" data-modules="${modules.length}">${body}</g></svg>`;
}
