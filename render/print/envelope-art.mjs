// Spectra with their envelopes, and vowels by their first two formants, drawn for print (docs/PRINT_FIGURES.md, "A
// spectrum with its envelope", "The vowel space"):
//   envelopeSvg    frequency across, level up: each voice's harmonics as upright strokes (or, where it has none, its
//                  average spectrum as a curve), its spectral envelope over them, its formants named at the envelope's
//                  peaks, each with its frequency in hertz under its name (the owner, 24 November 2026: "accompany
//                  each F number with its frequency"), so that a formant moved is read against where another panel
//                  has it; `panels` stacks the voices on one frequency axis -- with, only where a figure asks them,
//                  dotted guides down a panel where a voice's formants stand; `overlay` draws the envelopes
//                  together, each its own dash
//   vowelSpaceSvg  the second formant across and the first down, both falling as phoneticians draw them and both on
//                  logarithmic axes, so that a voice played faster or slower -- every formant times one number -- is the
//                  same shape moved along the diagonal; each voice's vowels joined in order, each voice its own dash;
//                  `arrows` [{from, to}] lead from each vowel of one voice to the same vowel of another, a thin stroke
//                  with a head at its end (a dotted stroke was taken for the dotted voice's line)
//   formantSpacingSvg  voices' formants as dots on one frequency axis, a row a voice, each dot's frequency written by
//                  it and (two voices) each formant of the one joined to the same formant of the other, so that the
//                  strokes lean as far as the formant stands higher: a voice whose formants are spaced wider fans out
//                  to the right; each row says the mean gap between its neighbouring formants
// Every mark says what it shows (data-label, data-f0-hz, data-formant, data-hz), as the other drawings' do.
import {ARROW_HEAD,DOTTED,FUNDAMENTAL,FONT_SIZE,LABEL_GAP,MARGIN,SMALL_SIZE,STROKE,arrowHead,bottomAxis,dashOf,guideD,leftAxis,leftAxisName,line,path,rect,round,svgOpen,text,textWidth,topOf} from './art.mjs';
import {labelBox,placeLabel,segmentsOf} from '../../public/voice-fx/label-place.js';
import {SHARED_WORDS,filled,wordsOf} from '../../public/shared/drawn-words.js';

// ---- the envelope figure: a panel's height and the gap between panels (points); the levels shown, from over the
// highest level drawn (by a formant's name's room: its text and a gap either side) down; ticks every 20 dB and every
// kilohertz ----
const PANEL_HEIGHT=86;
const PANEL_GAP=8;
const OVERLAY_HEIGHT=210;
const DEFAULT_MAX_HZ=5000;
const DEFAULT_RANGE_DB=60;
const NAME_LINE=SMALL_SIZE+1;
const NAME_ROOM=NAME_LINE+SMALL_SIZE+LABEL_GAP*2;
// A harmonic's stroke, a curve's piece or a guide's piece shorter than this is not drawn (points: what the page prints
// under 1.5 pt, a stray fragment to the layout's reading).
const SHORTEST=2;
const DB_TICK_STEP=20;
// Which of a panel's marks is the heavy one.
const EMPHASES=Object.freeze(['envelope','harmonics']);
const HZ_TICK_STEP=1000;
// A panel's letter: (a), (b), ...
const FIRST_LETTER='a';
// The legend's sample stroke and its rows' pitch (points).
const LEGEND_LINE=22;
const LEGEND_ROW=FONT_SIZE+LABEL_GAP;
// ---- the vowel space: the plot's height as a share of its width; a vowel's dot; the axes' ticks (Hz) ----
const SPACE_ASPECT=0.72;
const DOT_RADIUS=1.6;
// How far an arrow's head stops short of the dot it reaches (points).
const MOVE_GAP=1;
const SPACE_TICKS_HZ=Object.freeze([200,300,400,500,700,1000,1500,2000,3000,4000]);
// The view reaches this share of an octave beyond the lowest and highest formants.
const SPACE_PAD_OCTAVES=0.18;
// ---- the formants' spacing: the rows' pitch; a formant's dot; how far a joining stroke stands off the dots it joins
// and the numbers under them; the axis's ticks every kilohertz (points, Hz) ----
const SPACING_ROW=58;
const SPACING_DOT=2.4;
const SPACING_CLEAR=3;
const TWO=2;
const THREE=3;

const letterOf=index=>String.fromCharCode(FIRST_LETTER.charCodeAt(0)+index);
// The words these drawings write besides a figure's own labels, each registered here once and each a figure's own to
// give again (its `words`; public/shared/drawn-words.js): {letter}, {label}, {vowel}, {hz}, {n} (a formant's number) and {f0}
// (FUNDAMENTAL) stand for what is drawn there. The formants' names and a voice's pitch said are written by
// tract-figures.mjs, which draws them here.
export const ENVELOPE_WORDS=Object.freeze({frequency:SHARED_WORDS.frequency,level:SHARED_WORDS.level,panel:SHARED_WORDS.panel,
  firstFormant:'first formant, F1 (Hz)',secondFormant:'second formant, F2 (Hz)',vowel:'{vowel}',meanGap:'mean gap {hz} Hz',
  fundamental:'{f0} = {hz} Hz',formant:'F{n}',pitchLabel:'{label}, {f0} = {hz} Hz'});

/**
 * A curve through {hz, db} within the view, as runs of [x, y] points: broken where it leaves the frequency range or falls
 * under the floor (each run ended where it crosses the floor, so that nothing runs along the plot's edge), and no run
 * shorter than SHORTEST.
 */
function curveRuns(hz,db,x,y,maxHz,floor){
  const runs=[],shown=i=>hz[i]<=maxHz&&Number.isFinite(db[i]),crossing=(i,j)=>[x(hz[i]+(floor-db[i])/(db[j]-db[i])*(hz[j]-hz[i])),y(floor)];
  let run=null;
  for(let i=0;i<hz.length;i++){
    if(!shown(i)){run=null;continue}
    const before=i>0&&shown(i-1);
    if(db[i]<floor){if(run&&before)run.push(crossing(i-1,i));run=null;continue}
    if(!run){run=before&&db[i-1]<floor?[crossing(i-1,i)]:[];runs.push(run)}
    run.push([x(hz[i]),y(db[i])]);
  }
  return runs.filter(r=>r.slice(1).reduce((sum,q,k)=>sum+Math.hypot(q[0]-r[k][0],q[1]-r[k][1]),0)>=SHORTEST);
}
const runsD=runs=>runs.map(r=>'M'+r.map(([a,b])=>`${round(a)} ${round(b)}`).join('L')).join('');
const frameOf=plot=>[[plot.left,plot.top],[plot.right,plot.top],[plot.right,plot.bottom],[plot.left,plot.bottom],[plot.left,plot.top]];

/**
 * Spectra with their envelopes. `voices` [{label, f0Hz, stems: [{hz, db}] or null, curve: {hz, db} or null, envelope:
 * {hz, db}, formants: [{label, hz, db}]}], each voice's levels in dB from its own strongest harmonic; `guides`
 * a list a panel, [{label, hz}], drawn down that panel, broken where a name stands on them (so that two panels ruled
 * alike compare a voice with the one whose formants they are). The levels shown reach from `rangeDb` under
 * the strongest harmonic to as far over the highest level drawn as gives a formant's name (or, overlaid, the legend)
 * room over it. Each formant is named over its peak, its frequency (whole hertz) under its name, or as near as stands
 * clear of every curve, stroke and name. `emphasis` says which is the heavy mark: the `envelope` (where the voices
 * differ in it), or the `harmonics`, the envelope then thin (where the voices share an envelope and differ in where
 * their harmonics stand: the owner, 25 November 2026, of one vowel at two pitches drawn the first way: "that's the
 * same graph for both"). Returns the SVG's text.
 */
export function envelopeSvg({voices,title='Spectrum and envelope',layout='panels',maxHz=DEFAULT_MAX_HZ,rangeDb=DEFAULT_RANGE_DB,guides=[],width,titled=true,emphasis='envelope',
  words={}}){
  const word=wordsOf(ENVELOPE_WORDS,words);
  if(!EMPHASES.includes(emphasis))throw new Error(`an envelope figure's emphasis is one of ${EMPHASES.join(', ')}; got ${emphasis}`);
  const overlay=layout==='overlay',panels=overlay?1:voices.length,panelHeight=overlay?OVERLAY_HEIGHT:PANEL_HEIGHT,harmonicsLead=emphasis==='harmonics';
  const top=topOf(titled),left=MARGIN.left,right=width-MARGIN.right;
  const height=top+panels*panelHeight+(panels-1)*PANEL_GAP+MARGIN.bottom;
  const floor=-rangeDb,x=hz=>left+hz/maxHz*(right-left);
  // (The headroom: the highest level drawn stands `room` points under the plot's top.)
  const levels=voices.flatMap(v=>[v.envelope,v.curve].filter(Boolean).flatMap(c=>c.db.filter((db,i)=>c.hz[i]<=maxHz&&Number.isFinite(db))).concat((v.stems??[]).filter(s=>s.hz<=maxHz).map(s=>s.db)));
  const peak=Math.max(0,...levels),room=overlay?voices.length*LEGEND_ROW+LABEL_GAP:NAME_ROOM;
  const headroom=(peak*panelHeight+room*rangeDb)/(panelHeight-room);
  const hzTicks=[];for(let hz=0;hz<=maxHz;hz+=HZ_TICK_STEP)hzTicks.push(hz);
  const dbTicks=[];for(let db=0;db>floor;db-=DB_TICK_STEP)dbTicks.push(db);
  let body='';
  for(let p=0;p<panels;p++){
    const plot={left,right,top:top+p*(panelHeight+PANEL_GAP),bottom:top+p*(panelHeight+PANEL_GAP)+panelHeight};
    const y=db=>plot.top+(headroom-db)/(headroom+rangeDb)*(plot.bottom-plot.top);
    const shown=overlay?voices:[voices[p]],lines=[frameOf(plot)],taken=[];
    // The panel's letter and label, or the legend, at its top right: placed first, the names clear of them.
    let corner='';
    if(overlay)corner=`<g class="legend">${voices.map((voice,v)=>{
      const row=plot.top+(v+1)*LEGEND_ROW,start=plot.right-LABEL_GAP-LEGEND_LINE-LABEL_GAP-Math.max(...voices.map(each=>textWidth(each.label)));
      taken.push(labelBox(voice.label,start+LEGEND_LINE+LABEL_GAP,row,{size:FONT_SIZE}));
      return line(start,row-FONT_SIZE/TWO+1,start+LEGEND_LINE,row-FONT_SIZE/TWO+1,{width:STROKE.heavy,dash:dashOf(v)})+text(start+LEGEND_LINE+LABEL_GAP,row,voice.label);
    }).join('')}</g>`;
    else{const said=filled(word.panel,{letter:letterOf(p),label:voices[p].label}),baseline=plot.top+FONT_SIZE+1;
      taken.push(labelBox(said,plot.right-LABEL_GAP,baseline,{size:FONT_SIZE,anchor:'end'}));
      corner=text(plot.right-LABEL_GAP,baseline,said,{anchor:'end',cls:'panel-label'})}
    const drawn=shown.map((voice,v)=>{
      const index=overlay?v:p,dash=overlay?dashOf(v):null;
      let marks='';
      if(voice.stems&&(!overlay||v===0)){
        const stems=voice.stems.filter(s=>s.hz<=maxHz&&s.db>floor&&plot.bottom-y(s.db)>=SHORTEST);
        for(const s of stems)lines.push([[x(s.hz),plot.bottom],[x(s.hz),y(s.db)]]);
        marks+=path(stems.map(s=>`M${round(x(s.hz))},${round(plot.bottom)}V${round(y(s.db))}`).join(''),{stroke:harmonicsLead?STROKE.heavy:STROKE.thin,cls:'harmonics',data:{'data-count':stems.length}});
      }
      if(voice.curve&&(!overlay||v===0)){const runs=curveRuns(voice.curve.hz,voice.curve.db,x,y,maxHz,floor);lines.push(...runs);marks+=path(runsD(runs),{stroke:STROKE.thin,cls:'spectrum'})}
      const runs=curveRuns(voice.envelope.hz,voice.envelope.db,x,y,maxHz,floor);lines.push(...runs);
      marks+=path(runsD(runs),{stroke:harmonicsLead?STROKE.thin:STROKE.heavy,dash,cls:'envelope'});
      return {voice,index,marks};
    });
    // Each formant named over the envelope's peak, or as near as stands clear (in an overlay the legend names the
    // voices, and the formants are not).
    const segments=segmentsOf(lines),bounds=[plot.left,plot.top,plot.right,plot.bottom];
    body+=`<g class="panel" data-index="${p}">`+rect(plot.left,plot.top,plot.right-plot.left,plot.bottom-plot.top,{cls:'plot'});
    const named=drawn.map(({voice,index,marks})=>{
      // (Its frequency is placed, the wider line, with room kept over it for its name.)
      const names=overlay?'':voice.formants.filter(f=>f.hz<=maxHz).map(f=>{
        const at=String(Math.round(f.hz)),spot=placeLabel(at,{x:x(f.hz),y:y(f.db)-LABEL_GAP,size:SMALL_SIZE,anchor:'middle',segments,taken,bounds:[bounds[0],bounds[1]+NAME_LINE,bounds[TWO],bounds[THREE]]});
        taken.push(spot.box,labelBox(f.label,spot.x,spot.y-NAME_LINE,{size:SMALL_SIZE,anchor:'middle'}));
        return text(spot.x,spot.y-NAME_LINE,f.label,{anchor:'middle',size:SMALL_SIZE,cls:'formant',data:{'data-formant':f.label,'data-hz':round(f.hz)}})+
          text(spot.x,spot.y,at,{anchor:'middle',size:SMALL_SIZE,cls:'formant-hz',data:{'data-formant':f.label}});
      }).join('');
      return `<g class="voice" data-label="${voice.label.replace(/"/g,'&quot;')}" data-index="${index}"`+(Number.isFinite(voice.f0Hz)?` data-f0-hz="${round(voice.f0Hz)}"`:'')+
        ` data-formants-hz="${voice.formants.map(f=>round(f.hz)).join(',')}">${marks}${names}</g>`;
    }).join('');
    body+=(guides[p]??[]).filter(g=>g.hz<=maxHz).map(g=>path(guideD(x(g.hz),plot.top,plot.bottom,taken),{stroke:STROKE.thin,dash:DOTTED,cls:'guide',data:{'data-label':g.label,'data-hz':round(g.hz)}})).join('');
    body+=named+corner+leftAxis(plot,dbTicks,y,db=>db)+(p===panels-1?bottomAxis(plot,hzTicks,x,hz=>hz,word.frequency):'')+'</g>';
  }
  const all={left,top,bottom:top+panels*panelHeight+(panels-1)*PANEL_GAP};
  return `${svgOpen({title,width,height,titled})}<g class="envelopes" data-layout="${layout}" data-max-hz="${maxHz}" data-headroom-db="${round(headroom)}">${body}</g>${leftAxisName(all,word.level)}</svg>`;
}

/**
 * Vowels by their first two formants. `groups` [{label, vowels: [{vowel, f1, f2}]}], each group's vowels joined in
 * the order given and closed; `arrows` [{from, to}] (groups by their place in the list) draw a stroke from each vowel
 * of one group to the same vowel of the other. Each vowel is named on each speaker's own shape -- a shape an arrow
 * reaches is the same speaker's moved, read by its arrows from the vowels named -- beside its dot, or as near as stands
 * clear of every line, dot and name. Returns the SVG's text.
 */
export function vowelSpaceSvg({groups,arrows=[],title='Vowel space',width,titled=true,words={}}){
  const word=wordsOf(ENVELOPE_WORDS,words);
  const top=topOf(titled),plot={left:MARGIN.left,right:width-MARGIN.right,top};
  plot.bottom=plot.top+(plot.right-plot.left)*SPACE_ASPECT;
  const every=groups.flatMap(g=>g.vowels),pad=TWO**SPACE_PAD_OCTAVES;
  const f1=[Math.min(...every.map(v=>v.f1))/pad,Math.max(...every.map(v=>v.f1))*pad],f2=[Math.min(...every.map(v=>v.f2))/pad,Math.max(...every.map(v=>v.f2))*pad];
  // F2 falls to the right and F1 rises downward, as a vowel chart is drawn (the tongue's front to the left, its height up).
  const x=hz=>plot.right-Math.log(hz/f2[0])/Math.log(f2[1]/f2[0])*(plot.right-plot.left);
  const y=hz=>plot.top+Math.log(hz/f1[0])/Math.log(f1[1]/f1[0])*(plot.bottom-plot.top);
  const at=v=>`${round(x(v.f2))},${round(y(v.f1))}`,point=v=>[x(v.f2),y(v.f1)];
  const lines=[frameOf(plot)];
  for(const group of groups)lines.push([...group.vowels.map(point),...group.vowels.length>TWO?[point(group.vowels[0])]:[]]);
  const moved=arrows.map(({from,to})=>groups[from].vowels.map(v=>{
    const other=groups[to].vowels.find(o=>o.vowel===v.vowel);
    if(!other)return '';
    const [ax,ay]=point(v),[bx,by]=point(other),length=Math.hypot(bx-ax,by-ay);
    lines.push([[ax,ay],[bx,by]]);
    // An arrow from the vowel's dot to the other's, its head short of the dot it reaches; where the two stand too
    // close for a head, the stroke alone.
    const data={'data-vowel':v.vowel,'data-from':from,'data-to':to};
    if(length<=TWO*DOT_RADIUS+ARROW_HEAD)return line(ax,ay,bx,by,{width:STROKE.thin,cls:'moved',data});
    const ux=(bx-ax)/length,uy=(by-ay)/length,tip=[bx-ux*(DOT_RADIUS+MOVE_GAP),by-uy*(DOT_RADIUS+MOVE_GAP)];
    return line(ax+ux*DOT_RADIUS,ay+uy*DOT_RADIUS,tip[0]-ux*ARROW_HEAD/TWO,tip[1]-uy*ARROW_HEAD/TWO,{width:STROKE.thin,cls:'moved',data})+arrowHead(tip[0],tip[1],ux,uy);
  }).join('')).join('');
  const segments=segmentsOf(lines),bounds=[plot.left,plot.top,plot.right,plot.bottom],reached=new Set(arrows.map(a=>a.to));
  const taken=every.map(v=>[x(v.f2)-DOT_RADIUS,y(v.f1)-DOT_RADIUS,x(v.f2)+DOT_RADIUS,y(v.f1)+DOT_RADIUS]);
  const shapes=groups.map((group,g)=>{
    const d=`M${group.vowels.map(at).join('L')}${group.vowels.length>TWO?'Z':''}`;
    const dots=group.vowels.map(v=>{
      const dot=`<circle cx="${round(x(v.f2))}" cy="${round(y(v.f1))}" r="${DOT_RADIUS}" fill="black" stroke="none" data-vowel="${v.vowel}"/>`;
      if(reached.has(g))return dot;
      const spot=placeLabel(v.vowel,{x:x(v.f2)+LABEL_GAP,y:y(v.f1)-LABEL_GAP/TWO,size:SMALL_SIZE,segments,taken,bounds});
      taken.push(spot.box);
      return dot+text(spot.x,spot.y,filled(word.vowel,{vowel:v.vowel}),{size:SMALL_SIZE,cls:'vowel',data:{'data-vowel':v.vowel,'data-f1-hz':round(v.f1),'data-f2-hz':round(v.f2)}});
    }).join('');
    return `<g class="voice" data-label="${group.label.replace(/"/g,'&quot;')}" data-index="${g}">${path(d,{stroke:STROKE.regular,dash:dashOf(g),cls:'vowels'})}${dots}</g>`;
  }).join('');
  // The legend under the plot, a row a voice: no corner of a vowel chart is free of vowels in every set.
  const legend=groups.map((group,g)=>{
    const row=plot.bottom+MARGIN.bottom+(g+1)*LEGEND_ROW-LABEL_GAP,start=plot.left;
    return line(start,row-FONT_SIZE/TWO+1,start+LEGEND_LINE,row-FONT_SIZE/TWO+1,{dash:dashOf(g)})+text(start+LEGEND_LINE+LABEL_GAP,row,group.label);
  }).join('');
  const height=plot.bottom+MARGIN.bottom+groups.length*LEGEND_ROW+LABEL_GAP;
  return svgOpen({title,width,height,titled})+rect(plot.left,plot.top,plot.right-plot.left,plot.bottom-plot.top,{cls:'plot'})+
    `<g class="moves">${moved}</g><g class="vowel-space">${shapes}</g><g class="legend">${legend}</g>`+
    bottomAxis(plot,SPACE_TICKS_HZ.filter(hz=>hz>=f2[0]&&hz<=f2[1]),x,hz=>hz,word.secondFormant)+leftAxis(plot,SPACE_TICKS_HZ.filter(hz=>hz>=f1[0]&&hz<=f1[1]),y,hz=>hz)+leftAxisName(plot,word.firstFormant)+'</svg>';
}

/**
 * Voices' formants by frequency, a row a voice. `voices` [{label, formants: [{label, hz}], meanGapHz}]; the first row's
 * formants are named over their dots, every row's frequencies written by them (over the first row's dots, under the
 * others'); two voices' same formants are joined. Each row's name stands at its left, the mean gap between its
 * neighbouring formants under it. Returns the SVG's text.
 */
export function formantSpacingSvg({voices,title='Formant spacing',maxHz=DEFAULT_MAX_HZ,width,titled=true,pitchHz=null,words={}}){
  const word=wordsOf(ENVELOPE_WORDS,words);
  const said=voice=>filled(word.meanGap,{hz:Math.round(voice.meanGapHz)});
  const pitchName=hz=>filled(word.fundamental,{f0:FUNDAMENTAL,hz:Math.round(hz)});
  const left=Math.max(MARGIN.left,...voices.map(voice=>Math.max(textWidth(voice.label),textWidth(said(voice),SMALL_SIZE))+LABEL_GAP*THREE),
    pitchHz===null?0:textWidth(pitchName(pitchHz),SMALL_SIZE)+LABEL_GAP*THREE),right=width-MARGIN.right;
  const x=hz=>left+hz/maxHz*(right-left),top=topOf(titled),first=top+NAME_LINE+SMALL_SIZE+LABEL_GAP+SPACING_DOT;
  const rowY=index=>first+index*SPACING_ROW,last=rowY(voices.length-1),axis=last+SPACING_DOT+LABEL_GAP+SMALL_SIZE+LABEL_GAP*TWO;
  const shown=voice=>voice.formants.filter(f=>f.hz<=maxHz);
  const rows=voices.map((voice,index)=>{
    const y=rowY(index),over=index===0;
    const dots=shown(voice).map(f=>{
      const at=String(Math.round(f.hz)),numberY=over?y-SPACING_DOT-LABEL_GAP:y+SPACING_DOT+LABEL_GAP+SMALL_SIZE-1;
      return `<circle cx="${round(x(f.hz))}" cy="${round(y)}" r="${SPACING_DOT}" fill="black" stroke="none" data-formant="${f.label}" data-hz="${round(f.hz)}"/>`+
        (over?text(x(f.hz),numberY-NAME_LINE,f.label,{anchor:'middle',size:SMALL_SIZE,cls:'formant',data:{'data-formant':f.label}}):'')+
        text(x(f.hz),numberY,at,{anchor:'middle',size:SMALL_SIZE,cls:'formant-hz',data:{'data-formant':f.label}});
    }).join('');
    return `<g class="voice" data-label="${voice.label.replace(/"/g,'&quot;')}" data-index="${index}" data-mean-gap-hz="${round(voice.meanGapHz)}">${dots}`+
      text(left-LABEL_GAP*TWO,y-1,voice.label,{anchor:'end',cls:'voice-name'})+text(left-LABEL_GAP*TWO,y+SMALL_SIZE+1,said(voice),{anchor:'end',size:SMALL_SIZE,cls:'voice-gap'})+'</g>';
  }).join('');
  // (Two voices: each formant of the first joined to the same formant of the second, dot to dot, clear of both.)
  const joined=voices.length===TWO?shown(voices[0]).map(f=>{
    const other=shown(voices[1]).find(o=>o.label===f.label);
    if(!other)return '';
    const from=[x(f.hz),rowY(0)],to=[x(other.hz),rowY(1)],long=Math.hypot(to[0]-from[0],to[1]-from[1]),off=(SPACING_DOT+SPACING_CLEAR)/long;
    return line(from[0]+(to[0]-from[0])*off,from[1]+(to[1]-from[1])*off,to[0]-(to[0]-from[0])*off,to[1]-(to[1]-from[1])*off,
      {width:STROKE.thin,cls:'joined',data:{'data-formant':f.label,'data-from-hz':round(f.hz),'data-to-hz':round(other.hz)}});
  }).join(''):'';
  // The pitch the voices are taken at, where the figure gives one (the owner, 25 November 2026, of a chart whose first
  // formants stand near a sung pitch: "the fundamental pitch should be matched exactly"): a tick at it in every row,
  // the rows' ticks joined upright -- one pitch, where the formants' strokes lean -- and said once, beside the join,
  // by its symbol (the owner, of the mark as it first stood: "We need a better way of indicating the fundamental
  // frequency. Determine the usual mathematical symbol for it").
  const tick=SPACING_DOT+SPACING_CLEAR,pitch=pitchHz===null?'':`<g class="pitch" data-hz="${round(pitchHz)}">`+
    voices.map((_,index)=>line(x(pitchHz),rowY(index)-tick,x(pitchHz),rowY(index)+tick,{cls:'pitch-tick'})).join('')+
    (voices.length>1?line(x(pitchHz),rowY(0)+tick+SPACING_CLEAR,x(pitchHz),last-tick-SPACING_CLEAR,{width:STROKE.thin,cls:'pitch-joined'}):'')+
    text(x(pitchHz)-LABEL_GAP*TWO,(rowY(0)+last)/TWO+SMALL_SIZE/THREE,pitchName(pitchHz),{anchor:'end',size:SMALL_SIZE,cls:'pitch-name',data:{'data-hz':round(pitchHz)}})+'</g>';
  const hzTicks=[];for(let hz=0;hz<=maxHz;hz+=HZ_TICK_STEP)hzTicks.push(hz);
  const plot={left,right,top,bottom:axis};
  return `${svgOpen({title,width,height:axis+MARGIN.bottom,titled})}<g class="formant-spacing" data-max-hz="${maxHz}"><g class="joins">${joined}</g>${rows}${pitch}</g>`+
    line(left,axis,right,axis,{cls:'axis'})+bottomAxis(plot,hzTicks,x,hz=>hz,word.frequency)+'</svg>';
}
