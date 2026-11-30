// The marks the print figures' own drawings share (docs/PRINT_FIGURES.md): an SVG's opening, text, rules, ticks, hatching
// and the arithmetic of laying them out, for the drawings of this folder (envelope-art, spectrogram-art, tracks-art,
// interface-art, score-art). Line art as public/voice-fx/line-art.js draws it: black on nothing, strokes of three
// weights, what is filled filled black; every mark that stands for something says what, as data, so that a drawing is
// checked by reading it. Drawn on a canvas in points with its text at FONT_SIZE; print-style.mjs sizes the canvas so
// that the text comes out at the size its style asks on the page.
//   svgOpen({title, width, height, titled}) -> the <svg> tag, its <title> and, where titled, the title drawn
//   topOf(titled) -> where a drawing's content begins under its title, or under none
//   text, line, rect, path -> one element each
//   niceStep(span, count) -> an axis's step: 1, 2 or 5 times a power of ten
//   clock(seconds) -> m:ss
//   textWidth(text, size) -> a line of text's width in points, from its fonts' metrics (text-measure.js)
//   hatched(x, y, width, height, gap) -> a path's d: diagonal strokes filling the rectangle, none too short to read as a stroke
//   guideD(x, top, bottom, boxes) -> a path's d: a stroke down at x, broken where it would pass through a label's box
import {layoutWidth} from '../../public/voice-fx/text-measure.js';
import {SECONDS_PER_MINUTE} from '../../public/shared/units.js';

// ---- the canvas's text and strokes (line-art.js's, so that the two draw alike) ----
export const FONT_SIZE=10;
export const TITLE_SIZE=12;
export const SMALL_SIZE=8;
export const STROKE=Object.freeze({thin:0.5,regular:1,heavy:1.25});
export const FONT_FAMILY='Helvetica, Arial, sans-serif';
// Each later voice, level or kind of mark its own dash (line-art.js's sequence).
export const DASHES=Object.freeze(['','6 3','2 2','8 3 2 3','1 3','12 4']);
export const DOTTED='1 2';
// The fundamental frequency's symbol as a label writes it; its zero is set this share of the text's size and this
// share of it lower.
export const FUNDAMENTAL='f\u2080';
const SUBSCRIPT_SIZE=0.7;
const SUBSCRIPT_DROP=0.25;
// ---- the margins a drawing keeps: room for a title at the top where one is drawn, a little where none ----
export const MARGIN=Object.freeze({left:56,right:16,top:28,bottom:40});
export const UNTITLED_TOP=8;
export const TICK_LENGTH=4;
export const LABEL_GAP=4;
// Coordinates to a tenth of a point.
const PRECISION=10;
// An axis's step: 1, 2 or 5 times a power of ten.
const NICE_STEPS=Object.freeze([1,2,5,10]);
const DECADE=10;
const TWO=2;
// A hatch's strokes run up to the right at 45 degrees; one whose run across is under 2 points (a stroke the page
// prints under 1.5 pt long: figure-check.mjs's stray fragment) is left out, at a rectangle's corners.
const HATCH_GAP=4;
const HATCH_SHORTEST=2;
// A guide stands this far clear of a label it is broken at (label-place.js's clearance), and keeps no piece shorter
// than a hatch's shortest stroke.
const GUIDE_CLEAR=1.5;
const THREE=3;
// Text read upward: turned a quarter turn back (degrees).
const UPWARD=-90;

export const round=v=>Math.round(v*PRECISION)/PRECISION;
export const escape=text=>String(text).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
export const dashOf=index=>DASHES[index%DASHES.length];
const attributes=given=>Object.entries(given??{}).filter(([,value])=>value!==undefined&&value!==null&&value!=='').map(([key,value])=>` ${key}="${escape(value)}"`).join('');

/** Where a drawing's content begins: under its title, or under none. */
export const topOf=titled=>titled?MARGIN.top:UNTITLED_TOP;

/** An SVG's opening: its size, its text's font, strokes black and nothing filled, its <title>, and the title drawn where `titled`. */
export function svgOpen({title,width,height,titled=true}){
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${round(width)}" height="${round(height)}" viewBox="0 0 ${round(width)} ${round(height)}" `+
    `font-family="${FONT_FAMILY}" font-size="${FONT_SIZE}" fill="none" stroke="black"><title>${escape(title)}</title>`+
    (titled?`<text class="title" x="${MARGIN.left}" y="${MARGIN.top-LABEL_GAP*TWO}" font-size="${TITLE_SIZE}" fill="black" stroke="none">${escape(title)}</text>`:'');
}

/**
 * The fundamental frequency's symbol where a line of text holds it (FUNDAMENTAL, written f with a subscript zero): an
 * italic f and a zero set smaller and lower, the text after it back on its line -- drawn so, since the book's face
 * has no subscript zero of its own. The usual symbol: f0 in acoustics; speech science writes F0 too, and Titze et al.
 * 2015 (doi:10.1121/1.4919349) recommend a lower-case f, capitals being the formants'.
 */
function symbols(content,size){
  const at=content.indexOf(FUNDAMENTAL);
  if(at<0)return escape(content);
  // (A space after the symbol is kept: written as a no-break space, in a run that says its spaces are kept
  // (xml:space). A plain space at a run's start is dropped by every renderer, and a no-break one by librsvg, which
  // made the PNGs' "f0= 163.0 Hz": its gap measured 0 pt in rsvg-convert 2.62.3, and a word space's with xml:space.)
  const drop=round(size*SUBSCRIPT_DROP),after=content.slice(at+FUNDAMENTAL.length).replace(/^ /,'\u00a0');
  return `${escape(content.slice(0,at))}<tspan font-style="italic">f</tspan><tspan font-size="${round(size*SUBSCRIPT_SIZE)}" dy="${drop}">0</tspan>`+
    (after?`<tspan dy="${-drop}" xml:space="preserve">${escape(after)}</tspan>`:'');
}

/** A line of text at (x, y): `anchor` start, middle or end; `size`; `weight`; `rotate` degrees about its own point. */
export function text(x,y,content,{anchor='start',size=null,weight=null,rotate=null,cls=null,data=null}={}){
  return `<text x="${round(x)}" y="${round(y)}"`+attributes({class:cls,'text-anchor':anchor==='start'?null:anchor,'font-size':size,'font-weight':weight,
    transform:rotate===null?null:`rotate(${rotate} ${round(x)} ${round(y)})`,...data})+` fill="black" stroke="none">${symbols(String(content),size??FONT_SIZE)}</text>`;
}

// An arrow's head (points): its length, and half as much to each side.
export const ARROW_HEAD=4.5;

/** An arrow's head with its tip at (x, y), pointing along (dx, dy), filled: the end of a move's stroke. */
export function arrowHead(x,y,dx,dy,size=ARROW_HEAD){
  const n=Math.hypot(dx,dy)||1,ux=dx/n,uy=dy/n,back=[x-ux*size,y-uy*size],side=size/TWO;
  return path(`M${round(x)},${round(y)}L${round(back[0]-uy*side)},${round(back[1]+ux*side)}L${round(back[0]+uy*side)},${round(back[1]-ux*side)}Z`,{filled:true,cls:'arrow-head'});
}

/** A straight stroke. */
export function line(x1,y1,x2,y2,{width=STROKE.regular,dash=null,cls=null,data=null}={}){
  return `<line x1="${round(x1)}" y1="${round(y1)}" x2="${round(x2)}" y2="${round(y2)}"`+attributes({class:cls,'stroke-width':width,'stroke-dasharray':dash,...data})+'/>';
}

/** A rectangle's outline (`radius` rounds its corners; `filled` fills it black). */
export function rect(x,y,width,height,{stroke=STROKE.regular,dash=null,radius=null,filled=false,cls=null,data=null}={}){
  return `<rect x="${round(x)}" y="${round(y)}" width="${round(Math.max(0,width))}" height="${round(Math.max(0,height))}"`+
    attributes({class:cls,rx:radius,'stroke-width':filled?null:stroke,'stroke-dasharray':dash,fill:filled?'black':null,stroke:filled?'none':null,...data})+'/>';
}

/** A path: stroked, or filled black. */
export function path(d,{stroke=STROKE.regular,dash=null,filled=false,cls=null,data=null}={}){
  return '<path'+attributes({class:cls,'stroke-width':filled?null:stroke,'stroke-dasharray':dash,fill:filled?'black':null,stroke:filled?'none':null,...data})+` d="${d}"/>`;
}

/** An axis's step for `count` or fewer steps over `span`. */
export function niceStep(span,count){
  const raw=Math.max(span,Number.EPSILON)/count,magnitude=DECADE**Math.floor(Math.log10(raw));
  return NICE_STEPS.map(m=>m*magnitude).find(step=>step>=raw);
}

/** Seconds as a recording's clock shows them: m:ss. */
export function clock(seconds){
  const whole=Math.round(seconds),minutes=Math.floor(whole/SECONDS_PER_MINUTE);
  return `${minutes}:${String(whole-minutes*SECONDS_PER_MINUTE).padStart(TWO,'0')}`;
}

/** A line of text's width in points, as the wider of the drawings' two fonts sets it (bold where `bold`). */
export const textWidth=(content,size=FONT_SIZE,{bold=false}={})=>layoutWidth(content,size,{bold});

/** Diagonal strokes filling a rectangle, `gap` apart, each clipped to it, none shorter than HATCH_SHORTEST across: a path's d. */
export function hatched(x,y,width,height,gap=HATCH_GAP){
  let d='';
  // Each stroke is y = y0 + height - (t - offset) for t along x: from the left or bottom edge to the top or right edge.
  for(let offset=gap;offset<width+height;offset+=gap){
    const x1=x+Math.max(0,offset-height),y1=y+Math.min(height,offset),x2=x+Math.min(width,offset),y2=y+Math.max(0,offset-width);
    if(x2-x1>=HATCH_SHORTEST)d+=`M${round(x1)},${round(y1)}L${round(x2)},${round(y2)}`;
  }
  return d;
}

/** An axis's ticks along the bottom of a plot, each labelled, and the axis's name under them. */
export function bottomAxis(plot,ticks,x,label,name){
  const marks=ticks.map(value=>line(x(value),plot.bottom,x(value),plot.bottom+TICK_LENGTH)+
    text(x(value),plot.bottom+TICK_LENGTH+FONT_SIZE,label(value),{anchor:'middle'})).join('');
  return `<g class="x-axis">${marks}${name?text((plot.left+plot.right)/TWO,plot.bottom+TICK_LENGTH+FONT_SIZE*TWO+LABEL_GAP,name,{anchor:'middle'}):''}</g>`;
}

/** An axis's ticks down the left of a plot, each labelled. */
export function leftAxis(plot,ticks,y,label){
  return `<g class="y-axis">${ticks.map(value=>line(plot.left-TICK_LENGTH,y(value),plot.left,y(value))+
    text(plot.left-TICK_LENGTH-LABEL_GAP,y(value)+FONT_SIZE/TWO-1,label(value),{anchor:'end'})).join('')}</g>`;
}

/** An axis's name, read upward, to the left of a plot's ticks' labels. */
export const leftAxisName=(plot,name,room=MARGIN.left)=>text(plot.left-room+FONT_SIZE,(plot.top+plot.bottom)/TWO,name,{anchor:'middle',rotate:UPWARD});

/**
 * A guide down a drawing at x, from `top` to `bottom`, as a path's d: broken where it would pass through any of `boxes`
 * ([left, top, right, bottom], a label's), GUIDE_CLEAR from each, so that no line runs through text; no piece shorter
 * than HATCH_SHORTEST.
 */
export function guideD(x,top,bottom,boxes){
  const cuts=boxes.filter(b=>x>=b[0]-GUIDE_CLEAR&&x<=b[TWO]+GUIDE_CLEAR).map(b=>[b[1]-GUIDE_CLEAR,b[THREE]+GUIDE_CLEAR]).sort((a,b)=>a[0]-b[0]);
  let d='',from=top;
  for(const [a,b] of [...cuts,[bottom,bottom]]){if(Math.min(a,bottom)-from>=HATCH_SHORTEST)d+=`M${round(x)},${round(from)}V${round(Math.min(a,bottom))}`;from=Math.max(from,b)}
  return d;
}
