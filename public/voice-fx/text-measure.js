// How much room a line of text takes, from its font's own metrics (text-widths.js, made by scripts/make-text-widths.py
// from Times New Roman and Arial, which is Helvetica's metrics): its width, and how far its glyphs reach above and below
// its baseline. The drawings lay their text out by it -- for that, as wide as the wider of the two fonts sets it, so
// that a layout holds in either -- and the print figures' layout reading (render/print/figure-check.mjs) reads where
// a drawing's text stands by it, in the font the drawing names.
//   textBox(content, {size, family, bold}) -> {width, top, bottom}: points; top and bottom from the baseline, up positive
//   layoutWidth(content, size, {bold}) -> the width the wider of the two fonts gives it
//   familyOf(fontFamily) -> 'times' or 'helvetica': the face a CSS font-family list is set in
import {EXTRA,FALLBACK,TIMES_ADVANCE,TIMES_TOP,TIMES_BOTTOM,TIMES_BOLD_ADVANCE,TIMES_BOLD_TOP,TIMES_BOLD_BOTTOM,
  HELVETICA_ADVANCE,HELVETICA_TOP,HELVETICA_BOTTOM,HELVETICA_BOLD_ADVANCE,HELVETICA_BOLD_TOP,HELVETICA_BOLD_BOTTOM} from './text-widths.js';
import TABLES from './text-measure.json' with {type:'json'};

// The tables run from this character code; EXTRA's characters follow them.
const FIRST_CODE=TABLES.FIRST_CODE;
const ASCII_COUNT=TABLES.ASCII_COUNT;
const PER_EM=TABLES.PER_EM;
const FACES=Object.freeze({
  times:{regular:[TIMES_ADVANCE,TIMES_TOP,TIMES_BOTTOM],bold:[TIMES_BOLD_ADVANCE,TIMES_BOLD_TOP,TIMES_BOLD_BOTTOM]},
  helvetica:{regular:[HELVETICA_ADVANCE,HELVETICA_TOP,HELVETICA_BOTTOM],bold:[HELVETICA_BOLD_ADVANCE,HELVETICA_BOLD_TOP,HELVETICA_BOLD_BOTTOM]},
});
const SERIF=/times|(^|,)\s*serif\s*(,|$)|georgia|garamond/i;

/** The face a CSS font-family list is set in: a serif list in Times, any other in Helvetica. */
export const familyOf=fontFamily=>SERIF.test(String(fontFamily??''))?'times':'helvetica';

const indexOf=character=>{const code=character.codePointAt(0);
  if(code>=FIRST_CODE&&code<FIRST_CODE+ASCII_COUNT)return code-FIRST_CODE;
  const extra=EXTRA.indexOf(character);return extra<0?-1:ASCII_COUNT+extra};

/** A line of text's width, and how far its glyphs reach above and below its baseline (points). */
export function textBox(content,{size,family='helvetica',bold=false}){
  const [advance,top,bottom]=FACES[family in FACES?family:familyOf(family)][bold?'bold':'regular'];
  let width=0,high=0,low=0;
  for(const character of String(content)){
    const i=indexOf(character),[a,t,b]=i<0?FALLBACK:[advance[i],top[i],bottom[i]];
    width+=a;high=Math.max(high,t);low=Math.min(low,b);
  }
  return {width:width*size/PER_EM,top:high*size/PER_EM,bottom:low*size/PER_EM};
}

/** A line of text's width as the wider of the two fonts sets it (points): room enough in either. */
export const layoutWidth=(content,size,{bold=false}={})=>Math.max(...Object.keys(FACES).map(family=>textBox(content,{size,family,bold}).width));
