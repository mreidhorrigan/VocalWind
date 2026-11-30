// A print figure's style (docs/PRINT_FIGURES.md, "Styles"; styles.json): how wide it is on its page, how large its text
// is there, its font, whether its title is drawn in it, and the weights its strokes take on the page. The drawings draw
// on a canvas in points with their text at 10 (art.mjs FONT_SIZE, line-art.js's); a style that gives its text's size
// has the canvas made as wide as puts that text at that size once the drawing is scaled to its page's width, so a
// figure is laid out for the page it is printed on, never shrunk after. A style's stroke weights are the music book's
// way (2024_MusicBookProject/CHARTS normalize_svg.py: every stroke one of three weights on the page): each stroke as
// drawn is thin, regular or heavy (art.mjs STROKE), and takes its role's weight.
//   styleOf(asked) -> the style: by its name in styles.json, or an object over `plain`
//   pageOf(style, figure) -> {widthMm, canvasWidth, scale, titled}: the figure's width on its page, the canvas its
//     drawing is given, the page's points to a canvas point, and whether its title is drawn
//   styled(svg, style, page) -> the drawing in its style, sized for its page
import {readFileSync} from 'node:fs';
import {FONT_SIZE,STROKE} from './art.mjs';

const STYLES=JSON.parse(readFileSync(new URL('./styles.json',import.meta.url),'utf8')).styles;
export const DEFAULT_STYLE='plain';
// The canvas the first drawings were made for (line-art.js WIDTH): a style that gives no text size draws on it.
const PLAIN_CANVAS=720;
const POINTS_PER_INCH=72;
const MM_PER_INCH=25.4;
// A stroke as drawn is thin up to halfway from the thin weight to the regular one, heavy from halfway to the heavy one.
const HALFWAY=0.5;
// A weight on the canvas is written to three decimals.
const WEIGHT_DIGITS=3;

/** The style asked for: by its name, or its own settings over `plain`'s. */
export function styleOf(asked){
  if(asked===undefined||asked===null)return {name:DEFAULT_STYLE,...STYLES[DEFAULT_STYLE]};
  if(typeof asked==='string'){
    if(!Object.hasOwn(STYLES,asked))throw new Error(`no figure style ${asked} (${Object.keys(STYLES).join(', ')})`);
    return {name:asked,...STYLES[asked]};
  }
  return {name:'given',...STYLES[asked.like??DEFAULT_STYLE],...asked};
}

/** A figure's page under a style: its own width where it gives one, else the style's. */
export function pageOf(style,figure={}){
  const widthMm=figure.widthMm??style.widthMm,widthPt=widthMm*POINTS_PER_INCH/MM_PER_INCH;
  const canvasWidth=style.textPt?Math.round(widthPt*FONT_SIZE/style.textPt):PLAIN_CANVAS;
  return {widthMm,canvasWidth,scale:widthPt/canvasWidth,titled:figure.titled??style.titled??true};
}

/**
 * The drawing sized for a page `widthMm` wide, its height in proportion, its viewBox (its points) as drawn: ours, or
 * the charts' (matplotlib's, its size in points after its XML declaration).
 */
export function printable(svg,widthMm){
  return svg.replace(/<svg([^>]*?) width="([\d.]+)(?:pt)?" height="([\d.]+)(?:pt)?"/,(_,rest,width,height)=>
    `<svg${rest} width="${widthMm}mm" height="${+(widthMm*height/width).toFixed(2)}mm"`);
}

/** The drawing's own stretches, between the engravings set in it (an <svg> inside it: LilyPond's, drawn in its own units). */
function ownStretches(svg,change){
  const first=svg.indexOf('<svg');
  let out='',at=0;
  for(let inner=svg.indexOf('<svg',first+1);inner>=0;inner=svg.indexOf('<svg',at)){
    const end=svg.indexOf('</svg>',inner);
    if(end<0)break;
    out+=change(svg.slice(at,inner))+svg.slice(inner,end+'</svg>'.length);
    at=end+'</svg>'.length;
  }
  return out+change(svg.slice(at));
}

/** The drawing in its style: its font, each of its own strokes at its role's weight on the page, and its size on the page. */
export function styled(svg,style,page){
  let out=svg;
  if(style.fontFamily)out=out.replace(/(<svg[^>]*? font-family=")[^"]*"/,(_,before)=>`${before}${style.fontFamily}"`);
  if(style.strokesPt){
    const thinTo=STROKE.thin+(STROKE.regular-STROKE.thin)*HALFWAY,regularTo=STROKE.regular+(STROKE.heavy-STROKE.regular)*HALFWAY;
    out=ownStretches(out,stretch=>stretch.replace(/stroke-width="([\d.]+)"/g,(_,drawn)=>{
      const role=Number(drawn)<=thinTo?'thin':Number(drawn)<=regularTo?'regular':'heavy';
      return `stroke-width="${+(style.strokesPt[role]/page.scale).toFixed(WEIGHT_DIGITS)}"`;
    }));
  }
  return printable(out,page.widthMm);
}
