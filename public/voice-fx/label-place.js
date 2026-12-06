// Where a drawing's label may stand: the nearest place to where it belongs at which its text clears every line of the
// drawing and every label already placed (docs/PRINT_FIGURES.md, "Checked by reading": no text over a line, none over
// text). A label's room is its text's box (text-measure.js, the wider of the drawings' two fonts); a line's, its
// segments. The places tried are a grid about the label's own place, nearest first; where none within reach is clear,
// the one standing farthest from every line is taken, and says so (clear: false).
//   segmentsOf(lines) -> [[x0, y0, x1, y1]]: each polyline ([[x, y]]) as its segments
//   labelBox(text, x, y, {size, anchor, bold}) -> [left, top, right, bottom]: the box of text set at (x, y), its baseline
//   placeLabel(text, {x, y, size, anchor, bold, segments, taken, bounds, reach, clear}) -> {x, y, box, moved, clear}
//   distanceToBox(segment, box) -> how far a segment stands from a box: 0 where it touches or enters it
import {textBox} from './text-measure.js';
import VOCALWIND_AREA from '../../registry/method/vocalwind.json' with {type:'json'};
import {settingsIn} from '../../registry/area.js';
// Its choices, the registry's (registry/method/vocalwind.json: label-place).
export const LABEL_PLACE_SETTINGS=settingsIn(VOCALWIND_AREA,'label-place');

// The grid's step, and how far a label may move from its place, at most (points).
const STEP=LABEL_PLACE_SETTINGS.step;
const REACH=LABEL_PLACE_SETTINGS.reach;
// A label stands at least this far from every line and every other label (points).
const CLEAR=LABEL_PLACE_SETTINGS.clear;
const FAMILIES=Object.freeze(['times','helvetica']);

/** Each polyline as its segments. */
export const segmentsOf=lines=>lines.flatMap(points=>points.slice(1).map((p,k)=>[points[k][0],points[k][1],p[0],p[1]]));

/** The box text set at (x, y) fills: its baseline at y, its anchor (start, middle, end) at x; the wider font's. */
export function labelBox(content,x,y,{size,anchor='start',bold=false}){
  const boxes=FAMILIES.map(family=>textBox(content,{size,family,bold}));
  const width=Math.max(...boxes.map(b=>b.width)),top=Math.max(...boxes.map(b=>b.top)),bottom=Math.min(...boxes.map(b=>b.bottom));
  const left=anchor==='middle'?x-width/2:anchor==='end'?x-width:x;
  return [left,y-top,left+width,y-bottom];
}

const crosses=(a,b,c,d)=>{const o=(p,q,r)=>(q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]);return (o(c,d,a)>0)!==(o(c,d,b)>0)&&(o(a,b,c)>0)!==(o(a,b,d)>0)};
const toSegment=(c,p,q)=>{const vx=q[0]-p[0],vy=q[1]-p[1],l=vx*vx+vy*vy,u=l?Math.max(0,Math.min(1,((c[0]-p[0])*vx+(c[1]-p[1])*vy)/l)):0;return Math.hypot(p[0]+u*vx-c[0],p[1]+u*vy-c[1])};

/** How far a segment stands from a box: 0 where it touches or enters it. */
export function distanceToBox([x0,y0,x1,y1],[left,top,right,bottom]){
  const p=[x0,y0],q=[x1,y1],within=([x,y])=>x>=left&&x<=right&&y>=top&&y<=bottom;
  if(within(p)||within(q))return 0;
  const corners=[[left,top],[right,top],[right,bottom],[left,bottom]];
  for(let k=0;k<corners.length;k++)if(crosses(p,q,corners[k],corners[(k+1)%corners.length]))return 0;
  return Math.min(...corners.map(c=>toSegment(c,p,q)),...[p,q].map(([x,y])=>Math.hypot(Math.max(left-x,0,x-right),Math.max(top-y,0,y-bottom))));
}
const boxGap=([aLeft,aTop,aRight,aBottom],[bLeft,bTop,bRight,bBottom])=>Math.max(aLeft-bRight,bLeft-aRight,aTop-bBottom,bTop-aBottom);
// (Whether a box reaches past its bounds on any side.)
const beyond=([left,top,right,bottom],[boundLeft,boundTop,boundRight,boundBottom])=>left<boundLeft||top<boundTop||right>boundRight||bottom>boundBottom;

/**
 * The nearest place to (x, y) -- within `reach` -- where `content`'s box clears every one of `segments` and every box
 * in `taken` by `clear`, and lies within `bounds` ([left, top, right, bottom]) where given; else the farthest-clear of
 * the places tried.
 */
export function placeLabel(content,{x,y,size,anchor='start',bold=false,segments=[],taken=[],bounds=null,reach=REACH,clear=CLEAR,step=STEP}){
  const offsets=[];
  for(let dx=-reach;dx<=reach+Number.EPSILON;dx+=step)for(let dy=-reach;dy<=reach+Number.EPSILON;dy+=step)if(Math.hypot(dx,dy)<=reach+Number.EPSILON)offsets.push([dx,dy]);
  offsets.sort((a,b)=>Math.hypot(...a)-Math.hypot(...b));
  const room=(box)=>{
    let least=reach;const [left,top,right,bottom]=box;
    for(const segment of segments){
      const [x0,y0,x1,y1]=segment;
      if(Math.min(x0,x1)>right+least||Math.max(x0,x1)<left-least||Math.min(y0,y1)>bottom+least||Math.max(y0,y1)<top-least)continue;
      least=Math.min(least,distanceToBox(segment,box));
      if(least===0)return 0;
    }
    for(const other of taken)least=Math.min(least,Math.max(0,boxGap(box,other)));
    return least;
  };
  let best=null;
  for(const [dx,dy] of offsets){
    const box=labelBox(content,x+dx,y+dy,{size,anchor,bold});
    if(bounds&&beyond(box,bounds))continue;
    const free=room(box);
    if(free>=clear)return {x:x+dx,y:y+dy,box,moved:Math.hypot(dx,dy),clear:true};
    if(!best||free>best.free)best={x:x+dx,y:y+dy,box,moved:Math.hypot(dx,dy),free};
  }
  return best?{x:best.x,y:best.y,box:best.box,moved:best.moved,clear:false}:{x,y,box:labelBox(content,x,y,{size,anchor,bold}),moved:0,clear:false};
}
