// The tract as the tube its model sounds (docs/PRINT_FIGURES.md, "The tract as a tube"): each voice a row, its
// sections from the glottis (left, closed) to the lips (right, open), each as long as it is and as wide as a circle
// of its area is across -- length and width on one scale, so a longer tract is a longer drawing and a narrowing is
// narrow. The tubes begin at one place, so that where each ends is its length against the others'; each end says its
// length. The outline steps as the model's sections do: nothing is smoothed.
//   tubeSvg({tubes: [{label, lengthCm: [each section's], areaCm2: [each section's]}], title, width, titled}) -> SVG
// Every tube says what it is (data-label, data-length-cm, data-sections).
import {FONT_SIZE,LABEL_GAP,MARGIN,SMALL_SIZE,bottomAxis,line,path,round,svgOpen,text,textWidth,topOf} from './art.mjs';

// The axis's ticks (cm); the gap between one tube's row and the next's name (points).
const CM_TICK=2;
const ROW_GAP=12;
// The widest a length's label is (what room is kept past the longest tube's end).
const WIDEST_LENGTH='00.0 cm';
const TWO=2;
const DECIMALS=1;

const total=values=>values.reduce((sum,value)=>sum+value,0);

/** The tubes drawn, one under another, from one glottis. */
export function tubeSvg({tubes,title='The tract as a tube',width,titled=true,lengthName='distance from the glottis (cm)',ends=['glottis','lips']}){
  if(!tubes?.length)throw new Error('a tube figure has tubes');
  for(const tube of tubes)if(!tube.lengthCm?.length||tube.lengthCm.length!==tube.areaCm2?.length)throw new Error(`${tube.label}: a tube is its sections' lengths and as many areas`);
  const lengths=tubes.map(tube=>total(tube.lengthCm)),axisCm=Math.ceil(Math.max(...lengths)/CM_TICK)*CM_TICK;
  const left=MARGIN.right+textWidth(ends[0],SMALL_SIZE)+LABEL_GAP*TWO,right=width-MARGIN.right-textWidth(WIDEST_LENGTH,SMALL_SIZE)-LABEL_GAP*TWO;
  const scale=(right-left)/axisCm,x=cm=>left+cm*scale,radius=area=>Math.sqrt(area/Math.PI)*scale;
  let y=topOf(titled),rows='';
  tubes.forEach((tube,index)=>{
    const half=Math.max(...tube.areaCm2.map(radius)),nameY=y+FONT_SIZE,centre=nameY+LABEL_GAP+half;
    // From the closed end round the top to the lips, and along the bottom: the lips' end stays open.
    let upper=`M${round(x(0))},${round(centre+radius(tube.areaCm2[0]))}V${round(centre-radius(tube.areaCm2[0]))}`,lower=`M${round(x(0))},${round(centre+radius(tube.areaCm2[0]))}`,at=0;
    tube.lengthCm.forEach((length,section)=>{
      at+=length;
      const next=tube.areaCm2[section+1];
      upper+=`H${round(x(at))}`+(next===undefined?'':`V${round(centre-radius(next))}`);
      lower+=`H${round(x(at))}`+(next===undefined?'':`V${round(centre+radius(next))}`);
    });
    rows+=`<g class="tube" data-label="${tube.label.replace(/"/g,'&quot;')}" data-index="${index}" data-length-cm="${round(lengths[index])}" data-sections="${tube.lengthCm.length}">`+
      text(x(0),nameY,tube.label,{cls:'tube-name'})+path(upper+lower,{cls:'tube-outline'})+
      text(x(lengths[index])+LABEL_GAP,centre+SMALL_SIZE/TWO-1,`${lengths[index].toFixed(DECIMALS)} cm`,{size:SMALL_SIZE,cls:'tube-length'})+
      // (The ends are named once, on the first tube.)
      (index===0?text(x(0)-LABEL_GAP,centre+SMALL_SIZE/TWO-1,ends[0],{anchor:'end',size:SMALL_SIZE,cls:'tube-end'})+
        text(x(lengths[index]),centre-half-LABEL_GAP,ends[1],{anchor:'middle',size:SMALL_SIZE,cls:'tube-end'}):'')+'</g>';
    y=centre+half+ROW_GAP;
  });
  const axis=y,ticks=[];
  for(let cm=0;cm<=axisCm;cm+=CM_TICK)ticks.push(cm);
  return `${svgOpen({title,width,height:axis+MARGIN.bottom,titled})}<g class="tubes" data-points-per-cm="${round(scale)}">${rows}</g>`+
    line(x(0),axis,x(axisCm),axis,{cls:'axis'})+bottomAxis({left:x(0),right:x(axisCm),top:topOf(titled),bottom:axis},ticks,x,cm=>cm,lengthName)+'</svg>';
}
