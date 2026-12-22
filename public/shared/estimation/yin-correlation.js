/* The fixed-support differences use linear convolution of the reversed
first window and the frame. Where cancellation dominates, remeasure
directly. Retain float64 precision through the entire transform. */
import {Fft} from '../grains/fft.js';
import {DOUBLING} from '../units.js';
import VOCALWIND_AREA from '../../../registry/method/vocalwind.json' with {type:'json'};
import {settingsIn} from '../../../registry/area.js';
// Its choices, the registry's (registry/method/vocalwind.json: yin-correlation).
export const YIN_CORRELATION_SETTINGS=settingsIn(VOCALWIND_AREA,'yin-correlation');
const TRANSFORM=YIN_CORRELATION_SETTINGS.transform;
export function yinFixedDifferences(samples,width,maxLag,{maxTransform=TRANSFORM.unasked}={}){
  if(!samples||!Number.isSafeInteger(samples.length)||!Number.isSafeInteger(width)||width<1||!Number.isSafeInteger(maxLag)||maxLag<0||width+maxLag>samples.length||
    !Number.isSafeInteger(maxTransform)||maxTransform<TRANSFORM.least||maxTransform>TRANSFORM.most)throw new RangeError('Invalid YIN correlation support/budget');
  let size=TRANSFORM.least;while(size<width+samples.length-1){size*=DOUBLING;if(size>maxTransform)throw new RangeError('YIN transform budget exceeded');}
  const p=new Fft(size),a=new Float64Array(size),ai=new Float64Array(size),b=new Float64Array(size),bi=new Float64Array(size),prefix=new Float64Array(samples.length+1);
  for(let i=0;i<samples.length;i++){
    if(!Number.isFinite(samples[i]))throw new TypeError('Finite YIN samples required');
    b[i]=samples[i];prefix[i+1]=prefix[i]+samples[i]*samples[i];if(i<width)a[width-1-i]=samples[i];}
  if(!Number.isFinite(prefix.at(-1)))throw new RangeError('YIN sample energy overflow');
  p.forward(a,ai);p.forward(b,bi);
  for(let i=0;i<size;i++){const r=a[i]*b[i]-ai[i]*bi[i];ai[i]=a[i]*bi[i]+ai[i]*b[i];a[i]=r;}
  p.inverse(a,ai);
  const differences=new Float64Array(maxLag+1);let directFallbacks=0;
  for(let lag=1;lag<=maxLag;lag++){
    const scale=prefix[width]+prefix[width+lag]-prefix[lag],correlation=a[width-1+lag]/size;let value=scale-(correlation+correlation);
    if(value<=YIN_CORRELATION_SETTINGS.directBelowShare*scale){value=0;for(let j=0;j<width;j++){const d=samples[j]-samples[j+lag];value+=d*d;}directFallbacks++;}
    if(!Number.isFinite(value))throw new RangeError('Nonfinite YIN transform result');differences[lag]=value;
  }
  return {differences,transformSize:size,directFallbacks,kind:'floating-point-approximation'};
}
