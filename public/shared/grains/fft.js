import encoded from './fourier.json' with {type:'json'};
let core,real,imaginary;
export const signalCore=()=>core??=new WebAssembly.Instance(new WebAssembly.Module(Uint8Array.from(atob(encoded),ch=>ch.charCodeAt(0)))).exports;
function store(dst,src){if(dst.set)dst.set(src);else for(let i=0;i<src.length;i++)dst[i]=src[i]}
function run(n,re,im,inverse,normalized=false){
  if(re.length!==n||im.length!==n)throw new RangeError('Mismatched Fourier channels');
  const api=signalCore();
  if(real?.length!==n){
    const at=api.prepare(n);if(!at){real=null;throw new RangeError('Invalid Fourier frame size')}
    real=new Float64Array(api.memory.buffer,at,n);imaginary=new Float64Array(api.memory.buffer,at+real.byteLength,n);
  }
  real.set(re);imaginary.set(im);
  if(!api.transform(inverse,normalized))throw new Error('Missing Fourier frame');
  store(re,real);store(im,imaginary);
}
export class Fft{
  constructor(size){
    if(!(Number.isSafeInteger(size)&&size>1&&(size&(size-1))===0))throw new RangeError(`FFT size ${size} is not a power of two`);
    this.size=size;this.levels=Math.log2(size)}
  transform(re,im,sign){run(this.size,re,im,sign>0)}
  forward(re,im){this.transform(re,im,-1)}
  inverse(re,im){this.transform(re,im,1)}
}
export function fftInPlace(re,im){if(re.length>1)run(re.length,re,im,false)}
export function inverseFftInPlace(re,im){if(re.length>1)run(re.length,re,im,true,true)}
