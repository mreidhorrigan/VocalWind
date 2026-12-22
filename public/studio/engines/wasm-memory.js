/* Load the compiled engines once per worker. Instantiate the compiled module
synchronously so a link error reaches the caller. Before compilation read
any shared memory limits from the import section (WebAssembly binary format). */
import TABLES from './wasm-memory.json' with {type:'json'};
const {PREAMBLE_BYTES,LEB_BITS,LEB_VALUE,LEB_MORE,IMPORT_SECTION,GLOBAL,SHARED,GLOBAL_TYPE_BYTES}=TABLES;
const FUNCTION=0,TABLE=1,HAS_MAXIMUM=1;

export async function bytesOf(url){
  const response=await fetch(url);
  if(!response.ok)throw new Error(`${url} returned HTTP ${response.status}`);
  return new Uint8Array(await response.arrayBuffer());
}
export const compiled=async url=>WebAssembly.compile(await bytesOf(url));
export function emscripten(create,module,log){
  const print=log&&((line)=>log.push(line));
  return create({instantiateWasm(imports,receive){
    const instance=new WebAssembly.Instance(module,imports);
    receive(instance,module);return instance.exports;
  },...(log?{print,printErr:print}:{})});
}
export function memoryLimits(bytes){
  const b=new Uint8Array(bytes.buffer??bytes,bytes.byteOffset??0,bytes.byteLength);let at=PREAMBLE_BYTES;
  const leb=()=>{let v=0,shift=0,byte;do{byte=b[at++];v+=(byte&LEB_VALUE)*2**shift;shift+=LEB_BITS}while(byte&LEB_MORE);return v};
  const name=()=>{const n=leb();at+=n};
  while(at<b.length){
    const id=b[at++],size=leb(),end=at+size;
    if(id!==IMPORT_SECTION){at=end;continue}
    for(let k=leb();k>0;k--){
      name();name();const kind=b[at++];
      if(kind===FUNCTION){leb();continue}
      if(kind===TABLE){at++;const f=b[at++];leb();if(f&HAS_MAXIMUM)leb();continue}
      if(kind===GLOBAL){at+=GLOBAL_TYPE_BYTES;continue}
      const flags=b[at++],initial=leb(),maximum=flags&HAS_MAXIMUM?leb():undefined;return {initial,maximum,shared:Boolean(flags&SHARED)};
    }
    at=end;
  }
  return null;
}
