// A WebAssembly module's memory as its import declares it -- its least and most, in pages, and whether it is shared --
// read from the module's bytes before it is compiled: the shared memory an engine's host makes for a threaded build
// must agree with it. The winds' engine's host reads its module's so (openwind-stream.js), and the voice's
// (vocalwind-wasi.js). By the module's binary format (the WebAssembly Core Specification, "Binary Format": its
// preamble, its sections, the import section's entries, an unsigned integer in LEB128).
//   memoryLimits(bytes) -> {initial, maximum, shared} (in pages; no maximum where it declares none), or null where the
//   module imports no memory

// Its preamble: the magic number and the version, four bytes each.
import TABLES from './wasm-memory.json' with {type:'json'};
const PREAMBLE_BYTES=TABLES.PREAMBLE_BYTES;
// An unsigned LEB128 integer: seven bits a byte, the lowest first, a byte's high bit saying another follows.
const LEB_BITS=TABLES.LEB_BITS,LEB_VALUE=TABLES.LEB_VALUE,LEB_MORE=TABLES.LEB_MORE;
// The import section's id, and an import's kinds: a function, a table, a global (a memory is the fourth).
const IMPORT_SECTION=TABLES.IMPORT_SECTION;
const FUNCTION=0,TABLE=1,GLOBAL=TABLES.GLOBAL;
// Limits' flags: a maximum follows the least; the memory is shared.
const HAS_MAXIMUM=1,SHARED=TABLES.SHARED;
// A global's type: its value's type and whether it changes, a byte each.
const GLOBAL_TYPE_BYTES=TABLES.GLOBAL_TYPE_BYTES;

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
