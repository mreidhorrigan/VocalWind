// Where a crate is built, so that a checkout beside the trunk's -- a session's folder, branches/<topic>/
// (scripts/musebots.sh branches) -- never builds over the programs that the trunk's tools, its tests and the owner's live engines
// run. The trunk's checkout builds where it always has; any other builds in a folder of its own, the same name with its
// checkout's hash, as the cores' are (scripts/build-musical-core.mjs). (Found 19 November 2026 as the first sessions
// beside the trunk's began: every tool of the voice's crate named one folder, mended on dev/voice-hash by its own
// native/vocaltract/build-folder.mjs; the grains', WORLD's, the snare's and the winds' crates did likewise, and the
// studio's WebAssembly built in the scratch folder that a branch's folder links to the trunk's.) The winds' workers in
// Python ask the same of render/synthesis/workers/places.py build_folder, which gives the same name.
//   CHECKOUT              the checkout's top (the trunk's, or a branch's folder)
//   IN_TRUNK              whether it is the trunk's: its .git a folder, where a worktree's is a file naming it
//   checkoutFolder(name)  `name` in the trunk; `name`-<the checkout's hash> in any other
//   CARGO_CACHE           the user's cache's musebots-cargo/, where crates build outside this synced folder
//   remappedPaths()       rustc's flags writing this machine's folders, in what it builds, as names of their own: the
//                         user's folder `home`, cargo's `cargo`, the checkout's `musebots` (rustc takes the last flag
//                         that matches a path, so the folders within come after the folder that holds them: found 22
//                         November 2026, the page's engine naming cargo's folder `home/.cargo`)
//   remappedCPaths()      the C compiler's flag doing the same for the user's folder, which holds cargo's and the
//                         build's own (one: cc splits CFLAGS at spaces, and the checkout's path has them)
//   PROGRAMS              the folder of the programs a launcher's first step compiled, or none: where it is set
//                         nothing here compiles (MUSEBOTS_PROGRAMS, which scripts/lib/compiled-first.sh sets)
//   target(name)          where the crate `name` of native/musebots/programs.json is built, as native/musebots
//                         src/programs.rs builds it, its home's folder named for this checkout
//   programs(name)        its programs, for every tool that runs them: where each stands (`path`) and whether they are
//                         here (`available`) -- built where cargo is, or, under a launcher, those its first step
//                         compiled (bash scripts/musebots.sh compile) and nothing built
import {spawnSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {existsSync,lstatSync,readFileSync} from 'node:fs';
import {homedir,platform} from 'node:os';
import {join,resolve} from 'node:path';
import {fileURLToPath} from 'node:url';

const HASH_LENGTH=12;
export const CHECKOUT=resolve(fileURLToPath(new URL('../../../',import.meta.url)));
export const IN_TRUNK=(()=>{try{return lstatSync(join(CHECKOUT,'.git')).isDirectory()}catch{return true}})();
const HASH=createHash('sha256').update(CHECKOUT).digest('hex').slice(0,HASH_LENGTH);
export const checkoutFolder=name=>IN_TRUNK?name:`${name}-${HASH}`;
export const CARGO_CACHE=join(platform()==='darwin'?join(homedir(),'Library','Caches'):process.env.XDG_CACHE_HOME||join(homedir(),'.cache'),'musebots-cargo');
export const remappedPaths=()=>[`--remap-path-prefix=${homedir()}=home`,`--remap-path-prefix=${process.env.CARGO_HOME||join(homedir(),'.cargo')}=cargo`,
  `--remap-path-prefix=${CHECKOUT}=musebots`];
export const remappedCPaths=()=>`-ffile-prefix-map=${homedir()}=home`;

// Compiled first, and only first (the owner, 8 December 2026: "THE POINT IS THAT COMPILATION HAPPENS BEFORE LAUNCH";
// "You can chain compilation but only if all compilation is completed as only the first step."; "a compile failure
// does need to be read immediately."). Until then each tool called cargo wherever it was used, a chain's every step
// among them: an error of compilation was a run's error, minutes or hours in, and what a session built or edited
// meanwhile reached the steps still to come (the soprano saxophone's test of that evening, stopped seven minutes in).
// A session's tools and tests build where cargo is, as they always have. A launcher's first step compiles every
// program (bash scripts/musebots.sh compile, through scripts/lib/compiled-first.sh) and gives the steps after it the
// folder they stand in, PROGRAMS: with it set nothing here calls the compiler, and a program not among them is said,
// never built in its place.
export const PROGRAMS=process.env.MUSEBOTS_PROGRAMS||null;
// (A build for this machine's own processor, as the engine and its tuner are built; the most cargo may say back of
// one crate's build, bytes.)
const NATIVE='-C target-cpu=native',SAID_MOST=1<<26;
// (The register of crates, read when a tool first asks for one, through this checkout's top: a copy that carries this
// module without it, VocalWind's public one, asks for none.)
let register=null;
const registered=()=>register??=JSON.parse(readFileSync(join(CHECKOUT,'web-musebots','native','musebots','programs.json'),'utf8'));
const entryOf=name=>registered().crates[name]??(()=>{throw new Error(`no crate named ${name} in native/musebots/programs.json`)})();
export function target(name){
  const entry=entryOf(name);
  const home=entry.home==='cache'?CARGO_CACHE:process.env[entry.env]||join(homedir(),registered().homes[entry.home],entry.in);
  return join(home,checkoutFolder(entry.folder));
}
// `name` its crate's in the register, `said` how much of a failed build's own words a reason quotes.
export function programs(name,{said}){
  const {what,crate,native=false}=entryOf(name),built=target(name),manifest=fileURLToPath(new URL(`../../${crate}/Cargo.toml`,import.meta.url));
  const path=program=>PROGRAMS?join(PROGRAMS,program):join(built,'release',program);
  const lacking=names=>names.filter(name=>!existsSync(path(name)));
  // (Cargo asked for `which` of its programs: every tool and the launcher's first step ask it alike, so that neither
  // builds again what the other built.)
  const cargo=which=>spawnSync('nice',['-n','10','cargo','build','--release','-j','2',...which,'--manifest-path',manifest,'--target-dir',built],
    {encoding:'utf8',maxBuffer:SAID_MOST,env:native?{...process.env,RUSTFLAGS:NATIVE}:process.env});
  const failed=ran=>ran.error||ran.status!==0?(ran.error?.message??ran.stderr??'').trim():null;
  // Whether its programs `names` are here -> {available, reason?}.
  const available=(...names)=>{
    if(PROGRAMS){
      const none=lacking(names);
      return none.length?{available:false,reason:`${what}: ${none.join(', ')} is not among the programs compiled before this was launched (${PROGRAMS}), and nothing is compiled after: launch it again by its command, whose first step compiles them all`}:{available:true};
    }
    const why=failed(cargo(names.flatMap(name=>['--bin',name])));
    if(why!==null)return {available:false,reason:`${what} did not build here: ${why.slice(-said)}`};
    const none=lacking(names);
    return none.length?{available:false,reason:`${what} is not where it was built (${path(none[0])})`}:{available:true};
  };
  return Object.freeze({path,available});
}
