/* Each checkout has its own target directories. Launchers supply PROGRAMS
   after compiling once, so no later step can silently use a different build.
   Remap paths in binaries so local usernames stay out of packages. */
import {execFile,execFileSync,spawnSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {existsSync,lstatSync,readFileSync} from 'node:fs';
import {homedir,platform} from 'node:os';
import {dirname,join,resolve,sep} from 'node:path';
import {fileURLToPath} from 'node:url';
import {settingsIn} from '../../registry/area.js';
import CLI_SETTINGS from '../../registry/method/command-line.json' with {type:'json'};
export const CLI=settingsIn(CLI_SETTINGS,'command-line');
export const sha256=data=>createHash('sha256').update(data).digest('hex');
export const fileSha256=file=>sha256(readFileSync(file));
export const CHECKOUT=resolve(fileURLToPath(new URL('../../../',import.meta.url)));
export const IN_TRUNK=(()=>{try{return lstatSync(join(CHECKOUT,'.git')).isDirectory()}catch{return true}})();
const HASH=sha256(CHECKOUT).slice(0,CLI.checkoutDigits);
export const checkoutFolder=name=>IN_TRUNK?name:`${name}-${HASH}`;
export const CARGO_CACHE=join(platform()==='darwin'?join(homedir(),'Library','Caches'):process.env.XDG_CACHE_HOME||join(homedir(),'.cache'),'musebots-cargo');
export const remappedPaths=()=>[`--remap-path-prefix=${homedir()}=home`,`--remap-path-prefix=${process.env.CARGO_HOME||join(homedir(),'.cargo')}=cargo`,
  `--remap-path-prefix=${CHECKOUT}=musebots`];
export const remappedCPaths=()=>`-ffile-prefix-map=${homedir()}=home`;

export const PROGRAMS=process.env.MUSEBOTS_PROGRAMS||null;
const NATIVE='-C target-cpu=native';
const registered=()=>registered.read??=JSON.parse(readFileSync(join(CHECKOUT,'web-musebots','native','musebots','programs.json'),'utf8'));
export const windsLibrary=()=>join(homedir(),checkoutFolder(registered().homes['winds-model']));
const entryOf=name=>registered().crates[name]??(()=>{throw new Error(`no crate named ${name} in native/musebots/programs.json`)})();
export function target(name){
  const entry=entryOf(name);
  const home=entry.home==='cache'?CARGO_CACHE:process.env[entry.env]||join(homedir(),registered().homes[entry.home],entry.in);
  return join(home,checkoutFolder(entry.folder));
}
export function programs(name,{said}){
  const {what,crate,native=false}=entryOf(name),built=target(name),manifest=fileURLToPath(new URL(`../../${crate}/Cargo.toml`,import.meta.url));
  const path=program=>PROGRAMS?join(PROGRAMS,program):join(built,'release',program);
  const cargo=names=>['nice',['-n',String(CLI.buildNice),'cargo','build','--locked','--release','-j',String(CLI.buildJobs),...names.flatMap(name=>['--bin',name]),'--manifest-path',manifest,'--target-dir',built],
    {encoding:'utf8',maxBuffer:CLI.buildLogBytes,env:native?{...process.env,RUSTFLAGS:NATIVE}:process.env}];
  function checked(names,ran){
    if(ran&&(ran.error||ran.status!==0))return {available:false,reason:`${what} did not build here: ${(ran.stderr||ran.error?.message||'').trim().slice(-said)}`};
    const none=names.filter(name=>!existsSync(path(name)));
    if(!none.length)return {available:true};
    const reason=PROGRAMS?`${none.join(', ')} is not among the programs compiled before this was launched (${PROGRAMS}), and nothing is compiled after launch. Restart the command to prepare all its programs.`:`expected ${path(none[0])}`;
    return {available:false,reason:`${what}: ${reason}`};
  }
  const available=(...names)=>checked(names,PROGRAMS?null:spawnSync(...cargo(names)));
  const prepare=(...names)=>PROGRAMS?Promise.resolve(checked(names)):new Promise(resolve=>{
    execFile(...cargo(names),(error,_,stderr)=>resolve(checked(names,{status:error?.code??0,error,stderr})));
  });
  return Object.freeze({path,available,prepare});
}

const moduleTarget=name=>process.env.CARGO_TARGET_DIR||join(CARGO_CACHE,checkoutFolder(name));
export const MUSICAL_CORE_TARGET=moduleTarget('musical-core'),PATCH_LAYER_TARGET=moduleTarget('patch-layer');
export function ruleTexts(){
  const folder=join(CHECKOUT,'web-musebots','wasm','musical-core');
  const {sources}=JSON.parse(readFileSync(join(folder,'BUILT.json'),'utf8'));
  return Object.keys(sources).filter(file=>file.endsWith('.pl')&&!file.includes('/governing/')).map(file=>join(folder,file));
}

/* Read the actual local inputs from Cargo, including registry files read at build time. */
export function staticLibrary(crate,artifact,nice){
  const target=join(CARGO_CACHE,checkoutFolder(artifact)),base=join(target,'release','lib'+artifact);
  execFileSync('nice',['-n',String(nice),'cargo','build','--locked','--release','-q','--lib','--manifest-path',join(crate,'Cargo.toml'),'--target-dir',target],
    {stdio:'inherit',env:{...process.env,CARGO_ENCODED_RUSTFLAGS:remappedPaths().join('\x1f')}});
  const paths=readFileSync(base+'.d','utf8').split('\n')[0].split(': ')[1].split(/(?<!\\) /).map(s=>resolve(s.replaceAll('\\ ',' ')));
  const local=paths.filter(p=>p.startsWith(CHECKOUT+sep)),inputs=new Set([join(crate,'Cargo.lock'),...local]);
  for(const file of local)if(file.endsWith(sep+'src'+sep+'lib.rs'))inputs.add(resolve(dirname(file),'../Cargo.toml'));
  return {path:base+'.a',inputs:[...inputs]};
}
