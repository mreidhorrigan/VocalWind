// Where a crate is built, so that a checkout beside the trunk's -- a session's folder, branches/<topic>/
// (scripts/branches.mjs) -- never builds over the programs that the trunk's tools, its tests and the owner's live engines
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
import {createHash} from 'node:crypto';
import {lstatSync} from 'node:fs';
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
