/* Thread role of public/studio/engines/vocalwind-worker.js for the command-line WebAssembly host. */
import {parentPort} from 'node:worker_threads';
import {threadMain} from '../../../public/studio/engines/vocalwind-wasi.js';

parentPort.once('message',data=>threadMain(data,message=>parentPort.postMessage(message)));
