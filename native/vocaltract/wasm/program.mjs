/* Program role of public/studio/engines/vocalwind-worker.js for the command-line WebAssembly host. */
import {parentPort} from 'node:worker_threads';
import {programMain} from '../../../public/studio/engines/vocalwind-wasi.js';

parentPort.once('message',data=>programMain(data,(message,transfer=[])=>parentPort.postMessage(message,transfer)));
