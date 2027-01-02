/* The settings of registry/method/command-line.json, worked out, for what ships without the rest of the registry. Written by
`bash scripts/musebots.sh registry view` (native/registry src/view/browser.rs), never by hand. */
const VALUES={"settings":{
"command-line":{"notFound":127,"exampleBytes":268435456,"gitBytes":268435456,"diagnosticArgs":3,"diagnosticTail":400,"runStartTolerance":120000,"hostNameBytes":256,"runTitleChars":48,"testJobs":2,"testHung":600,"testStirs":5,"runPoll":30,"signalPoll":100,"logBlock":65536,"shortDigest":12,"archiveDigest":16,"checkoutDigits":12,"programDigits":16,"buildJobs":2,"buildNice":10,"buildLogBytes":67108864,"usage":2,"interrupted":130,"parentPoll":1}
}};
const own=(table,key)=>table&&Object.hasOwn(table,key)?table[key]:undefined;
const held=(at,found)=>{
  const moved=own(globalThis.MUSEBOTS_REGISTRY_PERTURB,at)??found;
  if(moved===undefined)throw new Error(`registry: there is no ${at}`);
  return moved;
};
export const setting=(method,name)=>held(`setting:${method}:${name}`,own(own(VALUES.settings,method),name));
export const frozenCopy=value=>value&&typeof value==='object'?Object.freeze(Array.isArray(value)?value.map(frozenCopy):Object.fromEntries(Object.entries(value).map(([key,inner])=>[key,frozenCopy(inner)]))):value;
export const settingsOf=method=>Object.freeze(Object.fromEntries(Object.keys(held(`method:${method}`,own(VALUES.settings,method))).map(name=>[name,frozenCopy(setting(method,name))])));
