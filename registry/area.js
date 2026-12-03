// A standalone area's records, read from its file alone (registry/README.md, "How it is organized": standalone areas).
// A module a copy ships without the registry -- VocalWind's public copy (scripts/lib/vocalwind-files.mjs
// VOCALWIND_PUBLIC) -- has its records filed in an area whose file says who carries it (`standalone`), each value
// written there: none derived, none read from another area. This imports nothing, so that such a copy carries it and
// the area's file alone; registry.js reads the same file as every area. A test's perturbation moves a setting here as
// registry.js's moves it there (MUSEBOTS_REGISTRY_PERTURB, 'setting:<record>:<name>'; test/registry-read.test.mjs).
//   settingsIn(area, id) -> the record's settings, each its value, copied and frozen whole, as registry.js settingsOf
//     gives them
//   constantIn(constants, name) -> a physical constant's value from registry/physics/constants.json, as registry.js
//     constant gives it
// (A test's perturbation, read at each call as registry.js reads it. Never set where the system plays.)
const PERTURBED=(()=>{const said=globalThis.process?.env?.MUSEBOTS_REGISTRY_PERTURB;return said?JSON.parse(said):null})();
const perturbed=()=>globalThis.MUSEBOTS_REGISTRY_PERTURB??PERTURBED;
const frozenCopy=value=>value&&typeof value==='object'?Object.freeze(Array.isArray(value)?value.map(frozenCopy):Object.fromEntries(Object.entries(value).map(([key,inner])=>[key,frozenCopy(inner)]))):value;
export function settingsIn(area,id){
  const record=area?.standalone?area.methods?.[id]:null,moved=perturbed();
  if(!record)throw new Error(`registry: ${id} is not a record of a standalone area`);
  return Object.freeze(Object.fromEntries(Object.entries(record.settings??{}).map(([name,leaf])=>{
    if(!Object.hasOwn(leaf,'value')||Object.hasOwn(leaf,'derive'))throw new Error(`registry: ${id} ${name} is not written in its standalone area`);
    const key=`setting:${id}:${name}`;
    return [name,frozenCopy(moved&&Object.hasOwn(moved,key)?moved[key]:leaf.value)];
  })));
}
export function constantIn(constants,name){
  const leaf=constants?.constants?.[name];
  if(!leaf||!Object.hasOwn(leaf,'value'))throw new Error(`registry: no constant ${name}`);
  return leaf.value;
}
