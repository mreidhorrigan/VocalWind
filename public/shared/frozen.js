// A table read from JSON frozen whole -- every object and list in it -- as a module's own literal written frozen was
// (research/RESEARCH_BACKLOG.md R4: a table as JSON beside its reader).
export const deepFrozen=value=>{
  if(value!==null&&typeof value==='object'&&!Object.isFrozen(value)){Object.freeze(value);for(const inner of Object.values(value))deepFrozen(inner)}
  return value;
};
// A table read from JSON with the objects at `paths` frozen (each a list of keys from its top), as a literal written
// with Object.freeze around some of its objects alone was.
export const frozenAt=(value,paths)=>{for(const path of paths)Object.freeze(path.reduce((at,key)=>at[key],value));return value};
