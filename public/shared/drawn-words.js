// The words a drawing writes, each registered once where it is drawn and each a figure's own to change (the owner,
// 29 November 2026: "I need a method for direct-editing all figure content and settings; make sure the tools are
// factored appropriately"; docs/PRINT_FIGURES.md, "Every word a figure's own"). A module that draws words exports
// them as its defaults; a drawing takes `words`, any of them given again, and writes what wordsOf gives.

// Words more than one kind of drawing writes, registered here once: the axes' names, and a panel's letter before its
// label ({letter}: a, b, ...).
export const SHARED_WORDS=Object.freeze({time:'time (s)',frequency:'frequency (Hz)',level:'level (dB)',panel:'({letter}) {label}'});

/** A drawing's words: its module's defaults, with any a figure gives in their place. A word the defaults do not have
 * is refused by name, so that a misspelt key in a figure's file is said, never ignored. */
export function wordsOf(defaults,given={}){
  for(const key of Object.keys(given??{}))if(!Object.hasOwn(defaults,key))
    throw new Error(`no word ${key} here (its words: ${Object.keys(defaults).join(', ')})`);
  return {...defaults,...given};
}

/** A word with numbers in it, as "cents from {hz} Hz": each {name} the value given for it, written as a template
 * literal writes it. */
export const filled=(template,values)=>String(template).replace(/\{(\w+)\}/g,(whole,name)=>Object.hasOwn(values,name)?`${values[name]}`:whole);
