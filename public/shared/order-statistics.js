// A list's order statistics, by sorting it: its median and its quantiles, written once. pitch-course.js gives them to its
// readers; VocalWind's voice analysis reads them here, where nothing but the list is needed, so that its public copy
// holds them without the registry (scripts/lib/vocalwind-files.mjs VOCALWIND_PUBLIC).

// The median of `values` (numbers): the middle one, or the mean of the two in the middle; null for none.
export const median=values=>{if(!values.length)return null;const sorted=[...values].sort((a,b)=>a-b),middle=sorted.length>>1;return sorted.length&1?sorted[middle]:(sorted[middle-1]+sorted[middle])/2};
// The `q` quantile of `values` (0 the least, 1 the greatest): the value at the nearest rank; null for none.
export const quantile=(values,q)=>{if(!values.length)return null;const sorted=[...values].sort((a,b)=>a-b);return sorted[Math.min(sorted.length-1,Math.max(0,Math.round(q*(sorted.length-1))))]};
