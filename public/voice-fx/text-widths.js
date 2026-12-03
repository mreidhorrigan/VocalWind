// Each character's advance, and how far its glyph reaches above and below the baseline, in thousandths of an em, for the
// print figures' fonts, regular and bold, read from their table (text-widths.json, measured by scripts/make-text-widths.py).
import WIDTHS from './text-widths.json' with {type:'json'};
export const EXTRA=WIDTHS.extra;
export const FALLBACK=Object.freeze(WIDTHS.fallback);
export const TIMES_ADVANCE=Object.freeze(WIDTHS.faces.TIMES.advance);
export const TIMES_TOP=Object.freeze(WIDTHS.faces.TIMES.top);
export const TIMES_BOTTOM=Object.freeze(WIDTHS.faces.TIMES.bottom);
export const TIMES_BOLD_ADVANCE=Object.freeze(WIDTHS.faces.TIMES_BOLD.advance);
export const TIMES_BOLD_TOP=Object.freeze(WIDTHS.faces.TIMES_BOLD.top);
export const TIMES_BOLD_BOTTOM=Object.freeze(WIDTHS.faces.TIMES_BOLD.bottom);
export const HELVETICA_ADVANCE=Object.freeze(WIDTHS.faces.HELVETICA.advance);
export const HELVETICA_TOP=Object.freeze(WIDTHS.faces.HELVETICA.top);
export const HELVETICA_BOTTOM=Object.freeze(WIDTHS.faces.HELVETICA.bottom);
export const HELVETICA_BOLD_ADVANCE=Object.freeze(WIDTHS.faces.HELVETICA_BOLD.advance);
export const HELVETICA_BOLD_TOP=Object.freeze(WIDTHS.faces.HELVETICA_BOLD.top);
export const HELVETICA_BOLD_BOTTOM=Object.freeze(WIDTHS.faces.HELVETICA_BOLD.bottom);
