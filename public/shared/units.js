// Units: definitions, not choices -- written once here and imported wherever a quantity is changed from one unit to
// another, never defined again in a file of its own (research/RESEARCH_BACKLOG.md, "To build" P1: the per-file copies,
// MS_PER_SECOND's among them, brought here; research/REGISTRY_PLAN.md step 5). Browser-safe, and it imports nothing, so
// that a package that must stand alone (VocalWind's public copy: scripts/lib/vocalwind-files.mjs) can carry it.
export const MM_PER_M=1000,CM_PER_M=100;
export const MS_PER_SECOND=1000;
export const PERCENT=100;
// (Decibels: of power, ten to a bel; of amplitude, twenty to a tenfold, 20 log10 of a ratio of amplitudes.)
export const DB_PER_BEL=10;
export const DB_AMPLITUDE=20;
// (A level in decibels and the ratio it stands for: of amplitude, 10^(dB/20) and 20 log10; of power, 10^(dB/10) and
// 10 log10 -- each the one operation, in the one order, wherever it is done; a bel's logarithm is to base ten, a
// decade's.)
// (A decade: the ratio of ten, a log axis's step and the base of a power of ten.)
export const DECADE=10;
// (A doubling: the ratio a rise 'per doubling' counts by -- a count's, a length's, a power's; the binary logarithm's
// base.)
export const DOUBLING=2;
const BEL_BASE=DECADE;
export const amplitudeOfDb=db=>BEL_BASE**(db/DB_AMPLITUDE);
export const powerOfDb=db=>BEL_BASE**(db/DB_PER_BEL);
export const dbOfAmplitude=ratio=>DB_AMPLITUDE*Math.log10(ratio);
export const dbOfPower=ratio=>DB_PER_BEL*Math.log10(ratio);
// (A share, 0 to 1, as a signed share, -1 to 1, and back: a bipolar control's or a pan's, a noise's sample drawn from a
// uniform draw -- each the one operation wherever it is done; a signed share spans two.)
const SIGNED_SPAN=2;
export const signedOfShare=share=>share*SIGNED_SPAN-1;
export const shareOfSigned=signed=>(1+signed)/SIGNED_SPAN;
// (The equal-tempered octave's semitones and a semitone's cents: pitch's units, public/shared/pitch-course.js re-exporting
// them beside its reference, A4.)
export const SEMITONES_PER_OCTAVE=12;
export const CENTS_PER_SEMITONE=100;
export const CENTS_PER_OCTAVE=SEMITONES_PER_OCTAVE*CENTS_PER_SEMITONE;
// (The octave's frequency ratio, the base of its binary logarithm: registry/physics/units.json octaves, ISO 80000-8.)
export const OCTAVE_RATIO=2;
// (MIDI's number for A4, the key its standard tuning frequency is given at: a format's definition; the frequency is the
// registry's, a4.)
export const MIDI_A4=69;
// (MIDI's number for middle C, and its octave in scientific pitch notation, C4: where a staff's steps and a spelled
// pitch's octaves are counted from.)
export const MIDI_MIDDLE_C=60,MIDDLE_C_OCTAVE=4;
// (An octave's letters, C to B: a staff's steps and a spelled pitch's letter.)
export const LETTERS_PER_OCTAVE=7;
// (A kilopascal in deci-pascals, the voice's CGS pressures' unit.)
export const DPA_PER_KPA=1e4;
// (A centimetre of water, conventional, in deci-pascals: 98.0665 Pa, NIST SP 811 (2008), B.8.)
export const DPA_PER_CM_H2O=980.665;
export const SECONDS_PER_MINUTE=60,SECONDS_PER_HOUR=3600,SECONDS_PER_DAY=86400;
// (A full turn in degrees: an angle's, a hue's.)
export const DEGREES_PER_TURN=360;
// (A full turn's radians, as so many pi: an angular frequency's 2 pi f.)
export const PI_PER_TURN=2;
// (A radian's degrees: a turn's 360 over its 2 pi radians.)
export const DEGREES_PER_RADIAN=DEGREES_PER_TURN/(2*Math.PI);
// (A cubic metre's litres.)
export const LITRES_PER_CUBIC_METRE=1000;
// (A second's nanoseconds.)
export const NS_PER_SECOND=1e9;
// (A millisecond's nanoseconds.)
export const NS_PER_MS=NS_PER_SECOND/MS_PER_SECOND;
// (A kilopascal's pascals.)
export const PA_PER_KPA=1000;
// (The international inch's millimetres, and the desktop publishing point's share of an inch: type's and a staff's sizes.)
export const MM_PER_INCH=25.4,POINTS_PER_INCH=72;
// (A whole note's quarters: a meter's denominator divides a whole note, and a tempo is mostly in quarters.)
export const QUARTERS_PER_WHOLE=4;
// (Stereo's channels: a mix's two, left and right.)
export const STEREO_CHANNELS=2;
// (Web Audio's render quantum, in frames: the block a graph renders at once, W3C Web Audio API 1.0, "render quantum".)
export const RENDER_QUANTUM=128;
// (The largest unsigned byte: an 8-bit sample's, a byte-scaled spectrum's full scale.)
export const UINT8_MAX=0xff;
// (The largest unsigned 32-bit integer: a 32-bit word's range -- a seed's, a random state's -- and MIDI 2.0's full scale.)
export const UINT32_MAX=0xffffffff;
// (The largest signed 32-bit integer: a seed drawn below it stays a positive int32; an event's voice and generation.)
export const INT32_MAX=0x7fffffff;
// (The largest finite 32-bit float: an audio parameter's range where it has none of its own, the Web Audio API's
// most-positive-single-float.)
export const FLOAT32_MAX=3.4028234663852886e38;
// (A mebibyte's bytes, 2^20: IEC 80000-13.)
export const BYTES_PER_MIB=1048576;
// (A kibibyte's bytes, 2^10: IEC 80000-13.)
export const BYTES_PER_KIB=1024;
// (SI's kilo and mega, 10^3 and 10^6, for what is shown in kB, MB and kHz: registry/physics/units.json's prefixes k and M.)
export const KILO=1000,MEGA=1e6;
// (A ratio's parts a million, as a clock's drift is counted: ppm, 10^-6 -- NIST SP 811, 7.10.3.)
export const PPM_PER_ONE=1e6;
// (A text's UTF-8 bytes at most for each of its UTF-16 units: three -- a surrogate pair, two units, takes four: RFC 3629,
// section 3. A buffer a text is encoded into straight (TextEncoder's encodeInto) is sized so.)
export const UTF8_BYTES_PER_UNIT_MOST=3;
