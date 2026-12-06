// The parabola through three equally spaced samples, its vertex: quadratic interpolation of a spectral peak (J. O. Smith
// III, Spectral Audio Signal Processing, W3K Publishing, 2011, "Quadratic Interpolation of Spectral Peaks"): the peak's
// offset from the middle sample, in samples (within a half either way at a local maximum), its height there, and its
// curvature (the second difference: negative at a maximum). Its coefficients the definition's (parabola.json). `left`, `middle`, `right`: the three samples, the middle the largest.
import TABLES from './parabola.json' with {type:'json'};

export function parabolicPeak(left,middle,right){
  const curvature=left-(middle+middle)+right,offset=TABLES.OFFSET*(left-right)/curvature;
  return {offset,height:middle-TABLES.HEIGHT*(left-right)*offset,curvature};
}
