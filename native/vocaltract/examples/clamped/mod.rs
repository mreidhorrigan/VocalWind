//! First three resonances of a shape limited to a given tract.
use musebots_registry::arithmetic::TRIPLE;
use musebots_vocaltract::carry::resonances;
use musebots_vocaltract::measures::FORMANT_TO_HZ;
use musebots_vocaltract::v24::tract::{VocalTract, NUM_PARAMS};

pub fn formants(tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]) -> Vec<f64> {
    let mut v = *shape;
    for (k, x) in v.iter_mut().enumerate() {
        *x = x.clamp(tract.param[k].min, tract.param[k].max);
    }
    tract.calculate(&v);
    resonances(&tract.tube(), FORMANT_TO_HZ).into_iter().take(TRIPLE).collect()
}
