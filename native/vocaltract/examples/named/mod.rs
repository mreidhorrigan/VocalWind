//! First four resonances and length in cm of a named vowel.
use musebots_registry::arithmetic::QUADRUPLE;
use musebots_vocaltract::carry::resonances;
use musebots_vocaltract::measures::FORMANT_TO_HZ;
use musebots_vocaltract::v24::tract::VocalTract;

pub fn formants(tract: &mut VocalTract, name: &str) -> Option<(Vec<f64>, f64)> {
    let shape = tract.shape(name)?;
    tract.calculate(&shape);
    let tube = tract.tube();
    Some((resonances(&tube, FORMANT_TO_HZ).into_iter().take(QUADRUPLE).collect(), tube.length_cm.iter().sum()))
}
