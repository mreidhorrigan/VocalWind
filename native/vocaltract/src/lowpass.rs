use std::f64::consts::PI;

/**
createSecondOrderLowpass's coefficients (a0, a1, a2, b1, b2), without a filter's buffers: the noise sources make one
every sample. */
#[inline]
pub fn second_order_lowpass(ratio: f64, q: f64) -> (f64, f64, f64, f64, f64) {
    let k = (PI * ratio).tan();
    let q = if q == 0.0 { 0.000001 } else { q };
    let denominator = k * k + k / q + 1.0;
    let b1 = -2.0 * (k * k - 1.0) / denominator;
    let b2 = -(k * k - k / q + 1.0) / denominator;
    let a0 = k * k / denominator;
    (a0, 2.0 * a0, a0, b1, b2)
}
