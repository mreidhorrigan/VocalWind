/*
Zwikker and Kosten's boundary-layer losses in a duct, as OpenWInD takes them in time (`viscous_layer`, `thermal_layer`): its
diffusive representation, a_0 + sum_i a_i w / (1 + w b_i) in the frequency w scaled by the duct's radius squared over
the air's viscosity (the flow's term) or its thermal diffusivity (the pressure's), a_0 Poiseuille's 8. OpenWInD's
DIFF_REPR_COEFS_8 (openwind/continuous/thermoviscous_models.py, its default); Thibault & Chabassier 2021,
"Dissipative time-domain one-dimensional model for viscothermal acoustic propagation in wind instruments", JASA
150(2) 1165-1175, doi:10.1121/10.0005537. */
pub(crate) const DIFFUSIVE_A0: f64 = 8.0;
pub(crate) const DIFFUSIVE_A: [f64; DIFFUSIVE_N] = [
    8.063381e-02,
    1.864109e-01,
    3.520992e-02,
    1.533509e-02,
    6.695831e-03,
    2.932507e-03,
    1.328246e-03,
    9.403661e-04,
];
pub(crate) const DIFFUSIVE_B: [f64; DIFFUSIVE_N] = [
    5.883906e-03,
    3.168418e-02,
    1.112007e-03,
    2.116664e-04,
    4.045027e-05,
    7.735956e-06,
    1.444918e-06,
    1.483825e-07,
];
pub(crate) const DIFFUSIVE_N: usize = 8;
