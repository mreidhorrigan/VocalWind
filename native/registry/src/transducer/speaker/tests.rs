use super::*;

#[test]
fn transducer_newton_agrees_with_bracketing_through_limiting_and_travel() {
    let motor = Motor {
        ohms: 6.,
        henry: 0.001,
        newtons_per_amp: 4.,
        kg: 0.01,
        damping: 1.,
        stiffness: 800.,
        area: 0.01,
        rear_compliance: Some(1e-6),
    };
    let limits = Limits {
        volts: 12.,
        amps: 0.4,
        newtons: 1.,
        travel: Some(0.0003),
        heat: 0.0008,
        cooling: 2.,
    };
    for rate in [8000., 48000., 96000.] {
        for tank in [None, Some(1e-4), Some(0.)] {
            let mut speaker = Speaker::new(rate, motor, limits, tank).unwrap();
            let mut excursion: f64 = 0.;
            for t in 0..12000 {
                let a = t as f64 * 91. / rate;
                let front = Load {
                    free: 1000. * a.sin(),
                    resistance: 1e5,
                };
                let request = 23. * (5. * a).cos();
                let mut reference = speaker.clone();
                let slow = reference
                    .integrate::<false>(request, front, Load::default())
                    .unwrap();
                let fast = speaker.step(request, front, Load::default()).unwrap();
                for (x, y) in [
                    (fast.front.effort, slow.front.effort),
                    (fast.electrical.flow, slow.electrical.flow),
                    (speaker.velocity(), reference.velocity()),
                    (speaker.energy(), reference.energy()),
                    (speaker.heat(), reference.heat()),
                    (speaker.tank().unwrap_or(0.), reference.tank().unwrap_or(0.)),
                ] {
                    assert!((x - y).abs() < 1e-10 * (1. + x.abs()), "{x} vs {y} at {t}");
                }
                excursion = excursion.max(speaker.excursion().abs());
            }
            assert!(excursion > 0.8 * limits.travel.unwrap() && excursion < limits.travel.unwrap());
            assert_eq!(speaker.audit.faults, 0);
            if let Some(e) = speaker.tank() {
                assert!(e < 1e-12);
            }
        }
    }
}
