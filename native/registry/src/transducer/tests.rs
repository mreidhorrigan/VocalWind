use super::*;
use std::f64::consts::TAU;

#[test]
fn reflection_transmission_and_power() {
    for z in [1., 2., 100.] {
        let mut branch = [Branch::new(2.).unwrap()];
        branch[0].incident(1.);
        let p = scatter(&mut branch, Drive::new(0., z)).unwrap();
        assert!((p.effort - 1. - (z - 2.) / (z + 2.)).abs() < 1e-14);
        assert!(p.power() <= 0.);
        let wave = branch[0].port().waves(2.).unwrap();
        assert!((wave[1] - 1.).abs() < 1e-14);
        let mut lines = [Branch::new(2.).unwrap(), Branch::new(z).unwrap()];
        lines[0].incident(1.);
        scatter(&mut lines, None).unwrap();
        assert!((lines[1].port().effort - 2. * z / (2. + z)).abs() < 1e-14);
        for command in [-1., 0., 1.] {
            lines[1].incident(-0.5);
            let drive = Drive::new(command, 3.).unwrap();
            let port = scatter(&mut lines, Some(drive)).unwrap();
            let power = lines
                .iter()
                .map(|b| b.outgoing * b.outgoing - b.incoming * b.incoming)
                .sum::<f64>();
            assert!((power - port.power()).abs() < 1e-14);
            assert!(drive.work(port, 1.).residual().abs() < 1e-14);
        }
    }
    assert!(Drive::new(1., 0.).is_none());
    assert!(Drive::new(f64::NAN, 1.).is_none());
}

fn motor() -> Motor {
    Motor {
        ohms: 6.,
        henry: 0.001,
        newtons_per_amp: 4.,
        kg: 0.01,
        damping: 1.,
        stiffness: 800.,
        area: 0.01,
        rear_compliance: None,
    }
}

fn limits() -> Limits {
    Limits {
        volts: 8.,
        amps: 2.,
        newtons: 10.,
        travel: None,
        heat: 10.,
        cooling: 2.,
    }
}

#[test]
fn midpoint_impedance_converges_to_the_analytic_motor() {
    let frequency = 500.;
    let m = motor();
    let z = 1e4;
    let expected = |w: f64| {
        let r = m.damping + z * m.area * m.area;
        let x = w * m.kg - m.stiffness / w;
        let reflected = m.newtons_per_amp.powi(2) / (r * r + x * x);
        (m.ohms + r * reflected)
            .hypot(w * m.henry - x * reflected)
            .recip()
    };
    let mut error = f64::INFINITY;
    for n in [48, 96, 192] {
        let rate = n as f64 * frequency;
        let mut speaker = Speaker::new(rate, m, limits(), None).unwrap();
        let mut power = 0.;
        for j in 0..n * 300 {
            let s = speaker
                .step(
                    (TAU * j as f64 / n as f64).sin(),
                    Load {
                        free: 0.,
                        resistance: z,
                    },
                    Load::default(),
                )
                .unwrap();
            if j >= n * 299 {
                power += s.electrical.flow.powi(2);
            }
            assert_eq!(s.front.flow, -s.rear.flow);
        }
        let actual = (2. * power / n as f64).sqrt();
        assert!(
            (actual - expected(2. * rate * (TAU * frequency / (2. * rate)).tan())).abs() < 1e-12
        );
        let next = (actual - expected(TAU * frequency)).abs();
        assert!(next < error / 3.);
        error = next;
        assert!(speaker.audit.residual.abs() < 1e-12 * speaker.audit.throughput);
    }
}

#[test]
fn sealed_rear_travel_heat_current_and_exhaustion() {
    let motor = Motor {
        rear_compliance: Some(1e-7),
        ..motor()
    };
    let limits = Limits {
        travel: Some(0.0001),
        amps: 0.2,
        newtons: 0.5,
        heat: 0.0001,
        ..limits()
    };
    let mut s = Speaker::new(48000., motor, limits, Some(0.001)).unwrap();
    let mut draw = 0.;
    let mut volume = 0.;
    for _ in 0..12000 {
        let r = s.step(1e30, Load::default(), Load::default()).unwrap();
        volume += r.front.flow / 48000.;
        draw += r.work.actuator.max(0.);
        assert!(s.excursion().abs() < limits.travel.unwrap());
        assert!(s.heat() <= limits.heat * (1. + 1e-12));
        assert!(s.current().abs() * motor.newtons_per_amp <= limits.newtons * (1. + 1e-12));
        assert!(s.tank().unwrap() >= 0.);
        assert!((volume - motor.area * s.excursion()).abs() < 1e-16);
    }
    assert!((draw - 0.001).abs() < 1e-12);
    assert!(
        s.audit.residual.abs() < 1e-11 * s.audit.throughput,
        "{:?}",
        s.audit
    );
    let before = s.energy();
    assert!(s.step(f64::NAN, Load::default(), Load::default()).is_none());
    assert_eq!(before, s.energy());
    assert_eq!(s.audit.faults, 1);
}

#[test]
fn measured_sites_mix_feedback_and_reset() {
    let a = Site::lumped("bell", Observable::Pressure);
    let b = Site::lumped("mouth", Observable::Pressure);
    let probes = [ProbeSpec {
        taps: &[
            Tap {
                site: a,
                weight: 1.,
            },
            Tap {
                site: b,
                weight: -1.,
            },
        ],
        gain: 2.,
        mix: 0.5,
        high_pass_hz: None,
        low_pass_hz: None,
    }];
    let devices = [ActuatorSpec {
        site: b,
        gain: 1.,
        limit: 4.,
        resistance: 1e6,
    }];
    let graph = |delay| {
        Graph::compile(
            48000.,
            &[a, b],
            &probes,
            &devices,
            &[Send {
                probe: 0,
                actuator: 0,
                delay,
                gain: -0.5,
            }],
        )
    };
    assert!(graph(0).is_err());
    let mut g = graph(2).unwrap();
    for (i, want) in [0., 0., -1., 0.].into_iter().enumerate() {
        assert_eq!(g.drive(&[])[0].command(), want);
        let signal = if i == 0 { 1. } else { 0. };
        assert_eq!(g.observe(&[1. + signal, 1.]).unwrap(), signal);
        assert_eq!(g.raw(), &[signal]);
    }
    g.probe_gain(0, 0., 2);
    g.observe(&[2., 1.]).unwrap();
    assert_eq!(g.buses(), &[1.]);
    g.reset();
    assert_eq!(g.drive(&[f64::NAN])[0].command(), 0.);
    assert_eq!(g.faults(), 1);
    assert_eq!(g.drive(&[f64::MAX])[0].command(), 4.);
    let stale = Site { revision: 2, ..a };
    assert!(Graph::compile(48000., &[stale, b], &probes, &devices, &[]).is_err());
}

#[test]
fn collocation_and_propagation() {
    let mut bank = Modal::new(
        48000.,
        &[Mode {
            mass: 0.01,
            damping: 0.,
            stiffness: 500.,
            shape: [1., -0.5],
        }],
    )
    .unwrap();
    let mut audit = Audit::default();
    for n in 0..4000 {
        let s = bank.step([if n == 0 { 1. } else { 0. }, 0.]).unwrap();
        audit.record(s.work);
        assert_eq!(s.acceleration[0], -2. * s.acceleration[1]);
    }
    assert!(audit.residual.abs() < 1e-10 * audit.throughput);
    let mut field = Radiation::new(48000., 1.2, 343., &[0.1, 0.1]).unwrap();
    for _ in 0..64 {
        assert_eq!(field.pressure(&[1., -1.]), Some(0.));
    }
    let mut delay = Delay::new(1.25).unwrap();
    assert_eq!([1., 0., 0.].map(|x| delay.sample(x)), [0., 0.75, 0.25]);
}

#[test]
fn exhaustion_regeneration_and_faults_cannot_refill_a_powered_loop() {
    let limits = Limits {
        travel: Some(0.003),
        ..limits()
    };
    let new = |gain| PoweredLoop::new(48000., motor(), limits, 1e-4, 0., 1, gain).unwrap();
    let mut electronics = new(0.);
    let mut loss = 0.;
    let mut work = 0.;
    for n in 0..2048 {
        electronics.voltage(if n < 2 { 6. } else { -6. });
        let r = electronics.step(0., Load::default()).unwrap();
        work += r.work.delivered;
        loss += r.work.losses;
        let supply = electronics.supply();
        let e = electronics.state().energy();
        assert!((supply.drawn + electronics.state().tank().unwrap() - 1e-4).abs() < 1e-15);
        assert!((supply.drawn - supply.braking - work - loss - e).abs() < 1e-14);
    }
    assert!(electronics.supply().braking > 0.);
    assert!(electronics.state().tank().unwrap() < 1e-12);
    let before = electronics.state().energy();
    assert!(electronics.step(f64::NAN, Load::default()).is_none());
    assert!(electronics.tripped());
    assert_eq!(before, electronics.state().energy());
    electronics.reset();
    assert_eq!(electronics.supply().discarded, before);
    assert_eq!(electronics.state().energy(), 0.);
    assert!(electronics.state().tank().unwrap() < 1e-12);
    let mut huge = new(f64::MAX);
    assert!(huge.step(2., Load::default()).is_none());
    assert!(huge.tripped());
    assert_eq!(huge.state().energy(), 0.);
    assert_eq!(huge.state().audit.faults, 1);
    let mut gain = Gain::new(f64::MAX);
    assert!(gain.ramp(-f64::MAX, 2));
    assert_eq!(gain.advance(), 0.);
    assert_eq!(gain.advance(), -f64::MAX);
}

#[test]
fn staggered_spatial_weights_are_adjoint_for_nonuniform_mass_and_a_dipole() {
    let rate = 48000.;
    let mass = [0.01, 0.3, 0.005, 0.07];
    let energy = |v: [f64; 4]| {
        v.iter()
            .zip(mass)
            .map(|(x, m)| 0.5 * m * x * x)
            .sum::<f64>()
    };
    for mix in [0., 0.2, 0.5, 1.] {
        let site = Stencil::new(rate, &mass, [0, 2, 3], [1. - mix, mix, -1.]).unwrap();
        let mut v = [0.2, 0.1, -0.3, 0.01];
        for force in [1., 0., -3.] {
            let old = v;
            let port = site
                .exchange(&mut v, Drive::new(force, 2.).unwrap())
                .unwrap();
            assert_eq!(v[1], old[1]);
            assert!(
                (site.read(&old).unwrap() + site.read(&v).unwrap() - 2. * port.flow).abs() < 1e-15
            );
            assert!((energy(v) - energy(old) - port.power() / rate).abs() < 1e-17);
            if force == 0. {
                assert!(energy(v) <= energy(old));
            }
        }
        assert!(site
            .exchange(&mut v[..2], Drive::new(0., 1.).unwrap())
            .is_none());
    }
    assert!(Stencil::new(rate, &mass, [0, 0], [1., -1.]).is_none());
}
