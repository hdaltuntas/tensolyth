//! Laboratory tests on single points of ground against the parameters that they define.

use tensolyth_core::{PlasticFlag, Strain4, Stress4};
use tensolyth_fem::{build_material, ConstitutiveModel};
use tensolyth_model::{
    ConstitutiveParams, JointSet, MaterialSpec, Residual, ResidualStrength, SmallStrain,
};

/// A specimen with its axis along y.
struct Specimen {
    law: Box<dyn ConstitutiveModel>,
    sig: Stress4,
    q: Vec<f64>,
    eps: Strain4,
    flag: PlasticFlag,
}

impl Specimen {
    fn new(spec: &MaterialSpec, sig: Stress4) -> Self {
        let law = build_material(spec, 1e-6).unwrap();
        let q = law.initial_internal(&sig);
        Self { law, sig, q, eps: [0.0; 4], flag: PlasticFlag::Elastic }
    }

    fn strain(&mut self, deps: Strain4, days: f64) {
        let out = self.law.integrate_over(&self.sig, &deps, &self.q, days).unwrap();
        (self.sig, self.q, self.flag) = (out.sig, out.q, out.flag);
        for k in 0..4 {
            self.eps[k] += deps[k];
        }
    }

    /// Change the strains `free` until their stresses are `target`.
    fn hold(&mut self, mut deps: Strain4, free: &[usize], target: &Stress4, days: f64) {
        for _ in 0..200 {
            let out = self.law.integrate_over(&self.sig, &deps, &self.q, days).unwrap();
            let miss: Vec<f64> = free.iter().map(|&i| target[i] - out.sig[i]).collect();
            if miss.iter().all(|m| m.abs() < 1e-7 * (1.0 + target[1].abs())) {
                return self.strain(deps, days);
            }
            // Gauss elimination on the part of the tangent that is free.
            let n = free.len();
            let mut a: Vec<Vec<f64>> = (0..n)
                .map(|r| {
                    let mut row: Vec<f64> = free.iter().map(|&j| out.dep[free[r]][j]).collect();
                    row.push(miss[r]);
                    row
                })
                .collect();
            for p in 0..n {
                for r in 0..n {
                    if r != p {
                        let f = a[r][p] / a[p][p];
                        for c in p..=n {
                            a[r][c] -= f * a[p][c];
                        }
                    }
                }
            }
            for p in 0..n {
                deps[free[p]] += a[p][n] / a[p][p];
            }
        }
        panic!("the test did not reach {target:?} from {:?}", self.sig);
    }

    /// Shorten the axis by `strain` in `steps` under a constant cell pressure.
    fn triaxial(&mut self, strain: f64, steps: usize) {
        let (cell, step) = (self.sig[0], strain / steps as f64);
        for _ in 0..steps {
            let deps = |side: f64| [side, -step, side, 0.0];
            let d = self.law.elastic_tangent(&self.sig, &self.q);
            let elastic = deps(d[0][1] / (d[0][0] + d[0][2]) * step);
            let out = self.law.integrate(&self.sig, &elastic, &self.q).unwrap();
            if out.flag == PlasticFlag::Elastic && (out.sig[0] - cell).abs() < 1e-9 * cell.abs() {
                self.strain(elastic, 0.0);
                continue;
            }
            // Rock that falls to its residual strength has no slope to follow, so halve the range.
            let (mut lo, mut hi) = (-20.0 * step.abs(), 20.0 * step.abs());
            for _ in 0..70 {
                let side = 0.5 * (lo + hi);
                // Without a tension cutoff, far too much tension finds no return.
                let out = self.law.integrate(&self.sig, &deps(side), &self.q);
                if out.map_or(true, |out| out.sig[0] > cell) {
                    hi = side;
                } else {
                    lo = side;
                }
            }
            self.strain(deps(0.5 * (lo + hi)), 0.0);
        }
    }

    /// Load the axis to `load` without sideways strain.
    fn oedometer(&mut self, load: f64, steps: usize, days: f64) {
        let from = self.sig[1];
        for i in 1..=steps {
            let to = from + (-load - from) * i as f64 / steps as f64;
            self.hold([0.0; 4], &[1], &[0.0, to, 0.0, 0.0], days / steps as f64);
        }
    }

    fn deviator(&self) -> f64 {
        self.sig[0] - self.sig[1]
    }
}

fn close(value: f64, target: f64, share: f64, what: &str) {
    assert!((value / target - 1.0).abs() < share, "{what}: {value:.5e} instead of {target:.5e}");
}

fn sand() -> MaterialSpec {
    MaterialSpec::elastic("sand", 1.0, 0.2, 0.0).with_params(ConstitutiveParams::HardeningSoil {
        e50: 30_000.0,
        eoed: 30_000.0,
        eur: 90_000.0,
        nu_ur: 0.2,
        m: 0.55,
        p_ref: 100.0,
        c: 1.0,
        phi: 34.0,
        psi: 4.0,
        rf: 0.9,
        k0_nc: None,
        ocr: 1.0,
        sig_t: 0.0,
        small_strain: None,
    })
}

fn triaxial_strength(c: f64, phi: f64, cell: f64) -> f64 {
    let (s, k) = phi.to_radians().sin_cos();
    2.0 * (c * k + cell * s) / (1.0 - s)
}

/// Law of `sand` with other values.
fn change(spec: &MaterialSpec, act: impl Fn(&mut ConstitutiveParams)) -> MaterialSpec {
    let mut params = spec.params.clone();
    act(&mut params);
    spec.clone().with_params(params)
}

#[test]
fn hardening_soil_follows_the_triaxial_hyperbola() {
    for cell in [50.0, 100.0, 400.0] {
        let qf = triaxial_strength(1.0, 34.0, cell);
        let (s, k) = 34.0_f64.to_radians().sin_cos();
        let ratio = ((k + cell * s) / (k + 100.0 * s)).powf(0.55);
        let mut test = Specimen::new(&sand(), [-cell, -cell, -cell, 0.0]);
        // Not sheared before, and so dense that the cap stays away.
        (test.q[1], test.q[2]) = (0.0, 1e5);
        while test.deviator() < 0.5 * qf {
            test.triaxial(2e-5, 1);
        }
        close(test.deviator() / -test.eps[1], 30_000.0 * ratio, 0.02, "E50");
        let at = (test.deviator(), test.eps[1]);
        test.triaxial(-2e-4, 5);
        let eur = (at.0 - test.deviator()) / (test.eps[1] - at.1);
        close(eur, 90_000.0 * ratio, 0.01, "Eur");
        test.triaxial(0.15, 300);
        close(test.deviator(), qf, 1e-6, "strength");
        assert_eq!(test.flag, PlasticFlag::Shear);
        // Dilation at failure.
        let before = test.eps;
        test.triaxial(0.01, 10);
        let [x, y, z, _] = [0, 1, 2, 3].map(|k| test.eps[k] - before[k]);
        let sin_psi = 4.0_f64.to_radians().sin();
        close(-(x + y + z) / y, 2.0 * sin_psi / (1.0 - sin_psi), 0.01, "dilation");
    }
}

#[test]
fn hardening_soil_follows_the_oedometer() {
    let k0 = 1.0 - 34.0_f64.to_radians().sin();
    for steps in [20, 200] {
        let mut test = Specimen::new(&sand(), [-20.0 * k0, -20.0, -20.0 * k0, 0.0]);
        test.oedometer(95.0, steps, 0.0);
        let before = test.eps[1];
        test.oedometer(105.0, 4, 0.0);
        close(10.0 / (before - test.eps[1]), 30_000.0, 0.03, "Eoed");
        close(test.sig[0] / test.sig[1], k0, 0.03, "K0nc");
        // Unloading is elastic.
        let before = test.eps[1];
        test.oedometer(100.0, 1, 0.0);
        let (s, k) = 34.0_f64.to_radians().sin_cos();
        let ratio = ((k + 105.0 * k0 * s) / (k + 100.0 * s)).powf(0.55);
        close(5.0 / (test.eps[1] - before), 90_000.0 / 0.9 * ratio, 0.03, "unloading");
    }
}

#[test]
fn small_strains_meet_a_stiffer_soil() {
    let (g0, gamma_07) = (120_000.0, 1.5e-4);
    let soil = change(&sand(), |p| {
        if let ConstitutiveParams::HardeningSoil { small_strain, ocr, .. } = p {
            *small_strain = Some(SmallStrain { g0, gamma_07 });
            *ocr = 20.0;
        }
    });
    let shear = |test: &mut Specimen, gamma: f64, steps: usize| {
        let before = test.sig[3];
        for _ in 0..steps {
            test.strain([0.0, 0.0, 0.0, gamma / steps as f64], 0.0);
        }
        (test.sig[3] - before) / gamma
    };
    let at = [-100.0, -100.0, -100.0, 0.0];
    close(shear(&mut Specimen::new(&soil, at), 1e-7, 1), g0, 0.01, "G0");
    let mut test = Specimen::new(&soil, at);
    close(shear(&mut test, gamma_07, 20), 0.722 * g0, 0.05, "G at gamma_07");
    // Turning back starts the curve again.
    let (s, k) = 34.0_f64.to_radians().sin_cos();
    let ratio = |tau: f64| ((k + (100.0 - tau) * s) / (k + 100.0 * s)).powf(0.55);
    let now = ratio(test.sig[3]);
    close(shear(&mut test, -1e-7, 1), g0 * now, 0.01, "G0 after a turn");
    let mut test = Specimen::new(&soil, at);
    shear(&mut test, 1e-3, 100);
    let slope = shear(&mut test, 1e-6, 1);
    close(slope, 90_000.0 / 2.4 * ratio(test.sig[3]), 0.03, "Gur at large strain");
}

fn soft(mu_star: Option<f64>) -> MaterialSpec {
    let soil = MaterialSpec::soft_soil("clay", 0.1, 0.02, 2.0, 25.0, 0.0);
    change(&soil, |p| {
        if let ConstitutiveParams::SoftSoil { mu_star: mu, .. } = p {
            *mu = mu_star;
        }
    })
}

#[test]
fn soft_soil_follows_its_two_lines() {
    let k0 = 1.0 - 25.0_f64.to_radians().sin();
    let mut test = Specimen::new(&soft(None), [-50.0 * k0, -50.0, -50.0 * k0, 0.0]);
    test.oedometer(200.0, 100, 0.0);
    let (volume, sig) = (test.eps[1], test.sig);
    test.oedometer(800.0, 100, 0.0);
    let mean = |s: &Stress4| -(s[0] + s[1] + s[2]) / 3.0 + 2.0 / 25.0_f64.to_radians().tan();
    let log = (mean(&test.sig) / mean(&sig)).ln();
    close((volume - test.eps[1]) / log, 0.1, 0.02, "lambda*");
    close(test.sig[0] / test.sig[1], k0, 0.03, "K0nc");
    let (volume, sig) = (test.eps[1], test.sig);
    test.oedometer(500.0, 20, 0.0);
    let log = (mean(&sig) / mean(&test.sig)).ln();
    close((test.eps[1] - volume) / log, 0.02, 0.01, "kappa*");
}

/// Steps in any direction, from tiny ones to those of a trial that goes far wrong.
#[test]
fn soils_take_any_step() {
    let small = change(&sand(), |p| {
        if let ConstitutiveParams::HardeningSoil { small_strain, .. } = p {
            *small_strain = Some(SmallStrain { g0: 120_000.0, gamma_07: 1.5e-4 });
        }
    });
    let loose = change(&sand(), |p| {
        if let ConstitutiveParams::HardeningSoil { c, phi, psi, .. } = p {
            (*c, *phi, *psi) = (0.0, 28.0, 0.0);
        }
    });
    let stiff = change(&sand(), |p| {
        if let ConstitutiveParams::HardeningSoil { c, phi, psi, sig_t, .. } = p {
            (*c, *phi, *psi, *sig_t) = (15.0, 20.0, 0.0, 5.0);
        }
    });
    let mut seed = 7_u32;
    let mut random = || {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        f64::from(seed >> 8) / f64::from(1 << 24) * 2.0 - 1.0
    };
    for spec in [sand(), small, loose, stiff, soft(None), soft(Some(0.004))] {
        for i in 0..400 {
            let at = if i % 2 == 0 { [-60.0, -100.0, -60.0, 0.0] } else { [0.0; 4] };
            let mut test = Specimen::new(&spec, at);
            for _ in 0..20 {
                let size = 10.0_f64.powf(-4.0 + 2.0 * random());
                let deps = [random() * size, random() * size, 0.0, random() * size];
                test.strain(deps, 1.0);
                assert!(test.sig.iter().chain(&test.q).all(|v| v.is_finite()));
            }
        }
    }
}

/// Steps in which the cap and the tension cutoff pushed the stress to and fro without end.
#[test]
fn hardening_soil_tears_with_its_cap_yielding() {
    let soil = change(&sand(), |p| {
        if let ConstitutiveParams::HardeningSoil { c, phi, psi, sig_t, .. } = p {
            (*c, *phi, *psi, *sig_t) = (15.0, 20.0, 0.0, 5.0);
        }
    });
    let steps = [
        (
            [4.719295478042957, 4.4598272869659095, 3.944571276994486, -0.114698980512619],
            [0.0005508012622789173, 2.2786136064492828e-5, 1.000000000000012],
            [-0.0030268690148457966, 0.003996544031957285, 0.0, -0.0022826595790805876],
        ),
        (
            [4.445578152684785, 3.4914483435051653, 3.233311071704854, -0.2399218276088739],
            [0.0016912283043440876, 4.1004347408180886e-5, 1.6610261755448361],
            [0.000847158549722901, -0.0005140246116218559, 0.0, 0.0032216302130747766],
        ),
        (
            [0.4870598565084232, 0.4599862715563805, 0.3213769395043896, -0.15154272824745277],
            [4.4082721078731965e-6, 8.675593797505202e-6, 1.0],
            [0.006676545120814082, -0.005272461318450974, 0.0, 0.005249793564505053],
        ),
    ];
    let law = build_material(&soil, 1e-6).unwrap();
    for (sig, q, deps) in steps {
        let out = law.integrate(&sig, &deps, &q).unwrap();
        let [x, y, z, t] = out.sig;
        let most = z.max(0.5 * (x + y) + (0.5 * (x - y)).hypot(t));
        assert!((most - 5.0).abs() < 1e-4, "{:?}", out.sig);
        assert_eq!(out.flag, PlasticFlag::Tension);
    }
}

#[test]
fn soft_soil_keeps_its_strength() {
    for mu in [None, Some(0.004)] {
        let mut test = Specimen::new(&soft(mu), [-100.0, -100.0, -100.0, 0.0]);
        test.triaxial(0.6, 600);
        close(test.deviator(), triaxial_strength(2.0, 25.0, 100.0), 1e-4, "strength");
    }
}

#[test]
fn clay_creeps_with_the_logarithm_of_time() {
    let mu = 0.004;
    let k0 = 1.0 - 25.0_f64.to_radians().sin();
    let mut test = Specimen::new(&soft(Some(mu)), [-50.0 * k0, -50.0, -50.0 * k0, 0.0]);
    test.oedometer(200.0, 100, 1.0);
    let held = test.sig;
    let mut last = 0.0;
    let mut at = Vec::new();
    for i in 1..=80 {
        let time = 10.0_f64.powf(f64::from(i) / 20.0);
        test.hold([0.0; 4], &[1], &held, time - last);
        last = time;
        if i % 20 == 0 {
            at.push(test.eps[1]);
        }
    }
    for pair in at.windows(2).skip(1) {
        close(pair[0] - pair[1], mu * 10.0_f64.ln(), 0.05, "creep in ten times the time");
    }
    // Loading over a day follows the line of first loading.
    let fast = |spec: &MaterialSpec, days: f64| {
        let mut test = Specimen::new(spec, [-50.0 * k0, -50.0, -50.0 * k0, 0.0]);
        test.oedometer(400.0, 100, days);
        -test.eps[1]
    };
    let (day, line, none) =
        (fast(&soft(Some(mu)), 1.0), fast(&soft(None), 0.0), fast(&soft(Some(mu)), 0.0));
    close(day, line, 0.1, "one day");
    assert!(none < 0.3 * line, "no time, no creep: {none} {line}");
    // Overconsolidated clay hardly creeps.
    let old = change(&soft(Some(mu)), |p| {
        if let ConstitutiveParams::SoftSoil { ocr, .. } = p {
            *ocr = 2.0;
        }
    });
    let mut test = Specimen::new(&old, held);
    test.hold([0.0; 4], &[1], &held, 100.0);
    assert!(-test.eps[1] < 0.02 * mu, "{}", test.eps[1]);
}

fn rock(residual: Option<Residual>) -> MaterialSpec {
    let mut rock = MaterialSpec::mohr_coulomb("rock", 1e6, 0.25, 500.0, 40.0, 5.0, 0.0);
    rock.residual = residual;
    rock
}

#[test]
fn rock_falls_to_its_residual_strength() {
    let weak = ResidualStrength::MohrCoulomb { c: 100.0, phi: 30.0, psi: 0.0, sig_t: 0.0 };
    let peak = triaxial_strength(500.0, 40.0, 200.0);
    let rest = triaxial_strength(100.0, 30.0, 200.0);
    for strain in [0.0, 0.01] {
        for size in [1e-4, 5e-4] {
            let spec = rock(Some(Residual { strength: weak, strain }));
            let mut test = Specimen::new(&spec, [-200.0, -200.0, -200.0, 0.0]);
            let mut most: f64 = 0.0;
            for _ in 0..(0.04 / size) as usize {
                test.triaxial(size, 1);
                most = most.max(test.deviator());
            }
            assert!(most <= peak * (1.0 + 1e-9) && most > 0.8 * peak, "{most} {peak}");
            close(test.deviator(), rest, 1e-6, "residual strength");
        }
    }
    // Halfway through softening the strength is the mean of both.
    let spec = rock(Some(Residual { strength: weak, strain: 0.02 }));
    let mut test = Specimen::new(&spec, [-200.0, -200.0, -200.0, 0.0]);
    while test.q[0] < 0.01 {
        test.triaxial(1e-4, 1);
    }
    close(test.deviator(), triaxial_strength(300.0, 35.0, 200.0), 0.02, "half softened");
}

#[test]
fn hoek_brown_falls_to_a_lower_gsi() {
    let hb = |gsi: f64| MaterialSpec::hoek_brown("hb", 1e7, 0.25, 5e4, gsi, 10.0, 0.0, 0.0, 0.0);
    let strength = |spec: &MaterialSpec| {
        let mut test = Specimen::new(spec, [-1e3, -1e3, -1e3, 0.0]);
        test.triaxial(0.03, 300);
        test.deviator()
    };
    for strain in [0.0, 0.005] {
        let mut spec = hb(60.0);
        spec.residual =
            Some(Residual { strength: ResidualStrength::HoekBrown { gsi: 25.0 }, strain });
        close(strength(&spec), strength(&hb(25.0)), 1e-4, "residual GSI");
        assert!(strength(&hb(60.0)) > 1.5 * strength(&spec));
    }
}

#[test]
fn layers_give_way_more_across() {
    let (e, e_n, nu, nu_n, g_n) = (20e6, 5e6, 0.2, 0.25, 3e6);
    for angle in [0.0_f64, 30.0, 45.0, 60.0, 90.0] {
        let params = ConstitutiveParams::TransverselyIsotropic { e, e_n, nu, nu_n, g_n, angle };
        let spec = MaterialSpec::elastic("shale", 1.0, 0.2, 0.0).with_params(params);
        let mut test = Specimen::new(&spec, [0.0; 4]);
        test.hold([0.0; 4], &[0, 1, 2, 3], &[0.0, -1e3, 0.0, 0.0], 0.0);
        // Loading at an angle to the layers (Lekhnitskii 1963).
        let (s, c) = angle.to_radians().sin_cos();
        let give = c.powi(4) / e_n + s.powi(4) / e + s * s * c * c * (1.0 / g_n - 2.0 * nu_n / e_n);
        close(-test.eps[1] / 1e3, give, 1e-9, "stiffness at an angle");
    }
    let params = ConstitutiveParams::TransverselyIsotropic {
        e: 1e6,
        e_n: 1e6,
        nu: 0.3,
        nu_n: 0.3,
        g_n: 1e6 / 2.6,
        angle: 37.0,
    };
    let same = MaterialSpec::elastic("rock", 1e6, 0.3, 0.0);
    let turned = build_material(&same.clone().with_params(params), 1e-6).unwrap();
    let plain = build_material(&same, 1e-6).unwrap();
    let (a, b) = (turned.elastic_tangent(&[0.0; 4], &[]), plain.elastic_tangent(&[0.0; 4], &[]));
    for (a, b) in a.iter().flatten().zip(b.iter().flatten()) {
        assert!((a - b).abs() < 1e-6 * 1e6, "{a} {b}");
    }
}

#[test]
fn joints_weaken_rock_at_an_angle() {
    // Jaeger's curve: the strength under the cell pressure, over the dip of the joints.
    let (cj, phi) = (100.0, 25.0_f64);
    let cell = 200.0;
    for dip in [0.0_f64, 30.0, 45.0, 57.5, 70.0, 88.0] {
        for sign in [1.0, -1.0] {
            let mut spec = rock(None);
            spec.joint_sets =
                vec![JointSet { angle: sign * dip, c: cj, phi, psi: 0.0, sig_t: 0.0 }];
            let mut test = Specimen::new(&spec, [-cell, -cell, -cell, 0.0]);
            for _ in 0..200 {
                let target = [-cell, 0.0, -cell, 0.0];
                test.hold([0.0, -1e-4, 0.0, 0.0], &[0, 2, 3], &target, 0.0);
            }
            let tan = phi.to_radians().tan();
            let rad = dip.to_radians();
            let along = 2.0 * (cj + cell * tan) / ((1.0 - tan / rad.tan()) * (2.0 * rad).sin());
            let whole = triaxial_strength(500.0, 40.0, cell);
            let slips = dip > phi && along > 0.0 && along < whole;
            let expected = if slips { along } else { whole };
            close(test.deviator(), expected, 1e-4, &format!("strength at {dip}"));
            let factor = test.law.strength_factor(&test.sig, &test.q).unwrap();
            close(factor, 1.0, 1e-3, "strength factor");
        }
    }
}

#[test]
fn joints_open_under_tension() {
    let mut spec = rock(None);
    spec.joint_sets = vec![
        JointSet { angle: 0.0, c: 50.0, phi: 30.0, psi: 0.0, sig_t: 10.0 },
        JointSet { angle: 60.0, c: 50.0, phi: 30.0, psi: 5.0, sig_t: 0.0 },
    ];
    let mut test = Specimen::new(&spec, [-20.0, -20.0, -20.0, 0.0]);
    for _ in 0..50 {
        test.strain([0.0, 2e-5, 0.0, 1e-5], 0.0);
    }
    assert!(test.sig[1] <= 10.0 + 1e-3 && test.flag == PlasticFlag::Tension, "{:?}", test.sig);
}

/// The tangent is the slope of the stress, also at failure.
#[test]
fn tangents_match_the_stress() {
    let mut jointed = rock(None);
    jointed.joint_sets = vec![JointSet { angle: 50.0, c: 10.0, phi: 20.0, psi: 0.0, sig_t: 0.0 }];
    let weak = ResidualStrength::MohrCoulomb { c: 100.0, phi: 30.0, psi: 0.0, sig_t: 0.0 };
    let softening = rock(Some(Residual { strength: weak, strain: 0.02 }));
    let clay = MaterialSpec::mcc(
        "clay",
        0.25,
        1.0,
        0.2,
        0.04,
        1.0,
        1.3,
        18.0,
        18.0,
        tensolyth_core::Drainage::Drained,
    );
    let cone = MaterialSpec::drucker_prager(
        "cone",
        2e4,
        0.3,
        10.0,
        30.0,
        5.0,
        tensolyth_model::DpMatch::PlaneStrain,
        18.0,
    );
    let simple = [
        MaterialSpec::mohr_coulomb("coulomb", 2e4, 0.3, 10.0, 30.0, 5.0, 18.0),
        cone,
        MaterialSpec::von_mises("mises", 2e4, 0.3, 60.0, 500.0, 18.0),
        MaterialSpec::von_mises("softens to nothing", 2e4, 0.3, 60.0, -9e3, 18.0),
        MaterialSpec::hoek_brown("hoek", 5e4, 0.25, 500.0, 40.0, 10.0, 0.0, 5.0, 25.0),
        clay,
    ];
    let mut specs = vec![sand(), soft(None), soft(Some(0.004)), jointed, softening];
    specs.extend(simple);
    for spec in specs {
        let mut test = Specimen::new(&spec, [-60.0, -100.0, -60.0, 0.0]);
        for _ in 0..10 {
            let deps = [2e-4, -5e-4, 0.0, 3e-4];
            let out = test.law.integrate_over(&test.sig, &deps, &test.q, 1.0).unwrap();
            let h = 1e-6;
            let more = deps.map(|v| v * (1.0 + h));
            let next = test.law.integrate_over(&test.sig, &more, &test.q, 1.0).unwrap();
            for i in 0..4 {
                let slope = (next.sig[i] - out.sig[i]) / h;
                let guess: f64 = (0..4).map(|j| out.dep[i][j] * deps[j]).sum();
                let scale = out.sig.iter().fold(1.0, |m: f64, v| m.max(v.abs()));
                assert!((slope - guess).abs() < 0.02 * scale, "{}: {slope} {guess}", spec.name);
            }
            test.strain(deps, 1.0);
        }
    }
}
