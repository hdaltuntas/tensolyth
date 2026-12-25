//! Shaking of elastic ground against wave theory.

use std::collections::BTreeMap;
use std::f64::consts::PI;
use tensolyth_core::{Analysis, ElemType, GRAVITY};
use tensolyth_fem::{run_model, strength_reduction, DynamicHistory, SrfOptions};
use tensolyth_mesh::rectangle;
use tensolyth_model::{
    Dynamics, Fixity, InitialStress, InitialStressMode, MaterialSpec, Model, SolverSettings, Stage,
    WatchPoint,
};

const HEIGHT: f64 = 20.0;
const SPEED: f64 = 200.0;

/// Level ground with a shear wave speed of `SPEED`, 10 m wide.
fn ground(dynamics: Dynamics, level_only: bool) -> Model {
    let density = 2.0;
    let nu = 0.25;
    let e = 2.0 * (1.0 + nu) * density * SPEED * SPEED;
    let soil = MaterialSpec::elastic("soil", e, nu, density * GRAVITY);
    let mesh = rectangle(10.0, HEIGHT, 4, 20, ElemType::Q8).unwrap();
    let mut stage = Stage::new("shake");
    stage.reset_displacements = true;
    stage.dynamics = Some(Dynamics {
        watch: vec![
            WatchPoint { name: "top".into(), at: [5.0, HEIGHT] },
            WatchPoint { name: "side".into(), at: [0.0, HEIGHT] },
        ],
        ..dynamics
    });
    let mut fixities = vec![
        Fixity::new("bottom", true, true),
        Fixity::new("left", true, false),
        Fixity::new("right", true, false),
    ];
    if level_only {
        fixities = vec![Fixity::new("bottom", true, false), Fixity::new("all", false, true)];
    }
    Model {
        analysis: Analysis::PlaneStrain,
        region_material: BTreeMap::from([(mesh.regions()[0], "soil".to_string())]),
        mesh,
        materials: BTreeMap::from([("soil".to_string(), soil)]),
        fixities,
        displacements: Vec::new(),
        stages: vec![stage],
        initial: match level_only {
            // Nothing holds back horizontal stresses at the sides.
            true => InitialStress { mode: InitialStressMode::None, ..Default::default() },
            false => InitialStress::k0_field(Some(0.5), None),
        },
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    }
}

fn shake(model: &Model) -> DynamicHistory {
    run_model(model).unwrap().stages.pop().unwrap().dynamic.unwrap()
}

#[test]
fn sudden_push_swings_twice_as_far_as_a_slow_one() {
    // Ground on a rigid base that starts to accelerate: the top moves as a wave of period 4 H / c
    // between 0 and twice the static displacement a H^2 / 2 c^2.
    let mut motion = Dynamics::new(0.8, 400);
    motion.record = vec![[0.0, 1.0], [10.0, 1.0]];
    motion.hht = 0.0;
    let history = shake(&ground(motion, true));
    let still = -HEIGHT * HEIGHT / (2.0 * SPEED * SPEED);
    let top: Vec<f64> = history.points["top"].iter().map(|p| p[0]).collect();
    let least = top.iter().copied().fold(0.0, f64::min);
    assert!((least / (2.0 * still) - 1.0).abs() < 0.02, "{least} and {still}");
    let far = |t: f64| top[(t / 0.002).round() as usize - 1];
    assert!((far(0.2) / (2.0 * still) - 1.0).abs() < 0.02);
    assert!(far(0.4).abs() < 0.05 * still.abs());
    assert!((far(0.1) / still - 1.0).abs() < 0.05);
}

/// One smooth pulse of 5 Hz, whose velocity and displacement end at zero.
fn pulse(t: f64) -> f64 {
    let x = PI * 5.0 * (t - 0.25);
    (1.0 - 2.0 * x * x) * (-x * x).exp()
}

fn pulse_record() -> Vec<[f64; 2]> {
    (0..=500).map(|i| f64::from(i) * 0.001).map(|t| [t, pulse(t)]).collect()
}

#[test]
fn wave_comes_in_through_the_base_and_leaves_through_it() {
    let mut motion = Dynamics::new(1.0, 500);
    motion.record = pulse_record();
    motion.compliant_base = Some("bottom".into());
    motion.hht = 0.0;
    for sides in [false, true] {
        let mut motion = motion.clone();
        if sides {
            motion.free_field = vec!["left".into(), "right".into()];
        }
        let history = shake(&ground(motion, !sides));
        for point in ["top", "side"] {
            let mut most_off = 0.0_f64;
            for (t, p) in history.time.iter().zip(&history.points[point]) {
                // The surface moves like the outcrop, later by the way up.
                most_off = most_off.max((p[4] - pulse(t - HEIGHT / SPEED)).abs());
            }
            assert!(most_off < 0.06, "{point}, sides {sides}: off by {most_off}");
            let last = history.points[point].last().unwrap();
            assert!(last[2].abs() < 1e-3, "still moves by {} m/s", last[2]);
            // The ground does not drop when its supports are replaced.
            assert!(history.points[point].iter().all(|p| p[1].abs() < 1e-5));
        }
    }
}

#[test]
fn free_field_sides_on_a_rigid_base_leave_the_ground_level() {
    let mut motion = Dynamics::new(1.0, 250);
    motion.record = pulse_record();
    motion.rayleigh = Dynamics::rayleigh_for(0.05, [2.5, 7.5]);
    let column = shake(&ground(motion.clone(), true));
    motion.free_field = vec!["left".into(), "right".into()];
    let model = ground(motion, false);
    let wide = shake(&model);
    let most = column.points["top"].iter().map(|p| p[4].abs()).fold(0.0, f64::max);
    assert!(most > 1.5, "the ground amplifies the motion, but only to {most}");
    for point in ["top", "side"] {
        for (a, b) in wide.points[point].iter().zip(&column.points["top"]) {
            assert!((a[4] - b[4]).abs() < 0.03 * most, "{} instead of {}", a[4], b[4]);
        }
    }
    let peak = wide.peak_acceleration.iter().copied().fold(0.0, f64::max);
    assert!((peak / most - 1.0).abs() < 0.05);
    assert!(strength_reduction(&model, &SrfOptions::default(), None).is_err());
}

#[test]
fn damping_follows_the_given_share() {
    // Free swinging after a pulse: each period leaves exp(-2 pi d) of the amplitude.
    let first = SPEED / (4.0 * HEIGHT);
    let mut motion = Dynamics::new(3.0, 1500);
    motion.record = pulse_record();
    motion.rayleigh = Dynamics::rayleigh_for(0.05, [first, 3.0 * first]);
    motion.hht = 0.0;
    let history = shake(&ground(motion, true));
    let within = |from: f64, to: f64| {
        let points = history.time.iter().zip(&history.points["top"]);
        points.filter(|(t, _)| (from..to).contains(*t)).map(|(_, p)| p[0]).fold(0.0, f64::max)
    };
    let period = 1.0 / first;
    let (one, two) = (within(1.4, 1.4 + period), within(1.4 + period, 1.4 + 2.0 * period));
    assert!((two / one / (-2.0 * PI * 0.05).exp() - 1.0).abs() < 0.02, "{}", two / one);
}
