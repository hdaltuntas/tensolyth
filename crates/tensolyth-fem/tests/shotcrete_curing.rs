//! Shotcrete that stiffens after its installation keeps the force it already carries.

use tensolyth_fem::{run_model, StageResult};
use tensolyth_post::{support_capacity, SectionPart};

fn forces(s: &StageResult) -> Vec<f64> {
    s.beams["shotcrete"].iter().flatten().flatten().copied().collect()
}

fn largest(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, |m, v| m.max(v.abs()))
}

#[test]
fn curing_alone_does_not_change_forces() {
    let mut model = tensolyth_examples::lined_tunnel().unwrap();
    let liner = model.liners.get_mut("shotcrete").unwrap();
    liner.shotcrete_ea = liner.e * liner.a;
    liner.shotcrete_ei = liner.e * liner.i;
    liner.initial_capacity_percent = 30.0;
    let mut cured = model.stages[1].clone();
    cured.name = "cured".into();
    model.stages.push(cured);
    let res = run_model(&model).unwrap();
    let (fresh, cured) = (forces(&res.stages[1]), forces(&res.stages[2]));
    let change = largest(fresh.iter().zip(&cured).map(|(a, b)| a - b));
    let scale = largest(fresh.iter().copied());
    println!("force {scale:.1}, change {change:.3}");
    assert!(scale > 100.0);
    assert!(change < 5e-3 * scale, "curing changed forces by {change:.1} of {scale:.1}");
}

#[test]
fn stiffness_given_for_a_stage_replaces_the_automatic_one() {
    let mut model = tensolyth_examples::lined_tunnel().unwrap();
    let liner = model.liners.get_mut("shotcrete").unwrap();
    liner.set_curing(true);
    liner.initial_capacity_percent = 30.0;
    let thrust =
        |m: &tensolyth_model::Model| largest(forces(&run_model(m).unwrap().stages[1]).into_iter());
    let automatic = thrust(&model);
    model.stages[1].liner_capacity.insert("shotcrete".into(), 30.0);
    assert_eq!(thrust(&model), automatic);
    model.stages[1].liner_capacity.insert("shotcrete".into(), 80.0);
    assert!(thrust(&model) > 1.2 * automatic);
    model.stages[1].liner_capacity.insert("shotcrete".into(), 0.0);
    assert!(run_model(&model).is_err());
}

#[test]
fn capacity_shares_the_forces_as_the_shotcrete_cures() {
    let mut model = tensolyth_examples::lined_tunnel().unwrap();
    let lining = tensolyth_cad::LiningSystem::default();
    let mut spec = lining.to_liner_spec().unwrap();
    let [ea, ei] = spec.section.as_ref().unwrap().stiffness();
    assert!((ea / (spec.e * spec.a) - 1.0).abs() < 1e-12);
    assert!((ei / (spec.e * spec.i) - 1.0).abs() < 1e-12);
    spec.initial_capacity_percent = 20.0;
    model.liners.insert("shotcrete".into(), spec);
    let mut heavier = model.stages[1].clone();
    heavier.name = "rest of the ground forces".into();
    model.stages[1].load_split = 0.5;
    model.stages.push(heavier);
    let res = run_model(&model).unwrap();

    let capacity = |n: usize, part| {
        let stages: Vec<_> = res.stages[..n].iter().enumerate().collect();
        support_capacity(&model, &stages, "shotcrete", part)
    };
    assert!(capacity(1, SectionPart::Concrete).is_none(), "no lining yet");
    let share_of_steel = |n: usize| {
        let concrete = capacity(n, SectionPart::Concrete).unwrap();
        let steel = capacity(n, SectionPart::Steel).unwrap();
        let mut total = [0.0; 2];
        for (i, f) in res.stages[n - 1].beams["shotcrete"].iter().flatten().enumerate() {
            total[0] -= f[0];
            total[1] += steel.points[i].n / lining.rib_spacing;
        }
        let sum: f64 = concrete.points.iter().map(|p| p.n).sum::<f64>() + total[1];
        // The two faces the ribs can be near to change the sum by bending only.
        assert!((sum / total[0] - 1.0).abs() < 0.05, "{sum} {}", total[0]);
        total[1] / total[0]
    };
    let (fresh, later) = (share_of_steel(2), share_of_steel(3));
    println!("ribs carry {fresh:.3} of the thrust at first, {later:.3} later");
    assert!(fresh > 0.2 && later < 0.9 * fresh);
    // Young shotcrete is weaker as well.
    let top = |n| capacity(n, SectionPart::Concrete).unwrap().strength.envelope_mn(1.0)[0][1];
    assert!((top(2) - 25e3 * 0.25 * 0.04).abs() < 1e-6 && (top(3) - 25e3 * 0.25).abs() < 1e-6);
}
