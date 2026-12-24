//! Shotcrete that stiffens after its installation keeps the force it already carries.

use tensolyth_fem::{run_model, StageResult};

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
    let thrust = |m: &tensolyth_model::Model| largest(forces(&run_model(m).unwrap().stages[1]).into_iter());
    let automatic = thrust(&model);
    model.stages[1].liner_capacity.insert("shotcrete".into(), 30.0);
    assert_eq!(thrust(&model), automatic);
    model.stages[1].liner_capacity.insert("shotcrete".into(), 80.0);
    assert!(thrust(&model) > 1.2 * automatic);
    model.stages[1].liner_capacity.insert("shotcrete".into(), 0.0);
    assert!(run_model(&model).is_err());
}
