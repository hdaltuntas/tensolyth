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
