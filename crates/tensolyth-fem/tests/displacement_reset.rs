//! Resetting displacements restarts their measurement; it must not change any force.

use tensolyth_fem::{run_model, StageResult};
use tensolyth_model::Model;

/// Solve `model` with an extra stage that repeats the last one with its displacements reset.
fn with_reset_stage(mut model: Model) -> (StageResult, StageResult) {
    let mut reset = model.stages.last().unwrap().clone();
    reset.name = "reset".into();
    reset.reset_displacements = true;
    // Imposed displacements are totals, so holding the position now means zero.
    for d in &mut reset.displacements {
        d.ux = d.ux.map(|_| 0.0);
        d.uy = d.uy.map(|_| 0.0);
    }
    model.stages.push(reset);
    let mut stages = run_model(&model).unwrap().stages;
    let after = stages.pop().unwrap();
    (stages.pop().unwrap(), after)
}

fn largest_displacement(stage: &StageResult) -> f64 {
    stage
        .u
        .iter()
        .map(|u| u[0].hypot(u[1]))
        .filter(|d| d.is_finite())
        .fold(0.0, f64::max)
}

/// Largest difference relative to the largest value.
fn difference(before: &[f64], after: &[f64]) -> f64 {
    assert_eq!(before.len(), after.len());
    let scale = before.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    assert!(scale > 0.0, "nothing to compare");
    let pairs = before.iter().zip(after);
    pairs.fold(0.0_f64, |m, (a, b)| m.max((a - b).abs())) / scale
}

#[test]
fn wall_and_anchor_forces_survive() {
    let model = tensolyth_examples::rs2_b5_embedded_tieback().unwrap();
    let (before, after) = with_reset_stage(model);
    assert!(largest_displacement(&before) > 5e-3);
    assert!(largest_displacement(&after) < 2e-5);
    let forces = |s: &StageResult| s.beams["wall"].as_flattened().as_flattened().to_vec();
    let diff = difference(&forces(&before), &forces(&after));
    assert!(diff < 5e-3, "wall forces changed by {:.2} %", 100.0 * diff);
    for tag in ["tendon", "bonded_tail"] {
        let diff = difference(&before.bars[tag], &after.bars[tag]);
        assert!(diff < 5e-3, "{tag} changed by {:.2} %", 100.0 * diff);
    }
}

#[test]
fn contact_pressure_survives() {
    let mut model = tensolyth_examples::unilateral_contact_block().unwrap();
    model.stages.truncate(1); // compressed
    let tag = model.interfaces.keys().next().unwrap().clone();
    let (before, after) = with_reset_stage(model);
    let pressure = |s: &StageResult| -> Vec<f64> { s.interfaces[&tag].iter().map(|p| p.0[0]).collect() };
    let diff = difference(&pressure(&before), &pressure(&after));
    assert!(diff < 1e-6, "contact pressure changed by {:.2} %", 100.0 * diff);
}
