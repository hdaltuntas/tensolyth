//! Walls with interfaces on both sides whose soil is excavated, flooded, or backfilled.

use std::collections::BTreeSet;
use tensolyth_cad::{transfer_model, CadLineKind, Drawing};
use tensolyth_core::{ElemType, PlasticFlag, GAMMA_W};
use tensolyth_fem::{run_model, StageResult};
use tensolyth_io::{load_project_bundle, save_project_bundle, ProjectBundle};
use tensolyth_model::{InitialStress, MaterialSpec, Model, Stage, WaterCondition};

/// 20 x 10 m of soil with a wall at x = 8 m down to y = 2 m and a pit in front of it down to
/// y = 7 m. Returns the model and the pit region.
fn wall_model(soil: MaterialSpec) -> (Model, i32) {
    let mut drawing = Drawing::new(1.0);
    drawing.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
    drawing.add_line("wall", vec![[8.0, 10.0], [8.0, 2.0]], CadLineKind::Pile);
    drawing.add_line("bench", vec![[0.0, 7.0], [8.0, 7.0]], CadLineKind::Split);
    let mut base = tensolyth_examples::surcharge_elastic().unwrap();
    let name = base.materials.keys().next().unwrap().clone();
    base.materials.insert(name, soil);
    base.initial = InitialStress::k0_field(None, None);
    base.stages = vec![Stage::new("initial")];
    let mesh = drawing.remesh(ElemType::T6, Some(&base.mesh)).unwrap();
    let mut model = transfer_model(&base, mesh);
    model.stages[0].active_structures.clear();
    model.liners.get_mut("wall").unwrap().unit_weight = 0.0;
    let pit = drawing
        .region_faces(Some(&model.mesh))
        .unwrap()
        .into_iter()
        .find(|f| f.face.contains([4.0, 9.0]))
        .unwrap()
        .region;
    (model, pit)
}

fn soil() -> MaterialSpec {
    MaterialSpec::mohr_coulomb("soil", 3e4, 0.3, 10.0, 30.0, 0.0, 19.0).with_rankine_apex(true)
}

fn installed(name: &str) -> Stage {
    Stage {
        active_structures: ["wall", "wall_ifL", "wall_ifR"].map(String::from).into(),
        ..Stage::new(name)
    }
}

fn excavated(name: &str, model: &Model, pit: i32) -> Stage {
    let regions: BTreeSet<i32> = model.mesh.regions().into_iter().collect();
    Stage {
        active_regions: Some(regions.into_iter().filter(|&r| r != pit).collect()),
        ..installed(name)
    }
}

/// Largest displacement change of any node active in both stages.
fn movement(a: &StageResult, b: &StageResult) -> f64 {
    a.u.iter()
        .zip(&b.u)
        .map(|(p, q)| (p[0] - q[0]).hypot(p[1] - q[1]))
        .filter(|d| d.is_finite())
        .fold(0.0, f64::max)
}

#[test]
fn installing_a_weightless_wall_does_not_move_the_ground() {
    let (mut model, _) = wall_model(soil());
    model.stages.push(installed("install"));
    let res = run_model(&model).unwrap();
    // Not exactly zero because the ground stress on the wall is averaged from the elements beside it.
    let moved = movement(&res.stages[0], &res.stages[1]);
    assert!(moved < 3e-5, "installation moved the ground by {moved:.3e} m");
}

#[test]
fn interface_against_excavated_ground_is_as_if_absent() {
    // Elastic ground gives a frictionless interface, which cannot hold faces without ground.
    let (mut model, pit) = wall_model(MaterialSpec::elastic("soil", 3e4, 0.3, 19.0));
    let dig = excavated("dig", &model, pit);
    model.stages.push(dig.clone());
    run_model(&model).unwrap();

    // Compare from an excavated start: before that, the inactive interface joins the pit to the
    // wall, which a model without these elements cannot do.
    model.initial = InitialStress::constant_field([0.0; 4], true);
    model.stages = vec![dig];
    let res = run_model(&model).unwrap();
    let mut without = model.clone();
    let coords = model.mesh.coords.clone();
    let mut removed = 0;
    for b in &mut without.mesh.blocks {
        if b.tag.as_deref() == Some("wall_ifR") {
            let nen = b.nen();
            let below = |el: &&[usize]| coords[el[0]][1] + coords[el[1]][1] < 14.0;
            let kept: Vec<usize> = b.conn.chunks(nen).filter(below).flatten().copied().collect();
            removed = (b.conn.len() - kept.len()) / nen;
            b.conn = kept;
        }
    }
    assert!(removed > 0);
    let expected = run_model(&without).unwrap();
    let moved = movement(&res.stages[0], &expected.stages[0]);
    assert!(moved < 1e-9, "differs by {moved:.3e} m");

    let exposed = pit_side_points(&model, &res.stages[0], true);
    assert_eq!(exposed.len(), 3 * removed);
    assert!(exposed.iter().all(|p| p.0 == [0.0, 0.0] && p.2 == PlasticFlag::Tension));
}

/// Results of the pit-side interface above (`exposed`) or below the pit floor.
fn pit_side_points(
    model: &Model,
    stage: &StageResult,
    exposed: bool,
) -> Vec<([f64; 2], [f64; 2], PlasticFlag)> {
    let blocks = &model.mesh.blocks;
    let b = blocks.iter().find(|b| b.tag.as_deref() == Some("wall_ifR")).unwrap();
    let y = |n: usize| model.mesh.coords[n][1];
    b.conn
        .chunks(b.nen())
        .zip(stage.interfaces["wall_ifR"].chunks(b.nen() / 2))
        .filter(|(el, _)| (y(el[0]) + y(el[1]) > 14.0) == exposed)
        .flat_map(|(_, points)| points.iter().copied())
        .collect()
}

#[test]
fn water_in_the_pit_presses_on_the_bare_wall() {
    let (mut model, pit) = wall_model(soil());
    let mut flooded = excavated("flooded", &model, pit);
    flooded.water = WaterCondition::piezo(vec![[0.0, 9.5]]).unwrap();
    model.stages[0].water = flooded.water.clone();
    model.initial.water = flooded.water.clone();
    model.stages.push(flooded);
    let res = run_model(&model).unwrap();
    // The only external horizontal force is the pit water pushing the wall towards +x.
    let expected = -0.5 * GAMMA_W * 2.5 * 2.5;
    let rx: f64 = res.stages[1].reactions.iter().map(|r| r[0]).sum();
    assert!((rx - expected).abs() < 0.01 * expected.abs(), "rx = {rx}, expected {expected}");
}

#[test]
fn weightless_backfill_starts_without_contact_stress() {
    let (mut model, pit) = wall_model(soil());
    let mut fill = MaterialSpec::elastic("fill", 1e4, 0.3, 0.0);
    fill.gamma_sat = 0.0;
    model.materials.insert("fill".into(), fill);
    let dig = excavated("dig", &model, pit);
    let mut backfill = installed("backfill");
    backfill.material_override.insert(pit, "fill".into());
    model.stages.extend([installed("install"), dig, backfill]);
    let res = run_model(&model).unwrap();
    assert!(movement(&res.stages[1], &res.stages[2]) > 1e-4, "the dig should move the wall");
    let moved = movement(&res.stages[2], &res.stages[3]);
    assert!(moved < 1e-5, "weightless fill moved the wall by {moved:.3e} m");
    let stress = pit_side_points(&model, &res.stages[3], true)
        .iter()
        .map(|p| p.0[0].hypot(p.0[1]))
        .fold(0.0, f64::max);
    assert!(stress < 0.5, "fill starts with {stress:.3} kPa on the wall");
    // What the bare wall moved before is not slip of the new contact.
    let slip = res.stages.last().unwrap().interface_plastic["wall_ifR"].iter();
    let slip = slip.chain(&res.stages.last().unwrap().interface_plastic["wall_ifL"]);
    assert!(slip.flatten().all(|v| v.is_finite()));

    // Bare, buried, and new contacts all come back from a file.
    let path = std::env::temp_dir().join(format!("tensolyth_wall_{}.tlproj", std::process::id()));
    let bundle =
        ProjectBundle { model: Some(model), result: Some(res.clone()), ..Default::default() };
    save_project_bundle(&path, &bundle).unwrap();
    let back = load_project_bundle(&path).unwrap().result.unwrap();
    let _ = std::fs::remove_file(&path);
    for (a, b) in res.stages.iter().zip(&back.stages) {
        assert!(a.interface_plastic.keys().eq(b.interface_plastic.keys()));
        let of = |s: &StageResult| -> Vec<f64> {
            s.interface_plastic.values().flatten().flatten().copied().collect()
        };
        let (a, b) = (of(a), of(b));
        assert_eq!(a.len(), b.len());
        assert!(a.iter().zip(&b).all(|(a, b)| (a - b).abs() < 1e-15));
    }
}

#[test]
fn two_interfaces_in_series_still_carry_the_ground() {
    let (mut model, _) = wall_model(soil());
    let mut joints = installed("joints without wall");
    joints.active_structures.remove("wall");
    model.stages.push(joints);
    let res = run_model(&model).unwrap();
    let moved = movement(&res.stages[0], &res.stages[1]);
    assert!(moved < 3e-5, "joints moved the ground by {moved:.3e} m");
    let deep = pit_side_points(&model, &res.stages[1], false);
    assert!(deep.iter().all(|p| p.0[0] < -10.0), "ground pressure lost: {deep:?}");
}
