//! TensoLyth L4 post-processing: SPR stress recovery, invariants, line queries, and equilibrium audits.

pub mod balance;
pub mod bolts;
pub mod capacity;
pub mod contact_audit;
pub mod flow;
pub mod inspection;
pub mod palette;
pub mod recovery;
pub mod surface;

pub use balance::*;
pub use bolts::*;
pub use capacity::*;
pub use contact_audit::*;
pub use flow::*;
pub use inspection::*;
pub use palette::*;
pub use recovery::*;
pub use surface::*;

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::{BTreeMap, BTreeSet};
    use tensolyth_core::{Analysis, ElemType};
    use tensolyth_fem::{run_model, StageResult};
    use tensolyth_model::{
        EdgeLoad, Fixity, InitialStress, MaterialSpec, Model, SolverSettings, Stage, StageLoad,
    };

    /// Column of elastic ground, 10 m high, under 50 kPa.
    fn column(etype: ElemType) -> (Model, StageResult) {
        let mut stage = Stage::new("load");
        stage.loads.push(StageLoad::Edge(EdgeLoad {
            edge_set: "top".into(),
            qn: 50.0,
            ..EdgeLoad::default()
        }));
        let model = Model {
            analysis: Analysis::PlaneStrain,
            mesh: tensolyth_mesh::rectangle(4.0, 10.0, 3, 6, etype).unwrap(),
            materials: BTreeMap::from([(
                "ground".to_string(),
                MaterialSpec::elastic("ground", 1e4, 0.25, 20.0),
            )]),
            region_material: BTreeMap::from([(1, "ground".to_string())]),
            fixities: vec![
                Fixity::new("bottom", false, true),
                Fixity::new("left", true, false),
                Fixity::new("right", true, false),
            ],
            displacements: Vec::new(),
            stages: vec![stage],
            initial: InitialStress::gravity(),
            settings: SolverSettings::default(),
            liners: BTreeMap::new(),
            bolts: BTreeMap::new(),
            interfaces: BTreeMap::new(),
        };
        let result = run_model(&model).unwrap().stages.remove(0);
        (model, result)
    }

    #[test]
    fn recovery_reproduces_a_linear_stress_at_every_node() {
        for etype in [ElemType::T6, ElemType::Q8] {
            let (model, s) = column(etype);
            for (sig, c) in spr_stress(&model.mesh, &s).iter().zip(&model.mesh.coords) {
                let down = -(50.0 + 20.0 * (10.0 - c[1]));
                assert!((sig[1] - down).abs() < 0.05, "{etype:?} {c:?}: {} {down}", sig[1]);
                assert!((sig[0] - down / 3.0).abs() < 0.05);
                assert!(sig[3].abs() < 0.05);
            }
        }
    }

    #[test]
    fn profiles_follow_the_field_and_stop_at_the_edge_of_the_ground() {
        let (model, s) = column(ElemType::T6);
        let p = line_profile(&model.mesh, &s, ScalarField::Syy, [2.0, 10.0], [2.0, -10.0], 21);
        assert_eq!((p.s.len(), p.s[20]), (21, 20.0));
        for (c, v) in p.coords.iter().zip(&p.values) {
            if c[1] >= 0.0 {
                assert!((v + 50.0 + 20.0 * (10.0 - c[1])).abs() < 0.05, "{c:?}: {v}");
            } else {
                assert!(v.is_nan());
            }
        }
        // Settlement of the top under the load alone: compression that cannot spread.
        let top = line_profile(&model.mesh, &s, ScalarField::Uy, [1.0, 10.0], [3.0, 10.0], 3);
        let stiffness = 1e4 * 0.75 / (1.25 * 0.5);
        assert!(top.values.iter().all(|v| (v + 500.0 / stiffness).abs() < 1e-6), "{top:?}");
    }

    #[test]
    fn excavated_ground_has_no_values() {
        let (model, mut s) = column(ElemType::T6);
        s.active_regions = BTreeSet::new();
        assert!(spr_stress(&model.mesh, &s).iter().all(|sig| sig[1].is_nan()));
        let p = line_profile(&model.mesh, &s, ScalarField::Syy, [2.0, 9.0], [2.0, 1.0], 3);
        assert!(p.values.iter().all(|v| v.is_nan()));
    }

    #[test]
    fn weight_and_load_reach_the_supports() {
        let (model, s) = column(ElemType::Q8);
        let budget = gravity_equilibrium_budget(&model, &s, 0).unwrap();
        assert!((budget.total_weight - 800.0).abs() < 1e-9);
        // The budget counts weight only, so the load is what is left.
        assert!((budget.vertical_imbalance - 200.0).abs() < 0.5, "{budget:?}");
    }
}
