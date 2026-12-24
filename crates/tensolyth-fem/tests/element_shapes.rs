//! The same drawing solved with every element type.

use tensolyth_cad::{transfer_model, Drawing};
use tensolyth_core::ElemType;
use tensolyth_fem::run_model;
use tensolyth_model::{EdgeLoad, InitialStress, MaterialSpec, Stage, StageLoad};

#[test]
fn confined_compression_is_exact_with_every_element_type() {
    let (e, nu, load, height) = (2e4, 0.3, 100.0, 10.0);
    let modulus = e * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let expected = -load * height / modulus;
    for etype in [ElemType::T3, ElemType::T6, ElemType::Q4, ElemType::Q8] {
        let mut d = Drawing::new(1.5);
        d.add_rectangle("soil", 1, 0.0, 0.0, 12.0, height);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mut model = transfer_model(&base, d.to_mesh(etype).unwrap());
        let name = model.region_material[&1].clone();
        model.materials.insert(name.clone(), MaterialSpec::elastic(&name, e, nu, 0.0));
        model.initial = InitialStress::none();
        let top = EdgeLoad {
            edge_set: "top".into(),
            qn: load,
            qt: 0.0,
        };
        model.stages = vec![Stage {
            loads: vec![StageLoad::Edge(top)],
            ..Stage::new("load")
        }];
        let res = run_model(&model).unwrap();
        for &n in &model.mesh.node_sets["top"] {
            let settlement = res.stages[0].u[n][1];
            assert!((settlement / expected - 1.0).abs() < 1e-6, "{etype:?}: {settlement}");
        }
    }
}
