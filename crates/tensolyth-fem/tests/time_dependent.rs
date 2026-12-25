//! Consolidation and seepage over time against closed solutions.

use std::collections::BTreeMap;
use tensolyth_cad::{transfer_model, CadLineKind, Drawing, ElementShape};
use tensolyth_core::{Analysis, Drainage, ElemType, GAMMA_W};
use tensolyth_fem::{run_model, strength_reduction, terzaghi_u, SolveResult, SrfOptions};
use tensolyth_io::{load_project_bundle, save_project_bundle, ProjectBundle};
use tensolyth_mesh::rectangle;
use tensolyth_model::{
    EdgeLoad, Fixity, GaussOrder, HeadBC, InitialStress, MaterialSpec, Mesh, Model, SolverSettings,
    Stage, StageLoad, StageTime, Suction, WaterCondition,
};

const E: f64 = 1e4;
const NU: f64 = 0.25;
const K: f64 = 1e-8;
const SHAPES: [ElemType; 4] = [ElemType::T3, ElemType::T6, ElemType::Q4, ElemType::Q8];

/// Stiffness without sideways strain.
fn confined() -> f64 {
    E * (1.0 - NU) / ((1.0 + NU) * (1.0 - 2.0 * NU))
}

fn clay() -> MaterialSpec {
    MaterialSpec::elastic("clay", E, NU, 0.0)
        .with_drainage(Drainage::UndrainedA, Some(1e8))
        .with_hydraulics([K, K], [1.0, 2.0, 1e-4])
}

fn weightless(mesh: Mesh, soil: MaterialSpec, stages: Vec<Stage>) -> Model {
    Model {
        analysis: Analysis::PlaneStrain,
        region_material: mesh.regions().into_iter().map(|r| (r, soil.name.clone())).collect(),
        mesh,
        materials: BTreeMap::from([(soil.name.clone(), soil)]),
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages,
        initial: InitialStress::none(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    }
}

fn loaded(name: &str, qn: f64) -> Stage {
    let mut stage = Stage::new(name);
    stage.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn,
        qt: 0.0,
        ..EdgeLoad::default()
    }));
    stage
}

fn settlement(model: &Model, result: &SolveResult, stage: usize) -> f64 {
    let top = &model.mesh.node_sets["top"];
    top.iter().map(|&n| -result.stages[stage].u[n][1]).sum::<f64>() / top.len() as f64
}

/// A 1 x 10 m column loaded at once, then left alone for the dimensionless time `tv`.
fn column(shape: ElemType, tv: f64, steps: usize, load: f64) -> Model {
    let cv = K * confined() / GAMMA_W;
    let mut rest = loaded("rest", load);
    rest.time = Some(StageTime { steps, ..StageTime::new(tv * 100.0 / cv) });
    let mesh = rectangle(1.0, 10.0, 1, 20, shape).unwrap();
    weightless(mesh, clay(), vec![loaded("load", load), rest])
}

#[test]
fn column_settles_as_terzaghi_says() {
    for shape in SHAPES {
        for mixed in [false, true] {
            for tv in [0.05, 0.2, 0.8] {
                let mut model = column(shape, tv, 60, 100.0);
                model.settings.mixed_undrained = mixed;
                let res = run_model(&model).unwrap();
                let last = 100.0 * 10.0 / confined();
                assert!(settlement(&model, &res, 0) < 0.002 * last, "water carries the load");
                let u = settlement(&model, &res, 1) / last;
                let exact = terzaghi_u(tv);
                assert!((u - exact).abs() < 0.012, "{shape:?} {mixed} Tv={tv}: {u:.4} {exact:.4}");
                // The bottom, where the water has the longest way.
                let term = |m: i32| {
                    let k = f64::from(2 * m + 1) * std::f64::consts::FRAC_PI_2;
                    2.0 / k * f64::from(1 - 2 * (m % 2)) * (-k * k * tv).exp()
                };
                let bottom: f64 = (0..50).map(term).sum::<f64>() * 100.0;
                let largest = res.stages[1].time_steps.last().unwrap().max_excess;
                assert!((largest - bottom).abs() < 1.5, "{shape:?} Tv={tv}: {largest} {bottom}");
            }
        }
    }
}

#[test]
fn course_and_clock_run_through_the_stages() {
    let mut model = column(ElemType::T6, 0.5, 20, 100.0);
    let mut later = model.stages[1].following("later");
    later.time = model.stages[1].time.clone();
    model.stages.push(later);
    let res = run_model(&model).unwrap();
    let duration = model.stages[1].time.as_ref().unwrap().duration;
    let clock: Vec<f64> = res.stages.iter().map(|s| s.time).collect();
    assert_eq!(clock, [0.0, duration, 2.0 * duration]);
    let course = &res.stages[1].time_steps;
    assert_eq!(course.len(), 20);
    assert!((course[19].time / duration - 1.0).abs() < 1e-12);
    assert!(course.windows(2).all(|w| w[0].max_excess > w[1].max_excess));
    assert!(course.windows(2).all(|w| w[0].max_disp < w[1].max_disp));
    // Two stages in a row are as good as one of twice the time.
    let last = 100.0 * 10.0 / confined();
    assert!((settlement(&model, &res, 2) / last - terzaghi_u(1.0)).abs() < 0.01);
}

#[test]
fn drains_and_seals_decide_where_water_leaves() {
    let settled = |change: fn(&mut Stage)| {
        let mut model = column(ElemType::T6, 0.1, 40, 100.0);
        change(&mut model.stages[1]);
        let res = run_model(&model).unwrap();
        settlement(&model, &res, 1) * confined() / 1000.0
    };
    assert!(settled(|s| s.sealed.push("top".into())) < 0.002);
    // Water leaves at both ends, so the way is half as long and the time four times as much.
    let both = settled(|s| s.drains.push(HeadBC { node_set: "bottom".into(), head: 0.0 }));
    assert!((both - terzaghi_u(0.4)).abs() < 0.012, "{both}");
}

#[test]
fn undrained_triangles_do_not_lock() {
    // A strip load on ground that keeps its volume.
    // A regular mesh of triangles in crosses would not lock, unlike those of drawings.
    let settled = |shape: ElementShape, size: f64, mixed, order| {
        let mut d = Drawing::new(size);
        d.add_rectangle("soil", 1, 0.0, 0.0, 10.0, 5.0);
        d.add_line("side", vec![[2.0, 5.0], [2.0, 4.0]], CadLineKind::Split);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mesh = transfer_model(&base, d.to_mesh(shape.into()).unwrap()).mesh;
        let mut model = weightless(mesh, clay(), vec![Stage::new("load")]);
        let on = |nodes: &Vec<usize>| nodes.iter().all(|&i| model.mesh.coords[i][0] < 2.0 + 1e-9);
        let strip = model.mesh.edge_sets["top"].iter().filter(|e| on(e)).cloned().collect();
        model.mesh.edge_sets.insert("strip".into(), strip);
        model.stages[0].loads.push(StageLoad::Edge(EdgeLoad {
            edge_set: "strip".into(),
            qn: 100.0,
            qt: 0.0,
            ..EdgeLoad::default()
        }));
        model.settings.mixed_undrained = mixed;
        model.settings.gauss_order = order;
        let res = run_model(&model).unwrap();
        let at = |n: &usize| {
            model.mesh.coords[*n][0].abs() < 1e-9 && model.mesh.coords[*n][1] > 5.0 - 1e-9
        };
        let corner = (0..model.mesh.nn()).find(at).unwrap();
        -res.stages[0].u[corner][1]
    };
    let exact = settled(ElementShape::Q8, 0.4, true, GaussOrder::Default);
    let plain = settled(ElementShape::T3, 0.5, false, GaussOrder::Default);
    let mixed = settled(ElementShape::T3, 0.5, true, GaussOrder::Default);
    assert!(plain < 0.75 * exact, "locks: {plain} {exact}");
    assert!((mixed / exact - 1.0).abs() < 0.06, "{mixed} {exact}");
    for shape in [ElementShape::T6, ElementShape::Q4, ElementShape::Q8] {
        let v = settled(shape, 0.5, true, GaussOrder::Default);
        assert!((v / exact - 1.0).abs() < 0.03, "{shape:?} {v} {exact}");
    }
    let reduced = settled(ElementShape::Q8, 0.5, false, GaussOrder::Reduced);
    assert!((reduced / exact - 1.0).abs() < 0.02, "{reduced} {exact}");
}

/// A column that lets water in or out at its top or bottom only.
fn seeping(
    soil: MaterialSpec,
    before: f64,
    set: &str,
    after: f64,
    time: f64,
    steps: usize,
) -> Model {
    let head = |set: &str, head| WaterCondition::Seepage {
        head_bcs: vec![HeadBC { node_set: set.into(), head }],
        flux_bcs: vec![],
        seepage_faces: vec![],
    };
    let mut stage = Stage::new("change");
    stage.water = head(set, after);
    stage.time = Some(StageTime { steps, transient_seepage: true, ..StageTime::new(time) });
    let mesh = rectangle(1.0, 10.0, 1, 40, ElemType::Q4).unwrap();
    let mut model = weightless(mesh, soil, vec![stage]);
    model.initial.water = head(set, before);
    model
}

#[test]
fn saturated_heads_spread_as_heat_does() {
    let mut soil =
        MaterialSpec::elastic("sand", E, NU, 0.0).with_hydraulics([1e-6, 1e-6], [1.0, 2.0, 1e-4]);
    soil.storage = 1e-3;
    let time = 0.2 * 100.0 * soil.storage / 1e-6;
    let model = seeping(soil, 20.0, "top", 15.0, time, 60);
    let head = run_model(&model).unwrap().stages[0].head.clone().unwrap();
    for (h, c) in head.iter().zip(&model.mesh.coords) {
        let depth = (10.0 - c[1]) / 10.0;
        let term = |m: i32| {
            let k = f64::from(2 * m + 1) * std::f64::consts::FRAC_PI_2;
            2.0 / k * (k * depth).sin() * (-k * k * 0.2).exp()
        };
        let exact = 15.0 + 5.0 * (0..50).map(term).sum::<f64>();
        assert!((h - exact).abs() < 0.03, "{h} {exact}");
    }
}

#[test]
fn draining_column_loses_what_flows_out() {
    // The water table falls from the top to 2 m, and most of the pores above it empty.
    let mut soil =
        MaterialSpec::elastic("sand", E, NU, 0.0).with_hydraulics([1e-5, 1e-5], [2.0, 2.0, 1e-4]);
    soil.storage = 0.0;
    let water = |model: &Model, head: &[f64]| {
        let soil = &model.materials["sand"];
        // One value for each row of the mesh.
        let mut rows: Vec<(f64, f64)> = model
            .mesh
            .coords
            .iter()
            .zip(head)
            .filter(|(c, _)| c[0] == 0.0)
            .map(|(c, h)| (c[1], *h))
            .collect();
        rows.sort_by(|a, b| a.0.total_cmp(&b.0));
        let filled = |(y, h): (f64, f64)| {
            let s = tensolyth_fem::seepage::effective_saturation(h - y, soil.vg[0], soil.vg[1]);
            soil.porosity * (soil.residual_saturation + (1.0 - soil.residual_saturation) * s)
        };
        rows.windows(2)
            .map(|w| 0.5 * (filled(w[0]) + filled(w[1])) * (w[1].0 - w[0].0))
            .sum::<f64>()
    };
    let hours = 3600.0;
    let mut stored = Vec::new();
    for time in [0.5, 5.0, 50.0, 50_000.0] {
        let model = seeping(soil.clone(), 10.0, "bottom", 2.0, time * hours, 40);
        let head = run_model(&model).unwrap().stages[0].head.clone().unwrap();
        assert!(
            head.iter().all(|h| (2.0 - 1e-6..=10.0 + 1e-6).contains(h)),
            "stays between the levels"
        );
        stored.push(water(&model, &head));
    }
    let full = 0.4 * 10.0;
    assert!(stored.windows(2).all(|w| w[0] > w[1]) && stored[0] < full, "{stored:?}");
    // At first the water table stands 8 m above the outlet, over the 10 m of the column.
    let lost = full - stored[0];
    assert!(
        lost < 1e-5 * 0.8 * 0.5 * hours * 1.1 && lost > 0.3 * 1e-5 * 0.8 * 0.5 * hours,
        "{lost}"
    );
    // In the end it is at rest, as in the steady analysis.
    let mut steady = seeping(soil, 10.0, "bottom", 2.0, 1.0, 1);
    steady.stages[0].time = None;
    let head = run_model(&steady).unwrap().stages[0].head.clone().unwrap();
    assert!((water(&steady, &head) - stored[3]).abs() < 0.01 * full, "{stored:?}");
}

#[test]
fn tilted_permeability_turns_the_flow() {
    let mut soil =
        MaterialSpec::elastic("rock", E, NU, 0.0).with_hydraulics([1e-5, 1e-6], [1.0, 2.0, 1e-4]);
    let tensor = |soil: &MaterialSpec| soil.permeability();
    soil.k_angle = 90.0;
    let [xx, xy, yy] = tensor(&soil);
    assert!((xx - 1e-6).abs() < 1e-15 && xy.abs() < 1e-15 && (yy - 1e-5).abs() < 1e-15);
    soil.k_angle = 45.0;
    let [xx, xy, yy] = tensor(&soil);
    assert!((xx - 5.5e-6).abs() < 1e-15 && (xy - 4.5e-6).abs() < 1e-15 && (yy - xx).abs() < 1e-15);
    // Water can only go along the 10 x 1 m strip, so the head also falls across it.
    let mesh = rectangle(40.0, 1.0, 80, 4, ElemType::Q8).unwrap();
    let mut stage = Stage::new("flow");
    let head = |set: &str, head| HeadBC { node_set: set.into(), head };
    stage.water =
        WaterCondition::seepage(vec![head("left", 20.0), head("right", 12.0)], vec![], vec![])
            .unwrap();
    let model = weightless(mesh, soil, vec![stage]);
    let res = run_model(&model).unwrap();
    let heads = res.stages[0].head.as_ref().unwrap();
    let at = |x: f64, y: f64| {
        let near = |c: &&[f64; 2]| (c[0] - x).abs() < 1e-9 && (c[1] - y).abs() < 1e-9;
        heads[model.mesh.coords.iter().position(|c| near(&c)).unwrap()]
    };
    let along = at(21.0, 0.5) - at(19.0, 0.5);
    let across = at(20.0, 1.0) - at(20.0, 0.0);
    assert!((across / (along / 2.0) + xy / yy).abs() < 0.01, "{along} {across}");
}

#[test]
fn drain_keeps_the_head_down() {
    let mesh = rectangle(20.0, 10.0, 20, 10, ElemType::Q8).unwrap();
    let soil =
        MaterialSpec::elastic("sand", E, NU, 0.0).with_hydraulics([1e-5, 1e-5], [1.0, 2.0, 1e-4]);
    let mut stage = Stage::new("flow");
    let head = |set: &str, head| HeadBC { node_set: set.into(), head };
    stage.water =
        WaterCondition::seepage(vec![head("left", 14.0), head("right", 12.0)], vec![], vec![])
            .unwrap();
    let mut model = weightless(mesh, soil, vec![stage]);
    let near = |c: &[f64; 2]| (c[0] - 10.0).abs() < 1e-9 && c[1] <= 3.0 + 1e-9;
    let nodes: Vec<usize> = (0..model.mesh.nn()).filter(|&n| near(&model.mesh.coords[n])).collect();
    model.mesh.node_sets.insert("drain".into(), nodes.clone());
    let heads = |model: &Model| run_model(model).unwrap().stages[0].head.clone().unwrap();
    let without = heads(&model);
    assert!(nodes.iter().all(|&n| (without[n] - 13.0).abs() < 0.01));
    model.stages[0].drains = vec![head("drain", 11.0)];
    assert!(nodes.iter().all(|&n| (heads(&model)[n] - 11.0).abs() < 1e-9));
    // A drain above the head around it takes no water and gives none.
    model.stages[0].drains = vec![head("drain", 13.5)];
    let above = heads(&model);
    assert!(above.iter().zip(&without).all(|(a, b)| (a - b).abs() < 1e-5));
}

#[test]
fn suction_holds_a_cut_that_would_fall() {
    // 3 m high vertical face of sand with little cohesion, water table at its foot.
    let mut sand = MaterialSpec::mohr_coulomb("sand", 2e4, 0.3, 1.0, 32.0, 0.0, 18.0);
    let mut stage = Stage::new("cut");
    stage.water = WaterCondition::piezo(vec![[0.0, 0.0]]).unwrap();
    let build = |sand: &MaterialSpec| {
        let mesh = rectangle(6.0, 3.0, 12, 6, ElemType::T6).unwrap();
        let mut model = weightless(mesh, sand.clone(), vec![stage.clone()]);
        model.fixities.retain(|f| f.node_set != "right");
        model.initial = InitialStress::constant_field([0.0; 4], true);
        model
    };
    assert!(run_model(&build(&sand)).is_err(), "falls without suction");
    for suction in
        [Suction::Saturation { limit: 100.0 }, Suction::Angle { phi_b: 28.0, limit: 100.0 }]
    {
        sand.suction = suction;
        if let Suction::Saturation { .. } = suction {
            sand.vg = [0.1, 2.0, 1e-4];
        }
        let res = run_model(&build(&sand)).unwrap_or_else(|e| panic!("{suction:?} {e}"));
        assert!(res.stages[0].pore.iter().flatten().any(|p| *p < -5.0), "{suction:?}");
    }
    sand.suction = Suction::Angle { phi_b: 28.0, limit: 0.0 };
    assert!(run_model(&build(&sand)).is_err(), "falls when no suction counts");
}

/// A `w` x `h` block cut by a line, and the region at a point of it.
fn cut_block(w: f64, h: f64, line: Vec<[f64; 2]>, at: [f64; 2]) -> (Mesh, i32) {
    let mut d = Drawing::new(1.0);
    d.add_rectangle("soil", 1, 0.0, 0.0, w, h);
    d.add_line("cut", line, CadLineKind::Split);
    let mesh = d.remesh(ElemType::T6, None).unwrap();
    let faces = d.region_faces(Some(&mesh)).unwrap();
    let region = faces.into_iter().find(|f| f.face.contains(at)).unwrap().region;
    (mesh, region)
}

#[test]
fn drained_ground_takes_up_the_water_next_to_it() {
    let cv = K * confined() / GAMMA_W;
    let (mesh, sand) = cut_block(4.0, 15.0, vec![[0.0, 5.0], [4.0, 5.0]], [2.0, 2.0]);
    let mut rest = loaded("rest", 100.0);
    rest.time = Some(StageTime { steps: 40, ..StageTime::new(0.1 * 100.0 / cv) });
    let mut model = weightless(mesh, clay(), vec![loaded("load", 100.0), rest]);
    model.materials.insert("sand".into(), MaterialSpec::elastic("sand", E, NU, 0.0));
    model.region_material.insert(sand, "sand".into());
    let res = run_model(&model).unwrap();
    // The clay drains at both ends, and the sand has settled when it was loaded.
    let of_clay = settlement(&model, &res, 1) - settlement(&model, &res, 0);
    let u = of_clay * confined() / 1000.0;
    assert!((u - terzaghi_u(0.4)).abs() < 0.015, "{u}");
    for (b, pe) in model.mesh.blocks.iter().zip(&res.stages[1].excess_pore) {
        assert!(b.region != Some(sand) || pe.iter().all(|p| *p == 0.0));
    }
}

#[test]
fn cut_in_clay_loses_strength_over_time() {
    // Unloading pulls on the pore water, which swells the clay as it comes back.
    let line = vec![[0.0, 7.0], [6.0, 7.0], [6.0, 10.0]];
    let (mesh, pit) = cut_block(20.0, 10.0, line, [3.0, 9.0]);
    let clay = MaterialSpec::mohr_coulomb("clay", 1e4, 0.3, 12.0, 25.0, 0.0, 19.0)
        .with_rankine_apex(true)
        .with_drainage(Drainage::UndrainedA, None)
        .with_hydraulics([1e-9, 1e-9], [1.0, 2.0, 1e-4]);
    let mut cut = Stage::new("cut");
    cut.active_regions = Some(mesh.regions().into_iter().filter(|r| *r != pit).collect());
    let day = 86400.0;
    let mut weeks = cut.following("weeks");
    weeks.time = Some(StageTime::new(30.0 * day));
    let mut years = cut.following("years");
    years.time = Some(StageTime::new(100.0 * 365.0 * day));
    let mut model = weightless(mesh, clay, vec![cut.clone(), weeks, years]);
    model.initial = InitialStress::gravity();
    let res = run_model(&model).unwrap();
    let least =
        |i: usize| res.stages[i].excess_pore.iter().flatten().fold(0.0, |m: f64, p| m.min(*p));
    assert!(least(0) < -20.0, "{}", least(0));
    assert!(least(1) < 0.9 * -5.0 && least(1) > least(0), "{}", least(1));
    assert!(least(2).abs() < 0.5, "{}", least(2));
    // The pit bottom rises to where a drained stage puts it at once.
    let bottom = (0..model.mesh.nn()).find(|&n| {
        let c = model.mesh.coords[n];
        c[0].abs() < 1e-9 && (c[1] - 7.0).abs() < 1e-9
    });
    let heave = |res: &SolveResult, i: usize| res.stages[i].u[bottom.unwrap()][1];
    assert!(heave(&res, 0) < heave(&res, 1) && heave(&res, 1) < heave(&res, 2));
    let mut drained = cut.following("drained");
    drained.drained = true;
    model.stages = vec![cut, drained];
    let at_once = heave(&run_model(&model).unwrap(), 1);
    assert!((heave(&res, 2) / at_once - 1.0).abs() < 0.05, "{} {at_once}", heave(&res, 2));
}

#[test]
fn walls_and_joints_hold_water_back_as_told() {
    let through = |wall: bool, change: &dyn Fn(&mut Model)| {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        let kind = if wall { CadLineKind::Pile } else { CadLineKind::Joint };
        d.add_line("cut", vec![[10.0, 10.0], [10.0, 2.0]], kind);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mut model = transfer_model(&base, d.to_mesh(ElementShape::T6.into()).unwrap());
        let head = |set: &str, head| HeadBC { node_set: set.into(), head };
        let mut stage = Stage::new("flow");
        stage.active_structures = model.mesh.blocks.iter().filter_map(|b| b.tag.clone()).collect();
        stage.water =
            WaterCondition::seepage(vec![head("left", 14.0), head("right", 12.0)], vec![], vec![])
                .unwrap();
        model.stages = vec![stage];
        model.materials.values_mut().for_each(|m| m.k_sat = [1e-5; 2]);
        change(&mut model);
        let res = run_model(&model).unwrap();
        tensolyth_post::discharge(&model, 0, &res.stages[0], [[4.3, -1.0], [4.3, 11.0]]).unwrap()
    };
    let free = 1e-5 * 0.1 * 10.0;
    let nothing = |_: &mut Model| {};
    assert!(through(true, &nothing) < 0.7 * free);
    let open = |m: &mut Model| m.liners.values_mut().for_each(|l| l.permeable = true);
    assert!((through(true, &open) / free - 1.0).abs() < 1e-3);
    assert!((through(false, &nothing) / free - 1.0).abs() < 1e-3);
    let clay = |m: &mut Model| m.interfaces.values_mut().for_each(|i| i.impermeable = true);
    let held = through(false, &clay);
    assert!((held / through(true, &nothing) - 1.0).abs() < 0.02, "{held}");
}

#[test]
fn time_settings_survive_files_and_remeshing() {
    let mut model = column(ElemType::T6, 0.3, 10, 50.0);
    let head = |set: &str, head| HeadBC { node_set: set.into(), head };
    model.initial.water = WaterCondition::seepage(vec![head("top", 10.0)], vec![], vec![]).unwrap();
    let stage = &mut model.stages[1];
    stage.water = WaterCondition::seepage(vec![head("bottom", 6.0)], vec![], vec![]).unwrap();
    stage.time.as_mut().unwrap().transient_seepage = true;
    stage.drains = vec![head("bottom", 6.0), head("gone", 1.0)];
    stage.sealed = vec!["top".into(), "gone".into()];
    model.stages[0].water = model.initial.water.clone();
    model.settings.mixed_undrained = true;
    assert!(model.validate().is_err(), "there is no set called gone");
    let mut model = transfer_model(&model, rectangle(1.0, 10.0, 1, 10, ElemType::T6).unwrap());
    let stage = &model.stages[1];
    assert_eq!((stage.drains.len(), &stage.sealed[..]), (1, &["top".to_string()][..]));
    assert!(stage.time.as_ref().unwrap().transient_seepage);
    let soil = model.materials.get_mut("clay").unwrap();
    (soil.k_angle, soil.porosity) = (30.0, 0.35);
    soil.suction = Suction::Saturation { limit: 40.0 };

    let res = run_model(&model).unwrap();
    let path = std::env::temp_dir().join(format!("tensolyth_time_{}.tlproj", std::process::id()));
    let bundle = ProjectBundle {
        model: Some(model.clone()),
        result: Some(res.clone()),
        ..ProjectBundle::default()
    };
    save_project_bundle(&path, &bundle).unwrap();
    let back = load_project_bundle(&path);
    std::fs::remove_file(&path).unwrap();
    let back = back.unwrap();
    let json = |m: &Model| serde_json::to_value(m).unwrap();
    assert_eq!(json(back.model.as_ref().unwrap()), json(&model));
    let kept = &back.result.unwrap().stages[1];
    let course = &res.stages[1].time_steps;
    assert!(kept.time == res.stages[1].time && kept.time_steps.len() == course.len());
    // Reading a number may change its last digit.
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-14 * b.abs();
    assert!(kept.time_steps.iter().zip(course).all(|(a, b)| {
        near(a.time, b.time) && near(a.max_disp, b.max_disp) && near(a.max_excess, b.max_excess)
    }));

    // Files from before there was time in them.
    let mut old = json(&model);
    for stage in old["stages"].as_array_mut().unwrap() {
        for key in ["time", "drains", "sealed"] {
            stage.as_object_mut().unwrap().remove(key);
        }
    }
    let soil = old["materials"]["clay"].as_object_mut().unwrap();
    for key in ["k_angle", "storage", "porosity", "residual_saturation", "suction"] {
        soil.remove(key);
    }
    old["settings"].as_object_mut().unwrap().remove("mixed_undrained");
    let old: Model = serde_json::from_value(old).unwrap();
    assert!(old.stages[1].time.is_none() && !old.settings.mixed_undrained);
    assert_eq!(old.materials["clay"].suction, Suction::Ignored);
}

#[test]
fn cut_gets_less_safe_as_the_clay_swells() {
    let line = vec![[0.0, 6.0], [8.0, 6.0], [12.0, 10.0]];
    let (mesh, pit) = cut_block(26.0, 10.0, line, [3.0, 9.0]);
    let clay = MaterialSpec::mohr_coulomb("clay", 2e4, 0.3, 8.0, 25.0, 0.0, 19.0)
        .with_rankine_apex(true)
        .with_drainage(Drainage::UndrainedA, None)
        .with_hydraulics([1e-9, 1e-9], [1.0, 2.0, 1e-4]);
    let mut cut = Stage::new("cut");
    cut.active_regions = Some(mesh.regions().into_iter().filter(|r| *r != pit).collect());
    let mut rest = cut.following("rest");
    rest.time = Some(StageTime { steps: 8, ..StageTime::new(3e9) });
    let mut model = weightless(mesh, clay, vec![cut]);
    model.initial = InitialStress::gravity();
    let options = SrfOptions { f_first: 1.5, growth: 1.2, tol: 0.1, ..SrfOptions::default() };
    let factor = |m: &Model| strength_reduction(m, &options, None).unwrap().factor;
    let short = factor(&model);
    model.stages.push(rest);
    let long = factor(&model);
    let rest = &mut model.stages[1];
    (rest.time, rest.drained) = (None, true);
    // After long enough it does not matter that the water took its time.
    let drained = factor(&model);
    assert!(long < short - 0.3 && (long - drained).abs() < 0.101, "{short} {long} {drained}");
}
