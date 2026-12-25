//! Curated geotechnical validation examples for TensoLyth.

use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Analysis, ElemType, Result};
use tensolyth_mesh::{
    add_beams, add_embedded_bonded_bar, add_unbonded_tendon, circle, insert_interface, rectangle,
    unstructured_mesh, unstructured_mesh_sized, DistanceSize, Domain, InterfaceSide,
};
use tensolyth_model::{
    BoltSpec, BondSlipSpec, Displacement, EdgeLoad, Fixity, HeadBC, InitialStress, InterfaceSpec,
    LinerSpec, MaterialSpec, Model, SolverSettings, Stage, StageLoad, WaterCondition,
};

pub struct ExampleEntry {
    pub id: &'static str,
    pub title: &'static str,
    pub description: &'static str,
    pub build: fn() -> Result<Model>,
}

pub const EXAMPLES: &[ExampleEntry] = &[
    ExampleEntry {
        id: "surcharge_elastic",
        title: "Elastic Surcharge Strip",
        description: "20x10 m T6 plane-strain block under 100 kPa surface surcharge.",
        build: surcharge_elastic,
    },
    ExampleEntry {
        id: "plaxis_01a_footing",
        title: "PLAXIS 01A — Rigid Circular Footing",
        description: "Axisymmetric elastic/plastic circular footing settlement & bearing benchmark.",
        build: plaxis_01a_footing,
    },
    ExampleEntry {
        id: "plaxis_bishop_slope",
        title: "PLAXIS phi-c / Bishop — 10 m Slope SRF",
        description: "Unstructured T6 Mohr-Coulomb slope with Rankine apex for SRF stability.",
        build: plaxis_bishop_slope,
    },
    ExampleEntry {
        id: "plaxis_dupuit_seepage",
        title: "PLAXIS Drain / Dupuit — Steady Seepage",
        description: "Saturated-unsaturated earth dam seepage with upstream/downstream heads and seepage face.",
        build: plaxis_dupuit_seepage,
    },
    ExampleEntry {
        id: "rs2_intro_tunnel_trench",
        title: "RS2 Introduction — Tunnel, Trench & Surface Load",
        description: "Graded T6 mesh around circular tunnel + staged surface trench & surcharge.",
        build: rs2_intro_tunnel_trench,
    },
    ExampleEntry {
        id: "rs2_b5_embedded_tieback",
        title: "RS2 B5 — Embedded Tieback Bond Transfer",
        description: "Staged sheet-pile excavation anchored with TENDON3 + BOND4 bonded-tail tieback.",
        build: rs2_b5_embedded_tieback,
    },
    ExampleEntry {
        id: "unilateral_contact",
        title: "Unilateral Normal Contact — Gap & Compression",
        description: "Two stacked blocks with frictionless unilateral contact seam (closing then opening).",
        build: unilateral_contact_block,
    },
    ExampleEntry {
        id: "lined_tunnel",
        title: "RS2-Style Circular Lined Tunnel",
        description: "Staged tunnel excavation with 40% relaxation and Timoshenko shotcrete liner.",
        build: lined_tunnel,
    },
];

pub fn surcharge_elastic() -> Result<Model> {
    let mesh = rectangle(20.0, 10.0, 16, 8, ElemType::T6)?;
    let mut materials = BTreeMap::new();
    materials.insert(
        "clay".into(),
        MaterialSpec::elastic("clay", 2e4, 0.3, 18.0),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "clay".into());

    let mut st = Stage::new("surcharge");
    st.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn: 100.0,
        qt: 0.0,
    }));

    Ok(Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![st],
        initial: InitialStress::gravity(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    })
}

pub fn plaxis_01a_footing() -> Result<Model> {
    // Axisymmetric domain r in [0, 5], y in [0, 4]; footing on r in [0, 1] at y = 4.
    let mut dom = Domain::new();
    dom.add_polygon(
        vec![[0.0, 0.0], [5.0, 0.0], [5.0, 4.0], [1.0, 4.0], [0.0, 4.0]],
        1,
        false,
        None,
        vec![
            Some("bottom".into()),
            Some("right".into()),
            Some("free_top".into()),
            Some("footing".into()),
            Some("axis".into()),
        ],
    );
    let mesh = unstructured_mesh(&dom, 0.45, ElemType::T6)?;
    let mut materials = BTreeMap::new();
    materials.insert(
        "sand".into(),
        MaterialSpec::mohr_coulomb("sand", 1.3e4, 0.3, 5.0, 30.0, 0.0, 17.0)
            .with_rankine_apex(true),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "sand".into());

    let mut st = Stage::new("footing_load");
    st.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "footing".into(),
        qn: 100.0,
        qt: 0.0,
    }));

    Ok(Model {
        analysis: Analysis::Axisymmetric,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("axis", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![st],
        initial: InitialStress::gravity(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    })
}

pub fn plaxis_bishop_slope() -> Result<Model> {
    // 10 m high 1:2 slope: toe at (10, 5), crest at (30, 15).
    let mut dom = Domain::new();
    dom.add_polygon(
        vec![
            [0.0, 0.0],
            [45.0, 0.0],
            [45.0, 15.0],
            [30.0, 15.0],
            [10.0, 5.0],
            [0.0, 5.0],
        ],
        1,
        false,
        None,
        vec![
            Some("bottom".into()),
            Some("right".into()),
            Some("crest".into()),
            Some("face".into()),
            Some("toe".into()),
            Some("left".into()),
        ],
    );
    let mesh = unstructured_mesh(&dom, 2.2, ElemType::T6)?;
    let mut materials = BTreeMap::new();
    materials.insert(
        "soil".into(),
        MaterialSpec::mohr_coulomb("soil", 1e5, 0.3, 15.0, 20.0, 0.0, 20.0)
            .with_rankine_apex(true),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "soil".into());

    Ok(Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![Stage::new("gravity_equilibrium")],
        initial: InitialStress::gravity(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    })
}

pub fn plaxis_dupuit_seepage() -> Result<Model> {
    let mesh = rectangle(20.0, 10.0, 16, 8, ElemType::T6)?;
    let mut materials = BTreeMap::new();
    materials.insert(
        "dam".into(),
        MaterialSpec::elastic("dam", 2e4, 0.3, 18.0)
            .with_gamma_sat(20.0)
            .with_hydraulics([1e-5, 1e-5], [1.0, 2.0, 1e-4]),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "dam".into());

    let mut st = Stage::new("steady_seepage");
    st.water = WaterCondition::seepage(
        vec![
            HeadBC {
                node_set: "left".into(),
                head: 9.0,
            },
            HeadBC {
                node_set: "right".into(),
                head: 3.0,
            },
        ],
        Vec::new(),
        Vec::new(),
    )?;

    Ok(Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![st],
        initial: InitialStress::none(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    })
}

pub fn lined_tunnel() -> Result<Model> {
    let mut dom = Domain::new();
    dom.add_polygon(
        vec![[-20.0, -20.0], [20.0, -20.0], [20.0, 20.0], [-20.0, 20.0]],
        1,
        false,
        None,
        vec![
            Some("bottom".into()),
            Some("right".into()),
            Some("top".into()),
            Some("left".into()),
        ],
    );
    dom.add_polygon(circle(0.0, 0.0, 3.0, 24), 2, false, Some("tunnel".into()), Vec::new());
    let mesh = unstructured_mesh(&dom, 2.2, ElemType::T6)?;
    let mesh = add_beams(&mesh, "tunnel", "shotcrete")?;

    let mut materials = BTreeMap::new();
    materials.insert(
        "rock".into(),
        MaterialSpec::mohr_coulomb("rock", 5e5, 0.25, 250.0, 32.0, 0.0, 24.0)
            .with_rankine_apex(true),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "rock".into());
    region_material.insert(2, "rock".into());

    let mut liners = BTreeMap::new();
    liners.insert(
        "shotcrete".into(),
        LinerSpec {
            name: "shotcrete".into(),
            e: 2.5e7,
            nu: 0.2,
            a: 0.25,
            i: 0.25_f64.powi(3) / 12.0,
            a_s: (5.0 / 6.0) * 0.25,
            unit_weight: 24.0,
            shotcrete_ea: 0.0,
            shotcrete_ei: 0.0,
            initial_capacity_percent: 100.0,
            section: None,
            permeable: false,
        },
    );

    let mut st1 = Stage::new("relax_40pct");
    st1.active_regions = Some(BTreeSet::from([1]));
    st1.load_split = 0.4;

    let mut st2 = Stage::new("install_liner");
    st2.active_regions = Some(BTreeSet::from([1]));
    st2.active_structures = BTreeSet::from(["shotcrete".into()]);

    Ok(Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("top", false, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![st1, st2],
        initial: InitialStress::constant_field([-2000.0, -3000.0, -2500.0, 0.0], false),
        settings: SolverSettings::default(),
        liners,
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    })
}

pub fn rs2_intro_tunnel_trench() -> Result<Model> {
    let ring = circle(0.0, -12.0, 3.0, 28);
    let mut dom = Domain::new();
    dom.add_polygon(
        vec![[-25.0, -30.0], [25.0, -30.0], [25.0, 0.0], [-25.0, 0.0]],
        1,
        false,
        None,
        vec![
            Some("bottom".into()),
            Some("right".into()),
            Some("top".into()),
            Some("left".into()),
        ],
    );
    dom.add_polygon(
        vec![[-4.0, -4.0], [4.0, -4.0], [4.0, 0.0], [-4.0, 0.0]],
        2,
        false,
        Some("trench".into()),
        Vec::new(),
    );
    dom.add_polygon(ring.clone(), 3, false, Some("tunnel".into()), Vec::new());

    let sz = DistanceSize::new(0.8, 3.5, 1.3, &[(&ring, true)], Vec::new())?;
    let mesh = unstructured_mesh_sized(&dom, &sz, ElemType::T6)?;

    let mut materials = BTreeMap::new();
    materials.insert(
        "rock".into(),
        MaterialSpec::mohr_coulomb("rock", 2e5, 0.25, 120.0, 30.0, 0.0, 22.0)
            .with_rankine_apex(true),
    );
    let mut region_material = BTreeMap::new();
    for r in [1, 2, 3] {
        region_material.insert(r, "rock".into());
    }

    let mut st1 = Stage::new("excavate_tunnel");
    st1.active_regions = Some(BTreeSet::from([1, 2]));
    let mut st2 = Stage::new("excavate_trench");
    st2.active_regions = Some(BTreeSet::from([1]));

    Ok(Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![st1, st2],
        initial: InitialStress::gravity(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    })
}

pub fn rs2_b5_embedded_tieback() -> Result<Model> {
    let mut dom = Domain::new();
    dom.add_polygon(
        vec![[0.0, 0.0], [20.0, 0.0], [20.0, 12.0], [0.0, 12.0]],
        1,
        false,
        None,
        vec![
            Some("bottom".into()),
            Some("right".into()),
            Some("top".into()),
            Some("left".into()),
        ],
    );
    dom.add_polygon(
        vec![[0.0, 8.0], [8.0, 8.0], [8.0, 12.0], [0.0, 12.0]],
        2,
        false,
        Some("excavation".into()),
        Vec::new(),
    );
    dom.add_line(vec![[8.0, 12.0], [8.0, 3.0]], "wall");
    dom.add_line(vec![[12.0, 8.0], [17.0, 6.0]], "bonded_tail");

    let mesh = unstructured_mesh(&dom, 1.5, ElemType::T6)?;
    let mesh = add_beams(&mesh, "wall", "wall")?;
    let mesh = add_embedded_bonded_bar(&mesh, "bonded_tail", "bonded_tail")?;

    // Find wall head node closest to (8, 10) and tail start node closest to (12, 8).
    let head_node = mesh
        .coords
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            (a[0] - 8.0)
                .hypot(a[1] - 10.0)
                .total_cmp(&(b[0] - 8.0).hypot(b[1] - 10.0))
        })
        .map(|(i, _)| i)
        .unwrap_or(0);
    // Find first BOND4 element's (host0, slip0).
    let (tail_host, tail_slip) = mesh
        .blocks
        .iter()
        .find(|b| b.etype == ElemType::Bond4)
        .map(|b| {
            let el = b.elem(0);
            (el[0], el[2])
        })
        .unwrap_or((head_node + 1, head_node + 1));
    let mesh = add_unbonded_tendon(&mesh, head_node, tail_host, tail_slip, "tendon")?;

    let mut materials = BTreeMap::new();
    materials.insert(
        "sand".into(),
        MaterialSpec::mohr_coulomb("sand", 4e4, 0.3, 15.0, 30.0, 0.0, 19.0)
            .with_rankine_apex(true),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "sand".into());
    region_material.insert(2, "sand".into());

    let mut liners = BTreeMap::new();
    liners.insert(
        "wall".into(),
        LinerSpec {
            name: "wall".into(),
            e: 3e7,
            nu: 0.2,
            a: 0.4,
            i: 0.4_f64.powi(3) / 12.0,
            a_s: (5.0 / 6.0) * 0.4,
            unit_weight: 24.0,
            shotcrete_ea: 0.0,
            shotcrete_ei: 0.0,
            initial_capacity_percent: 100.0,
            section: None,
            permeable: false,
        },
    );
    let mut bolts = BTreeMap::new();
    bolts.insert(
        "bonded_tail".into(),
        BoltSpec {
            name: "bonded_tail".into(),
            ea: 1e5,
            t_yield: 500.0,
            pretension: 0.0,
            spacing_out_of_plane: 2.0,
            bond: Some(BondSlipSpec {
                name: "grout".into(),
                stiffness: 5e4,
                strength: 120.0,
            }),
        },
    );
    bolts.insert(
        "tendon".into(),
        BoltSpec {
            name: "tendon".into(),
            ea: 1e5,
            t_yield: 500.0,
            pretension: 80.0,
            spacing_out_of_plane: 2.0,
            bond: None,
        },
    );

    let mut st1 = Stage::new("install_wall_and_anchor");
    st1.active_regions = Some(BTreeSet::from([1, 2]));
    st1.active_structures = BTreeSet::from(["wall".into(), "bonded_tail".into(), "tendon".into()]);

    let mut st2 = Stage::new("excavate_front");
    st2.active_regions = Some(BTreeSet::from([1]));
    st2.active_structures = BTreeSet::from(["wall".into(), "bonded_tail".into(), "tendon".into()]);

    Ok(Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![st1, st2],
        initial: InitialStress::gravity(),
        settings: SolverSettings::default(),
        liners,
        bolts,
        interfaces: BTreeMap::new(),
    })
}

pub fn unilateral_contact_block() -> Result<Model> {
    let mut mesh = rectangle(4.0, 4.0, 4, 4, ElemType::T3)?;
    // Horizontal midline y = 2.0 edges for unilateral contact seam.
    let mid_nodes: Vec<usize> = (0..mesh.nn())
        .filter(|&i| (mesh.coords[i][1] - 2.0).abs() < 1e-9)
        .collect();
    let mut seam_edges = Vec::new();
    for w in mid_nodes.windows(2) {
        seam_edges.push(vec![w[0], w[1]]);
    }
    mesh.edge_sets.insert("seam".into(), seam_edges);
    let mesh = insert_interface(&mesh, "seam", "contact_seam", InterfaceSide::Left)?;

    let mut materials = BTreeMap::new();
    materials.insert("block".into(), MaterialSpec::elastic("block", 1e5, 0.25, 0.0));
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "block".into());

    let mut interfaces = BTreeMap::new();
    interfaces.insert(
        "contact_seam".into(),
        InterfaceSpec::unilateral_normal("contact_seam", 1e7, 0.0),
    );

    let mut st1 = Stage::new("compress_close");
    st1.active_structures = BTreeSet::from(["contact_seam".into()]);
    st1.displacements.push(Displacement {
        node_set: "top".into(),
        ux: None,
        uy: Some(-0.01),
    });

    let mut st2 = Stage::new("lift_open");
    st2.active_structures = BTreeSet::from(["contact_seam".into()]);
    st2.displacements.push(Displacement {
        node_set: "top".into(),
        ux: None,
        uy: Some(0.005),
    });

    Ok(Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![st1, st2],
        initial: InitialStress::none(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces,
    })
}
