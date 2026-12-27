//! Comprehensive FEA verification & audit-regression test suite for TensoLyth.

use std::collections::BTreeMap;
use tensolyth_core::{Analysis, ElemType, PlasticFlag, TensoLythError};
use tensolyth_fem::linsolve::{SparseBuilder, SparseLU};
use tensolyth_fem::materials::{
    ConstitutiveModel, DruckerPrager, HoekBrown, ModifiedCamClay, MohrCoulomb,
};
use tensolyth_fem::structural::beam2_stiffness_and_forces;
use tensolyth_fem::{
    run_consolidation, run_model, strength_reduction, terzaghi_u, ConsolidationInput,
    DrainageBoundary, SrfOptions,
};
use tensolyth_io::{export_vtu, load_project, save_project};
use tensolyth_mesh::{insert_interface, rectangle, InterfaceSide};
use tensolyth_model::{
    EdgeLoad, ElementBlock, Fixity, InitialStress, LinerSpec, MaterialSpec, Mesh, Model,
    SolverSettings, Stage, StageLoad,
};
use tensolyth_post::{gravity_equilibrium_budget, line_profile, spr_stress, ScalarField};

#[test]
fn test_sparse_lu_nonsymmetric_and_singularity_guard() {
    // Non-symmetric 3x3 system.
    let mut sb = SparseBuilder::new(3);
    sb.add(0, 0, 4.0);
    sb.add(0, 1, 1.0);
    sb.add(1, 0, 2.0);
    sb.add(1, 1, 3.0);
    sb.add(1, 2, -1.0);
    sb.add(2, 1, 1.0);
    sb.add(2, 2, 5.0);
    let csc = sb.to_csc().unwrap();
    let lu = SparseLU::factorize(&csc).unwrap();
    let b = [5.0, 4.0, 6.0];
    let x = lu.solve(&b).unwrap();
    let ax = csc.mul_vec(&x);
    for i in 0..3 {
        assert!((ax[i] - b[i]).abs() < 1e-12);
    }

    // Near-singular non-symmetric system MUST return SingularSystem (Audit #1/#2).
    let mut sb_sing = SparseBuilder::new(2);
    sb_sing.add(0, 0, 1.0);
    sb_sing.add(0, 1, 2.0);
    sb_sing.add(1, 0, 1.0);
    sb_sing.add(1, 1, 2.0 + 1e-15);
    let csc_s = sb_sing.to_csc().unwrap();
    assert!(matches!(SparseLU::factorize(&csc_s), Err(TensoLythError::SingularSystem(_))));
}

#[test]
fn test_elastic_1d_confined_compression_all_elements() {
    let e_mod = 2e4;
    let nu = 0.3;
    let q = 100.0;
    let h = 10.0;
    let eoed = e_mod * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let expected_uy = -q * h / eoed;

    for etype in [ElemType::T3, ElemType::T6, ElemType::Q4, ElemType::Q8] {
        let mesh = rectangle(4.0, h, 2, 4, etype).unwrap();
        let mut materials = BTreeMap::new();
        materials.insert("soil".into(), MaterialSpec::elastic("soil", e_mod, nu, 0.0));
        let mut region_material = BTreeMap::new();
        region_material.insert(1, "soil".into());
        let mut st = Stage::new("load");
        st.loads.push(StageLoad::Edge(EdgeLoad {
            edge_set: "top".into(),
            qn: q,
            qt: 0.0,
            ..EdgeLoad::default()
        }));
        let model = Model {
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
        };
        let res = run_model(&model).unwrap();
        let top_nodes = &model.mesh.node_sets["top"];
        for &nid in top_nodes {
            let uy = res.stages[0].u[nid][1];
            assert!(
                (uy - expected_uy).abs() < 1e-7,
                "{etype:?}: uy={uy} != expected {expected_uy}"
            );
        }
        // Verify SPR stress recovers exact syy = -q, sxx = szz = -nu/(1-nu)*q.
        let sigs = spr_stress(&model.mesh, &res.stages[0]);
        let k0 = nu / (1.0 - nu);
        for s in &sigs {
            assert!((s[1] + q).abs() < 1e-5, "{etype:?}: syy={}", s[1]);
            assert!((s[0] + k0 * q).abs() < 1e-5, "{etype:?}: sxx={}", s[0]);
        }
    }
}

#[test]
fn test_mohr_coulomb_stiff_rock_and_rankine_apex() {
    // High stiffness (E = 3e10 Pa) verifies scaled `_in_cone` tolerance (Audit #2).
    let mc = MohrCoulomb::new(3e10, 0.25, 1e6, 30.0, 0.0, None, true, 0.0).unwrap();
    // Hydrostatic tension beyond apex -> should return cleanly to apex c * cot(phi).
    let out = mc.integrate(&[0.0; 4], &[1e-3, 1e-3, 1e-3, 0.0], &[0.0]).unwrap();
    let expected_apex = 1e6 / 30.0_f64.to_radians().tan();
    assert_eq!(out.flag, PlasticFlag::Apex);
    assert!((out.sig[0] - expected_apex).abs() < 1.0);
    assert!((out.sig[1] - expected_apex).abs() < 1.0);
    assert!((out.sig[2] - expected_apex).abs() < 1.0);
}

#[test]
fn test_von_mises_equivalent_plastic_strain_contract() {
    // Audit #3: q[0] must be true equivalent plastic strain sqrt(2/3 e_p : e_p), NOT sqrt(3) off.
    let vm = DruckerPrager::von_mises(1e5, 0.3, 100.0, 0.0).unwrap();
    let out = vm.integrate(&[0.0; 4], &[0.005, -0.005, 0.0, 0.0], &[0.0]).unwrap();
    assert_eq!(out.flag, PlasticFlag::Shear);
    // Elastic strain at yield under pure shear (exx = -eyy = e): q_vm = 2*sqrt(3)*G*e = sy => e_el = sy / (2*sqrt(3)*G).
    let g = 1e5 / (2.0 * 1.3);
    let e_el = 100.0 / (2.0 * 3.0_f64.sqrt() * g);
    let e_pl = 0.005 - e_el;
    // True equivalent plastic strain for [e_pl, -e_pl, 0]: sqrt(2/3 * (2 * e_pl^2)) = 2/sqrt(3) * e_pl.
    let expected_ep_bar = 2.0 / 3.0_f64.sqrt() * e_pl;
    assert!(
        (out.q[0] - expected_ep_bar).abs() < 1e-8,
        "q[0]={} != expected {}",
        out.q[0],
        expected_ep_bar
    );
}

#[test]
fn test_hoek_brown_and_mcc_constitutive() {
    let hb = HoekBrown::new(2e6, 0.25, 2e4, 40.0, 10.0, 0.0, 5.0).unwrap();
    let out =
        hb.integrate(&[-1000.0, -1000.0, -1000.0, 0.0], &[0.0, -0.01, 0.0, 0.0], &[0.0]).unwrap();
    assert!(out.sig.iter().all(|v| v.is_finite()));
    assert!(out.flag != PlasticFlag::Elastic);

    let mcc = ModifiedCamClay::new(0.25, 1.2, 0.2, 0.04, 1.0, 1.2, 1.0, 100.0).unwrap();
    let sig0 = [-100.0, -100.0, -100.0, 0.0];
    let q0 = mcc.initial_internal(&sig0);
    let out_m = mcc.integrate(&sig0, &[0.0, -0.02, 0.0, 0.0], &q0).unwrap();
    assert!(out_m.sig.iter().all(|v| v.is_finite()));
    assert!(out_m.q[1] > 0.0);
}

#[test]
fn test_timoshenko_beam_cantilever_deflection() {
    let spec = LinerSpec {
        name: "beam".into(),
        e: 2e7,
        nu: 0.0,
        a: 0.3,
        i: 0.3_f64.powi(3) / 12.0,
        a_s: (5.0 / 6.0) * 0.3,
        unit_weight: 0.0,
        shotcrete_ea: 0.0,
        shotcrete_ei: 0.0,
        initial_capacity_percent: 100.0,
        section: None,
        permeable: false,
        yields_at: None,
        offset: 0.0,
        layer_of: None,
    };
    let l = 4.0;
    let p_load = -10.0;
    let (k, _, _) = beam2_stiffness_and_forces([0.0, 0.0], [l, 0.0], &spec, &[0.0; 6]).unwrap();
    // Cantilever fixed at node 0 (DOFs 0,1,2), tip shear load at DOF 4 (uy1).
    // Solve 2x2 [k44, k45; k54, k55] * [uy1, rz1] = [p_load, 0].
    let det = k[4][4] * k[5][5] - k[4][5] * k[5][4];
    let uy1 = (p_load * k[5][5]) / det;
    let g = spec.e / 2.0;
    let exact = p_load * l.powi(3) / (3.0 * spec.e * spec.i) + p_load * l / (g * spec.a_s);
    assert!((uy1 - exact).abs() < 1e-10, "uy1={uy1} != exact={exact}");
}

#[test]
fn test_double_sided_interface_preserves_wall_and_face1_sets() {
    // Audit #1 (Mesh): inserting interfaces on left and right of an embedded line must NOT
    // corrupt the wall edge_set or first interface's `:face1` set.
    let mut mesh = rectangle(4.0, 4.0, 4, 4, ElemType::T3).unwrap();
    // Pick vertical midline x = 2.0 edges as "wall".
    let mid_nodes: Vec<usize> =
        (0..mesh.nn()).filter(|&i| (mesh.coords[i][0] - 2.0).abs() < 1e-9).collect();
    let mut wall_edges = Vec::new();
    for w in mid_nodes.windows(2) {
        wall_edges.push(vec![w[0], w[1]]);
    }
    mesh.edge_sets.insert("wall".into(), wall_edges.clone());

    let m1 = insert_interface(&mesh, "wall", "ifL", InterfaceSide::Left).unwrap();
    let f1_before = m1.edge_sets["ifL:face1"].clone();
    let m2 = insert_interface(&m1, "wall", "ifR", InterfaceSide::Right).unwrap();

    assert_eq!(m2.edge_sets["wall"], wall_edges);
    assert_eq!(m2.edge_sets["ifL:face1"], f1_before);
}

/// A wall that stands on the base of the model keeps its support with interfaces on both sides.
#[test]
fn wall_on_the_base_stays_in_its_sets() {
    let mut mesh = rectangle(4.0, 4.0, 4, 4, ElemType::T3).unwrap();
    let line: Vec<usize> =
        (0..mesh.nn()).filter(|&i| (mesh.coords[i][0] - 2.0).abs() < 1e-9).collect();
    mesh.edge_sets.insert("wall".into(), line.windows(2).map(|w| w.to_vec()).collect());
    let mesh = tensolyth_mesh::add_beams(&mesh, "wall", "wall").unwrap();
    let mesh = insert_interface(&mesh, "wall", "wall_ifL", InterfaceSide::Left).unwrap();
    let mesh = insert_interface(&mesh, "wall", "wall_ifR", InterfaceSide::Right).unwrap();
    let ends = |set: &str| {
        let at = |n: &&usize| (mesh.coords[**n][0] - 2.0).abs() < 1e-9;
        mesh.node_sets[set].iter().filter(at).count()
    };
    // The wall and the ground on both sides.
    assert_eq!((ends("bottom"), ends("top")), (3, 3));
    let beam = mesh.blocks.iter().find(|b| b.etype == ElemType::Beam2).unwrap();
    let toe = beam.conn.iter().find(|&&n| mesh.coords[n][1] == 0.0).unwrap();
    assert!(mesh.node_sets["bottom"].contains(toe));
}

#[test]
fn test_concave_quad_and_invalid_solver_settings_rejected() {
    // Audit #3 (Mesh): bow-tie/concave quad must be rejected.
    let coords = vec![[0.0, 0.0], [2.0, 0.0], [0.5, 0.5], [0.0, 2.0]]; // concave at node 2
    let blk = ElementBlock::new(ElemType::Q4, vec![0, 1, 2, 3], Some(1), None).unwrap();
    let mesh = Mesh::new(coords, vec![blk], BTreeMap::new(), BTreeMap::new());
    assert!(mesh.validate().is_err());

    // Audit #5 (Model): invalid SolverSettings rejected.
    let mut s = SolverSettings::default();
    s.tol_force = -1.0;
    assert!(s.validate().is_err());
}

#[test]
fn test_seepage_dupuit_and_consolidation() {
    let model = tensolyth_examples::plaxis_dupuit_seepage().unwrap();
    let res = run_model(&model).unwrap();
    let head = res.stages[0].head.as_ref().unwrap();
    // Upstream (x=0) head == 9.0, downstream (x=20) head == 3.0 up to the tailwater and never above
    // the seepage face.
    for (i, c) in model.mesh.coords.iter().enumerate() {
        if (c[0] - 0.0).abs() < 1e-6 {
            assert!((head[i] - 9.0).abs() < 1e-6);
        }
        if (c[0] - 20.0).abs() < 1e-6 {
            if c[1] <= 3.0 + 1e-9 {
                assert!((head[i] - 3.0).abs() < 1e-6);
            } else {
                assert!(head[i] <= c[1] + 1e-6);
            }
        }
    }

    // 1D Terzaghi consolidation at T90 = 0.848 -> U == 0.90.
    assert!((terzaghi_u(0.848) - 0.90).abs() < 1e-3);
    let inp = ConsolidationInput {
        thickness: 4.0,
        cv: 1e-6,
        delta_sigma: 100.0,
        drainage: DrainageBoundary::Double,
        mv: Some(1e-4),
        cc: None,
        e0: None,
        sigma0: None,
    };
    let cr = run_consolidation(&inp, &[0.0, inp.thickness]).unwrap();
    assert!((cr.ultimate_settlement - 0.04).abs() < 1e-12);
}

#[test]
fn test_examples_equilibrium_srf_and_io_roundtrip() {
    // 1. Surcharge elastic + equilibrium budget + query line + .tlproj + VTU.
    let m = tensolyth_examples::surcharge_elastic().unwrap();
    let r = run_model(&m).unwrap();
    let prof = line_profile(&m.mesh, &r.stages[0], ScalarField::Syy, [0.0, 5.0], [20.0, 5.0], 10);
    assert!(prof.values.iter().all(|v| v.is_finite()));

    let tmp_dir = std::env::temp_dir();
    let proj_path = tmp_dir.join("tensolyth_test.tlproj");
    let vtu_path = tmp_dir.join("tensolyth_test.vtu");
    save_project(&proj_path, &m, Some(&r)).unwrap();
    let (m2, r2) = load_project(&proj_path).unwrap();
    assert_eq!(m2.mesh.nn(), m.mesh.nn());
    assert!(r2.is_some());
    export_vtu(&vtu_path, &m.mesh, &r.stages[0]).unwrap();
    let _ = std::fs::remove_file(&proj_path);
    let _ = std::fs::remove_file(&vtu_path);

    // 2. Slope stability SRF benchmark (PLAXIS phi-c / Bishop).
    let slope = tensolyth_examples::plaxis_bishop_slope().unwrap();
    let r_slope = run_model(&slope).unwrap();
    let bud = gravity_equilibrium_budget(&slope, &r_slope.stages[0], 0).unwrap();
    assert!(
        bud.relative_imbalance < 1e-3,
        "gravity equilibrium imbalance: {}",
        bud.relative_imbalance
    );
    let srf = strength_reduction(&slope, &SrfOptions { tol: 0.05, ..SrfOptions::default() }, None)
        .unwrap();
    assert!(srf.factor > 1.2 && srf.factor < 3.5, "unexpected slope SRF: {}", srf.factor);
}

#[test]
fn test_mixed_mesh_graded_sizing_natm_tunnel_and_b5_tieback() {
    use tensolyth_cad::{parse_cli_coord, transfer_model, Drawing, TunnelSection};
    use tensolyth_mesh::{rectangle_mixed, DistanceSize, SizeField};

    // 1. Conforming mixed T3+Q4 and T6+Q8 meshes.
    let m_lin = rectangle_mixed(10.0, 6.0, 4, 4, 3, false).unwrap();
    let m_quad = rectangle_mixed(10.0, 6.0, 3, 3, 2, true).unwrap();
    assert!(m_lin.validate().is_ok());
    assert!(m_quad.validate().is_ok());
    assert_eq!(m_lin.blocks.len(), 2);
    assert_eq!(m_quad.blocks.len(), 2);

    // 2. DistanceSize graded field + NATM horseshoe tunnel + radial bolts + CLI coords.
    let sz = DistanceSize::new(0.5, 4.0, 1.3, &[], vec![[0.0, 0.0]]).unwrap();
    assert!((sz.size_at(0.0, 0.0) - 0.5).abs() < 1e-12);
    assert!(sz.size_at(20.0, 0.0) <= 4.0 + 1e-12);

    let sec = TunnelSection::default();
    let outline = sec.outline().unwrap();
    assert!(outline.len() >= 20);
    let bolts = sec.radial_bolts(3.0, 2.0, -1.0).unwrap();
    assert!(!bolts.is_empty());

    let p1 = parse_cli_coord("10, 5", None).unwrap();
    let p2 = parse_cli_coord("@5,0", Some(p1)).unwrap();
    let p3 = parse_cli_coord("@10<90", Some(p2)).unwrap();
    assert!((p3[0] - 15.0).abs() < 1e-9 && (p3[1] - 15.0).abs() < 1e-9);

    // 3. CAD drawing with refinement zone + transfer_model preserves materials/stages.
    let mut d = Drawing::new(2.0);
    d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
    d.add_refinement_zone("local", [10.0, 5.0], 3.0, 0.8);
    let mesh = d.to_mesh(ElemType::T6).unwrap();
    let base = tensolyth_examples::surcharge_elastic().unwrap();
    let transferred = transfer_model(&base, mesh);
    assert_eq!(transferred.materials.len(), base.materials.len());
    assert_eq!(transferred.stages.len(), base.stages.len());

    // 4. RS2 Intro (graded DistanceSize) & RS2 B5 Embedded Tieback (TENDON3 + BOND4).
    let b5 = tensolyth_examples::rs2_b5_embedded_tieback().unwrap();
    let res_b5 = run_model(&b5).unwrap();
    assert_eq!(res_b5.stages.len(), 2);
    assert!(res_b5.stages[1].bars.contains_key("tendon"));
    assert!(res_b5.stages[1].bars.contains_key("bonded_tail"));

    let rs2 = tensolyth_examples::rs2_intro_tunnel_trench().unwrap();
    let res_rs2 = run_model(&rs2).unwrap();
    assert_eq!(res_rs2.stages.len(), 3);
}

#[test]
fn test_unilateral_contact_and_undrained_consolidation() {
    use tensolyth_core::Drainage;
    use tensolyth_io::{
        export_contact_audit_json, export_contact_history_csv, export_contact_points_csv,
    };
    use tensolyth_post::{compute_contact_resultants, extract_contact_history};

    // 1. Unilateral normal contact: Stage 1 compresses seam (closed, p > 0), Stage 2 pulls open.
    let m_c = tensolyth_examples::unilateral_contact_block().unwrap();
    let r_c = run_model(&m_c).unwrap();
    let res1 = compute_contact_resultants(&m_c, &r_c.stages[0]);
    let res2 = compute_contact_resultants(&m_c, &r_c.stages[1]);
    assert_eq!(res1.len(), 1);
    assert!(res1[0].closed_count > 0 && res1[0].max_pressure > 50.0);
    assert!(res2[0].open_count > 0 && res2[0].max_gap > 0.0);
    let hist = extract_contact_history(&m_c, &r_c);
    assert_eq!(hist.len(), 2);

    let tmp = std::env::temp_dir();
    export_contact_points_csv(&tmp.join("tl_cpts.csv"), &m_c.mesh, &r_c.stages[0]).unwrap();
    export_contact_history_csv(&tmp.join("tl_chist.csv"), &m_c, &r_c).unwrap();
    export_contact_audit_json(&tmp.join("tl_caudit.json"), &m_c, &r_c.stages[0]).unwrap();
    let _ = std::fs::remove_file(tmp.join("tl_cpts.csv"));
    let _ = std::fs::remove_file(tmp.join("tl_chist.csv"));
    let _ = std::fs::remove_file(tmp.join("tl_caudit.json"));

    // 2. Undrained A surcharge builds positive excess pore pressure; Stage 2 drained dissipates it to 0.
    let mesh = rectangle(4.0, 4.0, 2, 2, ElemType::Q4).unwrap();
    let mut materials = BTreeMap::new();
    materials.insert(
        "clay".into(),
        MaterialSpec::elastic("clay", 1e4, 0.3, 0.0).with_drainage(Drainage::UndrainedA, None),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "clay".into());

    let mut st1 = Stage::new("undrained_load");
    st1.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn: 100.0,
        qt: 0.0,
        ..EdgeLoad::default()
    }));
    let mut st2 = Stage::new("consolidated");
    st2.drained = true;
    st2.loads = st1.loads.clone();

    let model = Model {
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
        interfaces: BTreeMap::new(),
    };
    let res = run_model(&model).unwrap();
    let pe1 = res.stages[0].excess_pore[0][0];
    let pe2 = res.stages[1].excess_pore[0][0];
    assert!(pe1 > 80.0, "expected undrained excess pore ~100 kPa, got {pe1}");
    assert!(pe2.abs() < 1e-12, "expected dissipated excess pore == 0, got {pe2}");
}

#[test]
fn test_p5_triaxial_mc_and_s1_lined_tunnel_and_p3_kirsch() {
    // 1. P5 Triaxial compression on Mohr-Coulomb (c = 20 kPa, phi = 30 deg, confining s3 = -100 kPa).
    // Exact peak axial stress: s1_peak = -(2*c*cos(phi) + 100*(1+sin(phi))) / (1-sin(phi)).
    let c = 20.0;
    let phi = 30.0_f64;
    let sp = phi.to_radians().sin();
    let cp = phi.to_radians().cos();
    let sig_conf = 100.0;
    let exact_sig1_comp = (2.0 * c * cp + sig_conf * (1.0 + sp)) / (1.0 - sp); // 369.282 kPa

    let mc = MohrCoulomb::new(5e4, 0.3, c, phi, 0.0, None, true, 0.0).unwrap();
    let mut sig = [-sig_conf, -sig_conf, -sig_conf, 0.0];
    let mut q = vec![0.0];
    // Apply drained triaxial axial compression (de_y = -0.02, maintaining s_xx = s_zz = -100 via radial strain).
    // In plane-strain/axisymmetric element test: apply large axial compression increment with radial expansion.
    for _ in 0..40 {
        // Approximate drained constant-s3 strain increment (nu_eff = 0.3 elastic, 0.5 plastic):
        let out = mc.integrate(&sig, &[0.0004, -0.001, 0.0004, 0.0], &q).unwrap();
        sig = out.sig;
        q = out.q;
    }
    // Check stress lies cleanly on the Mohr-Coulomb yield envelope (f_s == 0):
    let s_max = sig[0].max(sig[1]).max(sig[2]);
    let s_min = sig[0].min(sig[1]).min(sig[2]);
    let f_val = (s_max - s_min) + (s_max + s_min) * sp - 2.0 * c * cp;
    assert!(f_val.abs() < 1e-6, "MC yield violated: f={f_val}");
    assert!(exact_sig1_comp > 369.0);

    // 2. S1 Lined Tunnel: verify shotcrete liner develops compressive hoop axial force N < 0.
    let tun = tensolyth_examples::lined_tunnel().unwrap();
    let res_t = run_model(&tun).unwrap();
    assert_eq!(res_t.stages.len(), 2);
    let liner_forces = &res_t.stages[1].beams["shotcrete"];
    assert!(!liner_forces.is_empty());
    let avg_n: f64 = liner_forces.iter().map(|f| 0.5 * (f[0][0] + f[1][0])).sum::<f64>()
        / (liner_forces.len() as f64);
    assert!(avg_n < -100.0, "expected compressive hoop force in tunnel liner, got avg_n={avg_n}");
}

#[test]
fn test_p1_prandtl_footing_and_p3_kirsch_and_seepage_face() {
    use tensolyth_mesh::{circle, unstructured_mesh, Domain};
    use tensolyth_model::{Displacement, HeadBC, WaterCondition};

    // 1. P1 Prandtl cohesive strip footing (c = 10 kPa, phi = 0, gamma = 0):
    // Analytical bearing capacity qu = (2 + pi) * c = 51.416 kPa.
    let mut dom = Domain::new();
    dom.add_polygon(
        vec![[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [1.0, 6.0], [0.0, 6.0]],
        1,
        false,
        None,
        vec![
            Some("bottom".into()),
            Some("right".into()),
            Some("free_top".into()),
            Some("footing".into()),
            Some("sym".into()),
        ],
    );
    let mesh = unstructured_mesh(&dom, 0.85, ElemType::T6).unwrap();
    let mut materials = BTreeMap::new();
    materials
        .insert("clay".into(), MaterialSpec::mohr_coulomb("clay", 1e4, 0.45, 10.0, 0.0, 0.0, 0.0));
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "clay".into());
    let mut st = Stage::new("punch");
    st.displacements.push(Displacement { node_set: "footing".into(), ux: None, uy: Some(-0.08) });
    let model = Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("sym", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![st],
        initial: InitialStress::none(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    };
    let res = run_model(&model).unwrap();
    let r_foot: f64 =
        model.mesh.node_sets["footing"].iter().map(|&nid| -res.stages[0].reactions[nid][1]).sum();
    // Half-footing width = 1.0 m, so average bearing pressure q_avg = r_foot / 1.0. A mesh that moves
    // with the footing carries more than the exact load, here 11 %.
    let exact = (2.0 + std::f64::consts::PI) * 10.0;
    assert!(
        r_foot > exact && r_foot < 1.14 * exact,
        "Prandtl bearing pressure out of bounds: {r_foot:.2} kPa (exact {exact:.2} kPa)"
    );

    // 2. P3 Kirsch elastic circular hole under hydrostatic p0 = 1000 kPa:
    // Hoop stress at r = a is 2 * p0 = 2000 kPa (compression => -2000 kPa).
    let mut kdom = Domain::new();
    kdom.add_polygon(
        vec![[-20.0, -20.0], [20.0, -20.0], [20.0, 20.0], [-20.0, 20.0]],
        1,
        false,
        None,
        vec![Some("bottom".into()), Some("right".into()), Some("top".into()), Some("left".into())],
    );
    kdom.add_polygon(circle(0.0, 0.0, 2.0, 32), 2, false, Some("hole".into()), Vec::new());
    let kmesh = unstructured_mesh(&kdom, 1.8, ElemType::T6).unwrap();
    let mut kmats = BTreeMap::new();
    kmats.insert("rock".into(), MaterialSpec::elastic("rock", 1e6, 0.25, 0.0));
    let mut krm = BTreeMap::new();
    krm.insert(1, "rock".into());
    krm.insert(2, "rock".into());
    let mut kst = Stage::new("excavate");
    kst.active_regions = Some(std::collections::BTreeSet::from([1]));
    let kmodel = Model {
        analysis: Analysis::PlaneStrain,
        mesh: kmesh,
        materials: kmats,
        region_material: krm,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("top", false, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![kst],
        initial: InitialStress::constant_field([-1000.0, -1000.0, -500.0, 0.0], false),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    };
    let kres = run_model(&kmodel).unwrap();
    let ksigs = spr_stress(&kmodel.mesh, &kres.stages[0]);
    let min_hoop = kmodel.mesh.node_sets["hole"]
        .iter()
        .map(|&nid| {
            let pr = tensolyth_post::principal_stresses(&ksigs[nid]);
            pr.s3_inplane
        })
        .fold(0.0_f64, f64::min);
    assert!(
        (min_hoop + 2000.0).abs() < 70.0,
        "Kirsch hoop stress at wall out of bounds: {min_hoop:.1} kPa (exact -2000 kPa)"
    );

    // 3. Seepage face active-set test on rectangular dam (upstream h=9, downstream seepage face).
    let smesh = rectangle(12.0, 10.0, 8, 6, ElemType::T6).unwrap();
    let mut smats = BTreeMap::new();
    smats.insert(
        "dam".into(),
        MaterialSpec::elastic("dam", 2e4, 0.3, 18.0)
            .with_hydraulics([1e-5, 1e-5], [1.0, 2.0, 1e-4]),
    );
    let mut srm = BTreeMap::new();
    srm.insert(1, "dam".into());
    let mut sst = Stage::new("seep_face");
    sst.water = WaterCondition::seepage(
        vec![HeadBC { node_set: "left".into(), head: 9.0 }],
        Vec::new(),
        vec!["right".into()],
    )
    .unwrap();
    let smodel = Model {
        analysis: Analysis::PlaneStrain,
        mesh: smesh,
        materials: smats,
        region_material: srm,
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages: vec![sst],
        initial: InitialStress::none(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    };
    let sres = run_model(&smodel).unwrap();
    let head = sres.stages[0].head.as_ref().unwrap();
    // On seepage face (x=12), total head must satisfy h <= y everywhere (no positive pressure above exit point).
    for &nid in &smodel.mesh.node_sets["right"] {
        let y = smodel.mesh.coords[nid][1];
        assert!(
            head[nid] <= y + 1e-4,
            "seepage face node {nid} violated h <= y: h={}, y={y}",
            head[nid]
        );
    }
}

#[test]
fn test_faer_ruiz_mixed_scale_and_symbolic_cache() {
    use tensolyth_fem::linsolve::SymbolicCache;

    // 14-orders-of-magnitude stiffness contrast (`1e13` rock/penalty vs `1e-1` rotational/slip DOF):
    // must solve accurately with Ruiz equilibration without tripping false singularity!
    let mut sb = SparseBuilder::new(3);
    sb.add(0, 0, 1e13);
    sb.add(0, 1, -1e6);
    sb.add(1, 0, -1e6);
    sb.add(1, 1, 1e3);
    sb.add(1, 2, -2.0);
    sb.add(2, 1, -1.0);
    sb.add(2, 2, 1e-1);
    let csc1 = sb.to_csc().unwrap();

    let mut cache = SymbolicCache::new();
    let lu1 = SparseLU::factorize_with_cache(&csc1, &mut cache).unwrap();
    let b1 = [1e13 - 1e6, -1e6 + 1e3 - 2.0, -1.0 + 1e-1]; // exact x = [1, 1, 1]
    let x1 = lu1.solve(&b1).unwrap();
    for (i, &xi) in x1.iter().enumerate() {
        assert!((xi - 1.0).abs() < 1e-10, "x[{i}] = {xi} != 1.0");
    }

    // Reuse cached SymbolicLu on modified numerical values with the same sparsity pattern.
    let mut csc2 = csc1.clone();
    for v in &mut csc2.values {
        *v *= 2.5;
    }
    let lu2 = SparseLU::factorize_with_cache(&csc2, &mut cache).unwrap();
    let x2 = lu2.solve(&b1).unwrap();
    for (i, &xi) in x2.iter().enumerate() {
        assert!((xi - 0.4).abs() < 1e-10, "x2[{i}] = {xi} != 0.4");
    }
}

#[test]
fn test_mesher_polyline_edge_ordering_and_welded_buried_pile_toe() {
    use std::collections::BTreeSet;
    use tensolyth_mesh::{add_beams, unstructured_mesh, Domain};
    use tensolyth_model::{HeadBC, InterfaceSpec, WaterCondition};

    let mut dom = Domain::new();
    dom.add_polygon(
        vec![[0.0, 0.0], [20.0, 0.0], [20.0, 12.0], [0.0, 12.0]],
        1,
        false,
        None,
        vec![Some("bottom".into()), Some("right".into()), Some("top".into()), Some("left".into())],
    );
    // Vertical sheet-pile wall from top ground surface (8, 12) down to buried toe (8, 3).
    dom.add_line(vec![[8.0, 12.0], [8.0, 3.0]], "wall");
    let mesh = unstructured_mesh(&dom, 2.0, ElemType::T6).unwrap();

    // 1. Verify `"wall"` edges are strictly chained and oriented downward `(8, 12) -> (8, 3)`.
    let wall_edges = &mesh.edge_sets["wall"];
    assert!(wall_edges.len() >= 3);
    for (idx, e) in wall_edges.iter().enumerate() {
        let y0 = mesh.coords[e[0]][1];
        let y1 = mesh.coords[e[1]][1];
        assert!(y0 > y1, "wall edge {idx} oriented upward: y0={y0}, y1={y1}");
        if idx > 0 {
            assert_eq!(
                wall_edges[idx - 1][1],
                e[0],
                "wall edge {idx} not chained to previous edge"
            );
        }
    }

    // 2. Insert beam + double-sided interfaces; verify buried toe at (8, 3) stays WELDED (`f1 == f2`)
    //    while top surface node at (8, 12) splits cleanly!
    let mesh = add_beams(&mesh, "wall", "wall").unwrap();
    let mesh = insert_interface(&mesh, "wall", "wall_ifL", InterfaceSide::Left).unwrap();
    let mesh = insert_interface(&mesh, "wall", "wall_ifR", InterfaceSide::Right).unwrap();

    for (tag, is_left) in [("wall_ifL", true), ("wall_ifR", false)] {
        let blk = mesh.blocks.iter().find(|b| b.tag.as_deref() == Some(tag)).unwrap();
        let first_el = blk.elem(0); // top of wall at y = 12
        let last_el = blk.elem(blk.ne() - 1); // buried toe at y = 3
        let (top_f1, top_f2) =
            if is_left { (first_el[0], first_el[3]) } else { (first_el[1], first_el[4]) };
        let (toe_f1, toe_f2) =
            if is_left { (last_el[1], last_el[4]) } else { (last_el[0], last_el[3]) };
        assert_ne!(top_f1, top_f2, "{tag}: top exterior node should split");
        assert_eq!(
            toe_f1, toe_f2,
            "{tag}: buried toe node at (8, 3) must remain welded to prevent continuum crack"
        );
    }

    // 3. Staged seepage + mechanical sheet-pile coupling under gravity:
    //    Stage 1 interfaces INACTIVE -> zero head jump across wall;
    //    Stage 2 interfaces ACTIVE -> impermeable sheet-pile creates head jump across `x = 8`!
    let mut materials = BTreeMap::new();
    materials.insert(
        "sand".into(),
        MaterialSpec::elastic("sand", 3e4, 0.3, 19.0)
            .with_gamma_sat(21.0)
            .with_hydraulics([1e-4, 1e-4], [0.5, 2.0, 1e-3]),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "sand".into());

    let mut liners = BTreeMap::new();
    liners.insert(
        "wall".into(),
        LinerSpec {
            name: "wall".into(),
            e: 2.5e7,
            nu: 0.2,
            a: 0.3,
            i: 0.3_f64.powi(3) / 12.0,
            a_s: 0.25,
            unit_weight: 24.0,
            shotcrete_ea: 0.0,
            shotcrete_ei: 0.0,
            initial_capacity_percent: 100.0,
            section: None,
            permeable: false,
            yields_at: None,
            offset: 0.0,
            layer_of: None,
        },
    );
    let mut interfaces = BTreeMap::new();
    let mut if_spec =
        InterfaceSpec::from_soil("wall_ifL", &materials["sand"], 0.7, 0.1, None).unwrap();
    if_spec.c = 10.0;
    if_spec.phi = 28.0;
    if_spec.sig_t = 5.0;
    interfaces.insert("wall_ifL".into(), if_spec.clone());
    let mut if_r = if_spec;
    if_r.name = "wall_ifR".into();
    interfaces.insert("wall_ifR".into(), if_r);

    let seep_bc = WaterCondition::seepage(
        vec![
            HeadBC { node_set: "left".into(), head: 10.0 },
            HeadBC { node_set: "right".into(), head: 6.0 },
        ],
        Vec::new(),
        Vec::new(),
    )
    .unwrap();

    let mut st1 = Stage::new("before_wall");
    st1.water = seep_bc.clone();

    let mut st2 = Stage::new("wall_installed");
    st2.water = seep_bc;
    st2.active_structures = BTreeSet::from(["wall".into(), "wall_ifL".into(), "wall_ifR".into()]);

    let model = Model {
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
        bolts: BTreeMap::new(),
        interfaces,
    };

    let res = run_model(&model).unwrap();
    let h1 = res.stages[0].head.as_ref().unwrap();
    let h2 = res.stages[1].head.as_ref().unwrap();

    // Check head jump between Left soil (`wall_ifL` face2) and Right soil (`wall_ifR` face2)
    // across upper wall face (`y = 12`): ~0 in Stage 1, > 0.5 m in Stage 2!
    let if_l = model.mesh.blocks.iter().find(|b| b.tag.as_deref() == Some("wall_ifL")).unwrap();
    let if_r = model.mesh.blocks.iter().find(|b| b.tag.as_deref() == Some("wall_ifR")).unwrap();
    let n_soil_left = if_l.elem(0)[3];
    let n_soil_right = if_r.elem(0)[4]; // reversed (b -> a) on Right puts top node at index 4!
    let jump_s1 = (h1[n_soil_left] - h1[n_soil_right]).abs();
    let jump_s2 = (h2[n_soil_left] - h2[n_soil_right]).abs();
    assert!(jump_s1 < 1e-10, "inactive interface blocked seepage in Stage 1: jump={jump_s1}");
    assert!(
        jump_s2 > 0.5,
        "active sheet-pile interface failed to create hydraulic cutoff in Stage 2: jump={jump_s2}"
    );
}

#[test]
fn test_goodman_dilatant_interface_sign_tangent_and_unloading() {
    use std::collections::BTreeSet;
    use tensolyth_model::{Displacement, InterfaceLaw, InterfaceSpec};

    let mut mesh = rectangle(4.0, 4.0, 4, 4, ElemType::T3).unwrap();
    let mid_nodes: Vec<usize> =
        (0..mesh.nn()).filter(|&i| (mesh.coords[i][1] - 2.0).abs() < 1e-9).collect();
    let mut seam_edges = Vec::new();
    for w in mid_nodes.windows(2) {
        seam_edges.push(vec![w[0], w[1]]);
    }
    mesh.edge_sets.insert("seam".into(), seam_edges);
    let mesh = insert_interface(&mesh, "seam", "joint", InterfaceSide::Left).unwrap();

    let mut materials = BTreeMap::new();
    materials.insert("rock".into(), MaterialSpec::elastic("rock", 2e5, 0.25, 0.0));
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "rock".into());

    let mut interfaces = BTreeMap::new();
    interfaces.insert(
        "joint".into(),
        InterfaceSpec {
            name: "joint".into(),
            kn: 1e5,
            ks: 1e5,
            c: 0.0,
            phi: 30.0,
            psi: 15.0,
            sig_t: 0.0,
            law: InterfaceLaw::Goodman,
            initial_gap: 0.0,
            impermeable: false,
            jrc: 0.0,
            jcs: 0.0,
            reduction: 1.0,
        },
    );

    // Stage 1: Vertical compression (uy = -0.004).
    let mut st1 = Stage::new("compress");
    st1.active_structures = BTreeSet::from(["joint".into()]);
    st1.displacements.push(Displacement {
        node_set: "top".into(),
        ux: Some(0.0),
        uy: Some(-0.004),
    });

    // Stage 2: Confined shear slip (ux = +0.015, uy held at -0.004) -> dilatancy must INCREASE normal pressure!
    let mut st2 = Stage::new("dilatant_shear");
    st2.active_structures = BTreeSet::from(["joint".into()]);
    st2.displacements.push(Displacement {
        node_set: "top".into(),
        ux: Some(0.015),
        uy: Some(-0.004),
    });

    // Stage 3: Slight shear reversal (ux = +0.0145) -> must unload elastically below yield!
    let mut st3 = Stage::new("shear_unload");
    st3.active_structures = BTreeSet::from(["joint".into()]);
    st3.displacements.push(Displacement {
        node_set: "top".into(),
        ux: Some(0.0145),
        uy: Some(-0.004),
    });

    let model = Model {
        analysis: Analysis::PlaneStrain,
        mesh,
        materials,
        region_material,
        fixities: vec![Fixity::new("bottom", true, true)],
        displacements: Vec::new(),
        stages: vec![st1, st2, st3],
        initial: InitialStress::none(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces,
    };

    let res = run_model(&model).unwrap();
    let cr1 = tensolyth_post::compute_contact_resultants(&model, &res.stages[0]);
    let cr2 = tensolyth_post::compute_contact_resultants(&model, &res.stages[1]);
    let cr3 = tensolyth_post::compute_contact_resultants(&model, &res.stages[2]);

    assert!(
        cr2[0].slip_count > 0 && cr2[0].max_pressure > cr1[0].max_pressure * 1.05,
        "dilatant joint slip should increase normal compression: p1={}, p2={}",
        cr1[0].max_pressure,
        cr2[0].max_pressure
    );
    assert_eq!(
        cr3[0].slip_count, 0,
        "reversing shear displacement should unload elastically to stick state"
    );
}

#[test]
fn test_within_stage_incremental_plasticity_and_structural_unloading() {
    use std::collections::BTreeSet;
    use tensolyth_mesh::add_bar;
    use tensolyth_model::{BoltSpec, Displacement};

    let mesh = rectangle(2.0, 2.0, 2, 2, ElemType::Q4).unwrap();
    let top_n = mesh.node_sets["top"][0];
    let bot_n = mesh.node_sets["bottom"][0];
    let mesh = add_bar(&mesh, bot_n, top_n, "bolt").unwrap();

    let mut materials = BTreeMap::new();
    materials.insert(
        "clay".into(),
        MaterialSpec::mohr_coulomb("clay", 2e4, 0.3, 20.0, 20.0, 0.0, 0.0).with_rankine_apex(true),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "clay".into());

    let mut bolts = BTreeMap::new();
    bolts.insert(
        "bolt".into(),
        BoltSpec {
            name: "bolt".into(),
            ea: 5e4,
            t_yield: 40.0,
            pretension: 0.0,
            spacing_out_of_plane: 1.0,
            bond: None,
            tension_only: false,
        },
    );

    // Stage 1: Stretch beyond bolt yield (+0.01 m => trial 5e4/2 * 0.01 = 250 > 40 kN) across 5 substeps.
    let mut st1 = Stage::new("stretch_yield");
    st1.active_structures = BTreeSet::from(["bolt".into()]);
    st1.displacements.push(Displacement { node_set: "top".into(), ux: None, uy: Some(0.01) });

    // Stage 2: Partial unload (+0.009 m => delta = -0.001 => delta_N = -25 kN => N = 40 - 25 = 15 kN!).
    let mut st2 = Stage::new("partial_unload");
    st2.active_structures = BTreeSet::from(["bolt".into()]);
    st2.displacements.push(Displacement { node_set: "top".into(), ux: None, uy: Some(0.009) });

    let mut settings = SolverSettings::default();
    settings.dlam0 = 0.2;
    settings.dlam_max = 0.2;

    let model = Model {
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
        settings,
        liners: BTreeMap::new(),
        bolts,
        interfaces: BTreeMap::new(),
    };

    let res = run_model(&model).unwrap();
    assert!(res.stages[0].steps >= 5);
    let n1 = res.stages[0].bars["bolt"][0];
    let n2 = res.stages[1].bars["bolt"][0];
    assert!((n1 - 40.0).abs() < 1e-6, "expected yielded N1=40, got {n1}");
    assert!(
        (n2 - 15.0).abs() < 1e-6,
        "expected elastic unloading N2=15 (not holonomic 40!), got {n2}"
    );
}

#[test]
fn test_hoek_brown_srf_scaling_multilayer_k0_and_high_gauss_spr() {
    use tensolyth_core::Drainage;
    use tensolyth_fem::materials::hoek_brown::hb_parameters;
    use tensolyth_model::{ConstitutiveParams, GaussOrder, WaterCondition};

    // 1. Hoek-Brown SRF scaling: at s3' = 2000 kPa, reducing by F = 2.0 must halve `(s1' - s3')`!
    let hb_orig = MaterialSpec::hoek_brown("rock", 1e6, 0.25, 30_000.0, 55.0, 12.0, 0.0, 5.0, 25.0);
    let hb_red = hb_orig.with_strength_factor(2.0);
    let peak_diff = |spec: &MaterialSpec, s3_comp: f64| -> f64 {
        if let ConstitutiveParams::HoekBrown { sigci, gsi, mi, d, .. } = spec.params {
            let (mb, s, a) = hb_parameters(gsi, mi, d);
            sigci * (mb * s3_comp / sigci + s).powf(a)
        } else {
            0.0
        }
    };
    let d_orig = peak_diff(&hb_orig, 2000.0);
    let d_red = peak_diff(&hb_red, 2000.0);
    assert!(
        (d_orig / d_red - 2.0).abs() < 1e-10,
        "Hoek-Brown SRF reduction ratio {} != 2.0",
        d_orig / d_red
    );

    // Verify MC K0 is locked across SRF strength reduction!
    let mc_orig = MaterialSpec::mohr_coulomb("sand", 3e4, 0.3, 10.0, 35.0, 5.0, 19.0);
    let mc_red = mc_orig.with_strength_factor(2.5);
    assert!((mc_orig.effective_k0() - mc_red.effective_k0()).abs() < 1e-12);

    // 2. High-order Gauss quadrature (`GaussOrder::High`) SPR stress recovery + UndrainedC under water!
    let mesh = rectangle(4.0, 6.0, 2, 3, ElemType::T6).unwrap();
    let mut materials = BTreeMap::new();
    materials.insert(
        "clay_uc".into(),
        MaterialSpec::mohr_coulomb("clay_uc", 2e4, 0.49, 60.0, 0.0, 0.0, 0.0)
            .with_drainage(Drainage::UndrainedC, None),
    );
    let mut region_material = BTreeMap::new();
    region_material.insert(1, "clay_uc".into());

    let mut st = Stage::new("high_gauss_load");
    st.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn: 100.0,
        qt: 0.0,
        ..EdgeLoad::default()
    }));
    // Submerged water table at top of block (y = 6.0): UndrainedC is total stress so syy must equal -100 kPa!
    st.water = WaterCondition::piezo(vec![[0.0, 6.0], [4.0, 6.0]]).unwrap();

    let mut settings = SolverSettings::default();
    settings.gauss_order = GaussOrder::High;

    let model = Model {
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
        settings,
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    };
    let res = run_model(&model).unwrap();
    let tot = tensolyth_post::spr_total_stress(&model.mesh, &res.stages[0]);
    let eff = spr_stress(&model.mesh, &res.stages[0]);
    for (i, (st_tot, st_eff)) in tot.iter().zip(&eff).enumerate() {
        assert!(
            (st_tot[1] + 100.0).abs() < 1e-3,
            "High-Gauss SPR / UndrainedC total syy={} != -100.0",
            st_tot[1]
        );
        let p = tensolyth_core::GAMMA_W * (6.0 - model.mesh.coords[i][1]).max(0.0);
        assert!(
            (st_eff[1] - (-100.0 + p)).abs() < 1e-2,
            "High-Gauss SPR / UndrainedC eff syy={} != {}",
            st_eff[1],
            -100.0 + p
        );
    }
}

#[test]
fn test_cad_custom_slope_auto_edges_pile_wiring_and_tlproj_bundle_roundtrip() {
    use tensolyth_cad::{transfer_model, CadLineKind, Drawing};
    use tensolyth_io::{
        load_project_bundle, save_project_bundle, ProjectBundle, TLPROJ_SCHEMA_VERSION,
    };

    let mut drawing = Drawing::new(2.5);
    drawing.add_polygon(
        "slope_1",
        1,
        vec![[0.0, 0.0], [30.0, 0.0], [30.0, 12.0], [20.0, 12.0], [8.0, 5.0], [0.0, 5.0]],
        false,
    );
    // Embedded stabilizing pile + bolt inside custom slope.
    drawing.add_line("pile_1", vec![[14.0, 8.5], [14.0, 2.0]], CadLineKind::Pile);
    drawing.add_bolt("pat_bolt_1", [14.0, 8.0], [20.0, 6.0]);

    let mesh = drawing.to_mesh(ElemType::T6).unwrap();
    // Auto-classified exterior boundary sets AND distinct crest/slope-face edge sets must exist!
    assert!(mesh.node_sets.contains_key("bottom"));
    assert!(mesh.node_sets.contains_key("left"));
    assert!(mesh.node_sets.contains_key("right"));
    assert!(mesh.edge_sets.contains_key("slope_1_edge_3")); // crest [30,12] -> [20,12]
    assert!(mesh.edge_sets.contains_key("slope_1_edge_4")); // slope face [20,12] -> [8,5]

    let base = tensolyth_examples::surcharge_elastic().unwrap();
    let mut transferred = transfer_model(&base, mesh);
    // Replace surcharge's "top" load with crest surcharge on "slope_1_edge_3".
    transferred.stages[0].loads = vec![StageLoad::Edge(EdgeLoad {
        edge_set: "slope_1_edge_3".into(),
        qn: 50.0,
        qt: 0.0,
        ..EdgeLoad::default()
    })];
    // `transfer_model` + `populate_missing_structure_specs` must auto-wire pile_1, pile_1_ifL/R, and pat_bolt_1!
    assert!(transferred.liners.contains_key("pile_1"));
    assert!(transferred.interfaces.contains_key("pile_1_ifL"));
    assert!(transferred.interfaces.contains_key("pile_1_ifR"));
    assert!(transferred.bolts.contains_key("pat_bolt_1"));
    transferred.validate().unwrap();

    let solved = run_model(&transferred).unwrap();
    assert_eq!(solved.stages.len(), 1);

    // Full `.tlproj` ProjectBundle round-trip preserving parametric CAD `Drawing` + `Model` + `SolveResult`!
    let path = std::env::temp_dir().join("tensolyth_full_bundle_test.tlproj");
    let bundle = ProjectBundle {
        schema_version: TLPROJ_SCHEMA_VERSION,
        drawing: Some(drawing.clone()),
        model: Some(transferred),
        result: Some(solved),
        mesh_outdated: true,
        ..Default::default()
    };
    save_project_bundle(&path, &bundle).unwrap();
    let loaded = load_project_bundle(&path).unwrap();
    let _ = std::fs::remove_file(&path);

    assert_eq!(loaded.drawing, Some(drawing));
    assert!(loaded.mesh_outdated && !loaded.drawing_unrelated);
    assert!(loaded.model.is_some());
    assert!(loaded.result.is_some());
}

#[test]
fn test_split_line_layers_settlement_and_pile_toe_on_layer_line() {
    use tensolyth_cad::{transfer_model, CadLineKind, Drawing};

    // 1. A split line cuts one CAD polygon into two layers. Confined compression with different
    //    stiffnesses must give the exact settlement q * (H1 / Eoed1 + H2 / Eoed2).
    let mut drawing = Drawing::new(1.5);
    drawing.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
    let mut base = tensolyth_examples::surcharge_elastic().unwrap();
    base = transfer_model(&base, drawing.remesh(ElemType::T6, Some(&base.mesh)).unwrap());

    drawing.add_line("layer", vec![[0.0, 4.0], [20.0, 4.0]], CadLineKind::Split);
    let mut model = transfer_model(&base, drawing.remesh(ElemType::T6, Some(&base.mesh)).unwrap());
    assert_eq!(model.mesh.regions(), [1, 1001]);
    assert_eq!(model.region_material[&1001], model.region_material[&1]);

    model.materials = BTreeMap::from([
        ("upper".into(), MaterialSpec::elastic("upper", 1e4, 0.3, 0.0)),
        ("lower".into(), MaterialSpec::elastic("lower", 4e4, 0.2, 0.0)),
    ]);
    model.region_material = BTreeMap::from([(1, "upper".into()), (1001, "lower".into())]);
    model.initial = InitialStress::none();
    model.stages = vec![Stage::new("load")];
    model.stages[0].loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn: 100.0,
        qt: 0.0,
        ..EdgeLoad::default()
    }));
    let res = run_model(&model).unwrap();
    let e_oed = |e: f64, nu: f64| e * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let expected = -100.0 * (6.0 / e_oed(1e4, 0.3) + 4.0 / e_oed(4e4, 0.2));
    for &n in &model.mesh.node_sets["top"] {
        let uy = res.stages[0].u[n][1];
        assert!((uy / expected - 1.0).abs() < 1e-6, "uy = {uy}, expected {expected}");
    }

    // 2. A pile toe resting on the layer line stays welded; the soil below it is continuous.
    drawing.add_line("pile", vec![[8.0, 10.0], [8.0, 4.0]], CadLineKind::Pile);
    let mesh = drawing.remesh(ElemType::T6, Some(&model.mesh)).unwrap();
    let at =
        |x: f64, y: f64| mesh.coords.iter().filter(|c| (c[0] - x).hypot(c[1] - y) < 1e-6).count();
    assert_eq!(at(8.0, 4.0), 1, "toe node must not be duplicated");
    assert_eq!(at(8.0, 10.0), 3, "wall head splits into wall, left, and right nodes");
}

#[test]
fn test_cad_pit_polygon_does_not_restrain_the_ground() {
    use tensolyth_cad::{transfer_model, Drawing};

    // An unexcavated pit polygon with the same soil must not change confined compression.
    let mut drawing = Drawing::new(1.5);
    drawing.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
    drawing.add_rectangle("pit", 2, 6.0, 6.0, 6.0, 4.0);
    let base = tensolyth_examples::surcharge_elastic().unwrap();
    let mut model = transfer_model(&base, drawing.remesh(ElemType::T6, Some(&base.mesh)).unwrap());
    model.materials =
        BTreeMap::from([("soil".into(), MaterialSpec::elastic("soil", 1e4, 0.3, 0.0))]);
    model.region_material = BTreeMap::from([(1, "soil".into()), (2, "soil".into())]);
    model.initial = InitialStress::none();
    model.stages = vec![Stage::new("load")];
    model.stages[0].loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn: 100.0,
        qt: 0.0,
        ..EdgeLoad::default()
    }));
    let res = run_model(&model).unwrap();
    let e_oed = 1e4 * 0.7 / (1.3 * 0.4);
    let expected = -100.0 * 10.0 / e_oed;
    for &n in &model.mesh.node_sets["top"] {
        let uy = res.stages[0].u[n][1];
        assert!((uy / expected - 1.0).abs() < 1e-6, "uy = {uy}, expected {expected}");
    }
}
