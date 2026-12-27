//! Files written from solved models, read back.

use base64::Engine;
use std::io::{Read, Write};
use std::path::PathBuf;
use tensolyth_core::PlasticFlag;
use tensolyth_fem::{run_model, strength_reduction, SolveResult, SrfOptions, StageResult};
use tensolyth_io::*;
use tensolyth_model::Model;
use tensolyth_post::{excavation_outlines, ScalarField};

/// Directory in the temporary directory that is deleted afterwards.
struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("tensolyth_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn file(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn solved(build: fn() -> tensolyth_core::Result<Model>) -> (Model, SolveResult) {
    let model = build().unwrap();
    let result = run_model(&model).unwrap();
    (model, result)
}

/// Every number of a stage that goes into the binary member, bit by bit.
fn bits(s: &StageResult) -> Vec<u64> {
    let pairs = s.u.iter().chain(&s.reactions).flatten();
    let fours = s.stress.iter().chain(&s.strain).flatten().flatten();
    let ones =
        [&s.eps_p, &s.pore, &s.excess_pore, &s.strength_factor].into_iter().flatten().flatten();
    let nodal = s.rz.iter().chain(s.head.iter().flatten());
    pairs.chain(fours).chain(ones).chain(nodal).map(|v| v.to_bits()).collect()
}

fn members(path: &PathBuf) -> Vec<(String, Vec<u8>)> {
    let mut zip = zip::ZipArchive::new(std::fs::File::open(path).unwrap()).unwrap();
    (0..zip.len())
        .map(|i| {
            let mut f = zip.by_index(i).unwrap();
            let mut bytes = Vec::new();
            f.read_to_end(&mut bytes).unwrap();
            (f.name().to_owned(), bytes)
        })
        .collect()
}

fn write_members(path: &PathBuf, members: &[(String, Vec<u8>)]) {
    let mut zip = zip::ZipWriter::new(std::fs::File::create(path).unwrap());
    for (name, bytes) in members {
        zip.start_file(name, zip::write::SimpleFileOptions::default()).unwrap();
        zip.write_all(bytes).unwrap();
    }
    zip.finish().unwrap();
}

#[test]
fn results_come_back_bit_by_bit() {
    let dir = TempDir::new("bits");
    let path = dir.file("a.tlproj");
    for build in [tensolyth_examples::lined_tunnel, tensolyth_examples::plaxis_dupuit_seepage] {
        let (model, result) = solved(build);
        save_project(&path, &model, Some(&result)).unwrap();
        let back = load_project(&path).unwrap().1.unwrap();
        for (a, b) in result.stages.iter().zip(&back.stages) {
            assert_eq!(bits(a), bits(b));
            assert_eq!((&a.plastic, a.head.is_some()), (&b.plastic, b.head.is_some()));
            assert_eq!((&a.name, a.beams.len()), (&b.name, b.beams.len()));
        }
        // The excavated nodes have no displacement, which is a number like any other here.
        let json = members(&path).into_iter().find(|m| m.0 == "results.json").unwrap().1;
        assert!(json.len() < serde_json::to_vec(&result).unwrap().len() / 4);
    }
}

#[test]
fn critical_state_comes_back() {
    let dir = TempDir::new("critical");
    let path = dir.file("a.tlproj");
    let model = tensolyth_examples::plaxis_bishop_slope().unwrap();
    let options = SrfOptions { tol: 0.2, f_max: 4.0, ..Default::default() };
    let srf = strength_reduction(&model, &options, None).unwrap();
    let bundle =
        ProjectBundle { model: Some(model), srf_result: Some(srf.clone()), ..Default::default() };
    save_project_bundle(&path, &bundle).unwrap();
    let back = load_project_bundle(&path).unwrap().srf_result.unwrap();
    let stage = |s: &tensolyth_fem::SrfResult| bits(&s.critical.as_ref().unwrap().stages[0]);
    assert_eq!(stage(&srf), stage(&back));
    assert_eq!(srf.trials.len(), back.trials.len());
}

#[test]
fn advanced_laws_and_networks_come_back() {
    use tensolyth_cad::{Drawing, JointNetwork, NetworkKind};
    use tensolyth_model::*;
    let dir = TempDir::new("laws");
    let path = dir.file("a.tlproj");
    let mut model = tensolyth_examples::surcharge_elastic().unwrap();
    let mut sand = MaterialSpec::hardening_soil("sand", 3e4, 5.0, 32.0, 19.0);
    if let ConstitutiveParams::HardeningSoil { small_strain, .. } = &mut sand.params {
        *small_strain = Some(SmallStrain { g0: 1.2e5, gamma_07: 1.5e-4 });
    }
    let mut rock = MaterialSpec::mohr_coulomb("rock", 1e6, 0.2, 200.0, 35.0, 0.0, 25.0);
    let strength = ResidualStrength::MohrCoulomb { c: 20.0, phi: 30.0, psi: 0.0, sig_t: 0.0 };
    rock.residual = Some(Residual { strength, strain: 0.02 });
    rock.joint_sets = vec![JointSet { angle: 60.0, c: 5.0, phi: 25.0, psi: 0.0, sig_t: 0.0 }];
    let clay = MaterialSpec::soft_soil("clay", 0.1, 0.02, 5.0, 25.0, 16.0);
    for m in [sand, rock, clay] {
        model.materials.insert(m.name.clone(), m);
    }
    let joint = InterfaceSpec::barton_bandis("cracks", 1e6, 1e5, 8.5, 4e4, 28.0);
    model.interfaces.insert("cracks".into(), joint);

    let mut drawing = Drawing::new(1.0);
    drawing.add_rectangle("ground", 1, 0.0, 0.0, 20.0, 10.0);
    let kinds = [
        NetworkKind::Voronoi { size: 2.0 },
        NetworkKind::Drawn { joints: vec![[[1.0, 1.0], [2.0, 3.0]]] },
    ];
    for kind in kinds {
        drawing.add_network(JointNetwork::new("cracks", kind)).unwrap();
    }
    let bundle = ProjectBundle {
        model: Some(model.clone()),
        drawing: Some(drawing.clone()),
        ..Default::default()
    };
    save_project_bundle(&path, &bundle).unwrap();
    let back = load_project_bundle(&path).unwrap();
    assert_eq!(back.drawing.unwrap(), drawing);
    let read = back.model.unwrap();
    assert_eq!(read.materials, model.materials);
    assert_eq!(read.interfaces, model.interfaces);

    let html = html_report(&model, &run_model(&model).unwrap(), None);
    for part in [
        "hardening soil",
        "g0 = 120000",
        "residual at plastic strain 0.02: c = 20",
        "joint set: angle = 60",
        "BartonBandis",
        "8.5 / 40000",
    ] {
        assert!(html.contains(part), "{part} is missing");
    }
}

#[test]
fn older_damaged_and_newer_files() {
    let dir = TempDir::new("old");
    let path = dir.file("a.tlproj");
    let (model, result) = solved(tensolyth_examples::lined_tunnel);
    save_project(&path, &model, Some(&result)).unwrap();
    let new = members(&path);
    let replaced = |name: &str, bytes: Vec<u8>| {
        let one = |(n, b): &(String, Vec<u8>)| {
            (n.clone(), if n == name { bytes.clone() } else { b.clone() })
        };
        new.iter().map(one).collect::<Vec<_>>()
    };

    // The first version kept everything in results.json.
    let mut old = replaced("results.json", serde_json::to_vec(&result).unwrap());
    old.retain(|m| m.0 != "results.bin");
    old[0].1 = br#"{"app": "TensoLyth", "schema_version": 1}"#.to_vec();
    write_members(&path, &old);
    let back = load_project(&path).unwrap().1.unwrap();
    assert_eq!(back.stages[1].stress.len(), result.stages[1].stress.len());
    assert!(back.stages[1].u.iter().any(|u| u[0].is_nan()));

    let binary = &new.iter().find(|m| m.0 == "results.bin").unwrap().1;
    let error = |members: &[(String, Vec<u8>)]| {
        write_members(&path, members);
        load_project(&path).unwrap_err().to_string()
    };
    for damaged in [
        binary[..binary.len() / 2].to_vec(),
        binary[..10].to_vec(),
        b"nonsense".to_vec(),
        // A list longer than the file.
        [&binary[..21], &[0xff; 8], &binary[29..]].concat(),
    ] {
        let text = error(&replaced("results.bin", damaged));
        assert!(text.contains("damaged"), "{text}");
    }
    let manifest = br#"{"app": "TensoLyth", "schema_version": 99}"#.to_vec();
    assert!(error(&replaced("manifest.json", manifest)).contains("newer version"));
}

/// The numbers of an array in a VTU file.
fn array(vtu: &str, name: &str) -> Vec<f64> {
    let start = vtu.find(&format!("Name=\"{name}\"")).unwrap_or_else(|| panic!("no {name}"));
    let text = &vtu[start..];
    let line = &text[..text.find("</DataArray>").unwrap()];
    let raw =
        base64::engine::general_purpose::STANDARD.decode(&line[line.find('>').unwrap() + 1..]);
    let raw = raw.unwrap();
    assert_eq!(u64::from_le_bytes(raw[..8].try_into().unwrap()) as usize, raw.len() - 8);
    raw[8..].chunks(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect()
}

#[test]
fn paraview_files_hold_supports_and_all_stages() {
    let dir = TempDir::new("pvd");
    let (model, result) = solved(tensolyth_examples::rs2_b5_embedded_tieback);
    let files = export_pvd(&dir.file("run.vtu"), &model.mesh, &result).unwrap();
    assert_eq!(files.len(), 3);
    let collection = std::fs::read_to_string(dir.file("run.pvd")).unwrap();
    assert_eq!(collection.matches("<DataSet").count(), 2);
    assert!(collection.contains("file=\"run_002.vtu\""));

    let vtu = std::fs::read_to_string(dir.file("run_002.vtu")).unwrap();
    let st = &result.stages[1];
    let axial = array(&vtu, "axial_force");
    let ground: usize = model
        .mesh
        .continuum_blocks()
        .filter(|(_, b)| st.active_regions.contains(&b.region.unwrap()))
        .map(|(_, b)| b.ne())
        .sum();
    let supports: usize = model.mesh.structural_blocks().map(|(_, b)| b.ne()).sum();
    assert_eq!(axial.len(), ground + supports);
    assert!(axial[..ground].iter().all(|v| v.is_nan()));
    // Interfaces are the only supports without an axial force.
    let blocks = model.mesh.structural_blocks();
    let has_force = blocks.flat_map(|(_, b)| vec![!b.etype.is_interface(); b.ne()]);
    assert!(axial[ground..].iter().zip(has_force).all(|(v, force)| v.is_finite() == force));
    let largest = st.bars.values().flatten().fold(0.0_f64, |m, v| m.max(*v));
    assert!(axial.contains(&largest));
    assert_eq!(array(&vtu, "stress").len(), 6 * model.mesh.nn());
    assert!(array(&vtu, "displacement").iter().all(|v| v.is_finite()));
}

#[test]
fn bolt_table_has_a_row_for_each_segment() {
    let dir = TempDir::new("bolts");
    let (model, result) = solved(tensolyth_examples::rs2_b5_embedded_tieback);
    let last = result.last().unwrap();
    export_bolts_csv(&dir.file("b.csv"), &model, last).unwrap();
    let text = std::fs::read_to_string(dir.file("b.csv")).unwrap();
    let rows: Vec<&str> = text.lines().collect();
    assert_eq!(rows.len(), 1 + last.bars.values().map(Vec::len).sum::<usize>());
    assert!(rows.iter().all(|r| r.split(',').count() == 17));
}

#[test]
fn node_table_has_the_reactions() {
    let (model, result) = solved(tensolyth_examples::surcharge_elastic);
    let dir = TempDir::new("nodes");
    let path = dir.file("nodes.csv");
    export_nodes_csv(&path, &model.mesh, &result.stages[0]).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.lines().next().unwrap().ends_with("pore,rx,ry"));
    let last = |line: &str| line.rsplit(',').next().unwrap().parse::<f64>().unwrap();
    let total: f64 = text.lines().skip(1).map(last).sum();
    let expected: f64 = result.stages[0].reactions.iter().map(|r| r[1]).sum();
    assert!(expected > 1.0 && (total - expected).abs() < 1e-4 * expected);
}

#[test]
fn figures_show_the_stage() {
    let dir = TempDir::new("figures");
    let (model, result) = solved(tensolyth_examples::lined_tunnel);
    let last = result.last().unwrap();
    let mut figure = Figure::new("Tunnel <1>", ScalarField::Uy);
    let svg = stage_svg(&model, last, &figure);
    assert!(svg.contains("Tunnel &lt;1&gt;") && !svg.contains("NaN"));
    // Legend, page, and nothing left without a value.
    assert_eq!(svg.matches("<rect").count(), 1 + figure.levels);
    assert!(!svg.contains("#d6d3cb"));

    figure.range = Some((-0.01, 0.01));
    export_contour_dxf(&dir.file("c.dxf"), &model, last, &figure).unwrap();
    let drawing = dxf::Drawing::load_file(dir.file("c.dxf").to_str().unwrap()).unwrap();
    let on = |layer: &str| drawing.entities().filter(|e| e.common.layer.starts_with(layer)).count();
    assert!(on("EXCAVATION") > 10 && on("LINER_shotcrete") > 10 && on("EXTERNAL") > 10);
    let contours: Vec<_> =
        drawing.entities().filter(|e| e.common.layer.starts_with("CONTOUR_")).collect();
    // Lines are joined up: many corners in few lines.
    let corners: usize = contours
        .iter()
        .map(|e| match &e.specific {
            dxf::entities::EntityType::LwPolyline(l) => l.vertices.len(),
            _ => 0,
        })
        .sum();
    assert!(!contours.is_empty() && corners > 10 * contours.len(), "{} {corners}", contours.len());
    assert!(contours.iter().all(|e| e.common.elevation.abs() < 0.01));
}

#[test]
fn report_covers_the_analysis() {
    let (model, result) = solved(tensolyth_examples::rs2_b5_embedded_tieback);
    let html = html_report(&model, &result, None);
    for part in [
        "<h3>Materials</h3>",
        "<h3>Liners</h3>",
        "<h3>Bolts and anchors</h3>",
        "<h3>Construction stages</h3>",
        "<h3>Convergence and balance</h3>",
        "<h3>Extremes in the ground</h3>",
        "<h3>Liner forces</h3>",
        "<h3>Bolt forces</h3>",
        "wall: moment",
        "Contours of the last stage",
    ] {
        assert!(html.contains(part), "{part} is missing");
    }
    assert!(
        !html.contains("Strength reduction") && !html.contains("NaN") && !html.contains(">inf")
    );
    assert_eq!(html.matches("<svg").count(), html.matches("</svg>").count());

    // The share of yielding points counts the ground that is there.
    let (dug, mut result) = solved(tensolyth_examples::rs2_intro_tunnel_trench);
    let last = result.stages.last_mut().unwrap();
    for (b, flags) in dug.mesh.blocks.iter().zip(&mut last.plastic) {
        if b.region.is_some_and(|r| last.active_regions.contains(&r)) {
            flags.fill(PlasticFlag::Shear);
        }
    }
    assert!(dug.mesh.regions().len() > last.active_regions.len());
    assert!(html_report(&dug, &result, None).contains("<td>100.0 %</td>"));

    let slope = tensolyth_examples::plaxis_bishop_slope().unwrap();
    let options = SrfOptions { tol: 0.2, f_max: 4.0, ..Default::default() };
    let srf = strength_reduction(&slope, &options, None).unwrap();
    let html = html_report(&slope, &run_model(&slope).unwrap(), Some(&srf));
    assert!(html.contains(&format!("<strong>{:.3}</strong>", srf.factor)));
    assert!(html.contains("Maximum shear strain at failure") && !html.contains("NaN"));
}

#[test]
fn springs_shaking_and_pore_rules_come_back() {
    use tensolyth_model::*;
    let dir = TempDir::new("motion");
    let mut model = tensolyth_examples::surcharge_elastic().unwrap();
    let soil = model.materials.keys().next().unwrap().clone();
    let last = model.stages.last_mut().unwrap();
    last.springs = vec![Spring {
        name: "bed".into(),
        place: SpringPlace::Bed("top".into()),
        stiffness: [500.0, 0.0],
        compression_only: false,
    }];
    last.pore_rules.insert(soil, PoreRule::Overburden { ru: 0.2 });
    let mut shaking = last.following("shaking");
    shaking.fixities = vec![Fixity::sliding("left", Roller::Normal)];
    shaking.dynamics = Some(Dynamics {
        record: vec![[0.0, 0.0], [0.1, 1.0], [0.2, 0.0]],
        watch: vec![WatchPoint { name: "crest".into(), at: [0.0, 100.0] }],
        ..Dynamics::new(0.3, 12)
    });
    model.stages.push(shaking);
    let result = run_model(&model).unwrap();

    let path = dir.file("a.tlproj");
    save_project(&path, &model, Some(&result)).unwrap();
    let (again, back) = load_project(&path).unwrap();
    assert_eq!(again.stages, model.stages);
    let (a, b) = (result.last().unwrap(), back.unwrap().stages.pop().unwrap());
    assert_eq!(a.springs, b.springs);
    let (a, b) = (a.dynamic.as_ref().unwrap(), b.dynamic.unwrap());
    assert_eq!((&a.points, &a.peak_acceleration), (&b.points, &b.peak_acceleration));

    export_vtu(&dir.file("a.vtu"), &model.mesh, result.last().unwrap()).unwrap();
    let vtu = std::fs::read_to_string(dir.file("a.vtu")).unwrap();
    assert_eq!(array(&vtu, "peak_acceleration").len(), model.mesh.nn());
    let html = html_report(&model, &result, None);
    for part in ["Ru = 0.2", "<h3>Springs</h3>", "held across its surface", "acceleration of crest"]
    {
        assert!(html.contains(part), "{part} is missing");
    }
    assert!(!html.contains("NaN"));
}

#[test]
fn outlines_follow_tunnels_and_pits() {
    let (model, result) = solved(tensolyth_examples::lined_tunnel);
    let lines = excavation_outlines(&model.mesh, &result.stages[1].active_regions);
    assert_eq!(lines.len(), 1);
    let line = &lines[0];
    assert_eq!(line[0], line[line.len() - 1], "goes all around");
    let radius = line[0][0].hypot(line[0][1]);
    assert!(line.iter().all(|p| p[0].hypot(p[1]) < radius + 1e-6));

    // The pit in front of the anchored wall: down the wall and along the bottom.
    let (model, result) = solved(tensolyth_examples::rs2_b5_embedded_tieback);
    let all = excavation_outlines(&model.mesh, &result.stages[0].active_regions);
    assert!(all.is_empty(), "nothing is excavated yet");
    let lines = excavation_outlines(&model.mesh, &result.stages[1].active_regions);
    assert_eq!(lines.len(), 1);
    assert_ne!(lines[0][0], lines[0][lines[0].len() - 1]);
}
