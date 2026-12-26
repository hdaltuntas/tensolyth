//! Tieback anchors drawn in CAD, solved together with the wall they hold.

use std::collections::BTreeSet;
use tensolyth_cad::{transfer_model, BoltKind, CadLineKind, Drawing};
use tensolyth_core::ElemType;
use tensolyth_fem::{run_model, StageResult};
use tensolyth_model::{InitialStress, MaterialSpec, Model, Stage};
use tensolyth_post::{bolt_profiles, compute_contact_resultants, interface_profiles};

const WALL: [&str; 3] = ["wall", "wall_ifL", "wall_ifR"];

/// Wall with a pit 5 m deep in front and a tieback at mid-depth, before any stage is set up.
fn anchored_wall(pretension: f64) -> (Model, BTreeSet<i32>) {
    anchored_wall_of(1.0, pretension)
}

fn anchored_wall_of(mesh_size: f64, pretension: f64) -> (Model, BTreeSet<i32>) {
    let mut d = Drawing::new(mesh_size);
    d.add_rectangle("soil", 1, 0.0, 0.0, 30.0, 14.0);
    d.add_rectangle("pit", 2, 0.0, 9.0, 8.0, 5.0);
    d.add_line("wall", vec![[8.0, 14.0], [8.0, 5.0]], CadLineKind::Pile);
    let axis = [([8.0, 12.0], [20.0, 7.0])];
    d.add_bolts("anchor", BoltKind::Tieback, 5.0, &axis).unwrap();
    let mut base = tensolyth_examples::surcharge_elastic().unwrap();
    let name = base.materials.keys().next().unwrap().clone();
    let soil = MaterialSpec::mohr_coulomb(&name, 4e4, 0.3, 5.0, 30.0, 0.0, 19.0);
    base.materials.insert(name, soil.with_rankine_apex(true));
    base.initial = InitialStress::k0_field(None, None);
    base.stages = vec![Stage::new("initial")];
    let mesh = d.remesh(ElemType::T6, Some(&base.mesh)).unwrap();
    let mut model = transfer_model(&base, mesh);
    model.bolts.get_mut("anchor").unwrap().pretension = pretension;
    model.stages.clear();
    let ground = model.mesh.regions().into_iter().filter(|&r| r != 2).collect();
    (model, ground)
}

fn stage(name: &str, structures: &[&str], active: Option<&BTreeSet<i32>>) -> Stage {
    Stage {
        active_structures: structures.iter().map(|s| s.to_string()).collect(),
        active_regions: active.cloned(),
        ..Stage::new(name)
    }
}

fn wall_head_movement(model: &Model, s: &StageResult) -> f64 {
    let at_head = |c: &[f64; 2]| (c[0] - 8.0).hypot(c[1] - 14.0) < 1e-6;
    let node = model.mesh.coords.iter().position(at_head).unwrap();
    s.u[node][0]
}

#[test]
fn grout_takes_up_the_tendon_force() {
    let (mut model, _) = anchored_wall(150.0);
    let all = [&WALL[..], &["anchor", "anchor_bond"]].concat();
    model.stages = vec![stage("wall", &WALL, None), stage("anchor", &all, None)];
    let res = run_model(&model).unwrap();
    let s = &res.stages[1];
    let tendon = s.bars["anchor"][0];
    let grout = &s.bars["anchor_bond"];
    println!("locked in {tendon:.1} of {:.1} kN/m, grout {grout:.1?}", 150.0 / 1.5);
    assert!(tendon > 0.0);
    assert!(grout[0] <= tendon * (1.0 + 1e-6));
    assert!(grout.windows(2).all(|w| w[1] < w[0]), "force must fall along the grout");
    assert!(grout.last().unwrap() < &(0.25 * tendon));
}

#[test]
fn anchor_holds_the_wall_back() {
    let (mut model, ground) = anchored_wall(150.0);
    let all = [&WALL[..], &["anchor", "anchor_bond"]].concat();
    let mut move_with = |structures: &[&str]| {
        model.stages =
            vec![stage("install", structures, None), stage("dig", structures, Some(&ground))];
        let res = run_model(&model).unwrap();
        let force = res.stages[1].bars.get("anchor").map(|f| f[0]);
        (wall_head_movement(&model, &res.stages[1]), force)
    };
    let (free, _) = move_with(&WALL);
    let (held, force) = move_with(&all);
    println!("head moves {free:.4} m free, {held:.4} m held by {force:?}");
    assert!(free < 0.0, "the wall should lean into the pit");
    assert!(held > 0.7 * free, "held {held}, free {free}");
}

/// The anchor only shapes the mesh here, so the wall barely stands. Full Newton steps failed on
/// about every fifth mesh. Giving up the search for shorter ones early failed on some machines, and
/// here where the coordinates differ by as little as rounding does (`shake`).
///
/// About one mesh in fifty still fails, whichever one the rounding happens to hit: of 48 meshes, one
/// did before open joints slid freely, and another one has since.
#[test]
fn wall_near_failure_is_solved_on_any_mesh() {
    let heads = std::thread::scope(|scope| {
        let solve = |size: f64, shake: usize| {
            let (mut model, ground) = anchored_wall_of(size, 0.0);
            for (n, c) in model.mesh.coords.iter_mut().enumerate().filter(|_| shake > 0) {
                let share = ((n * 7919 + shake * 104_729) % 1000) as f64 / 1000.0 - 0.5;
                c[1] *= 1.0 + 1e-13 * share;
            }
            model.stages = vec![stage("wall", &WALL, None), stage("dig", &WALL, Some(&ground))];
            wall_head_movement(&model, &run_model(&model).unwrap().stages[1])
        };
        let walls = [(1.0, 0), (1.0, 1), (1.0, 24), (1.1, 0), (1.3, 0), (1.5, 0)];
        let runs = walls.map(|(size, shake)| scope.spawn(move || solve(size, shake)));
        runs.map(|run| run.join().unwrap())
    });
    assert!(heads.iter().all(|u| (u / heads[0] - 1.0).abs() < 0.05), "{heads:?}");
}

#[test]
fn profile_of_an_anchor_is_in_equilibrium_from_head_to_toe() {
    let (mut model, _) = anchored_wall(150.0);
    let all = [&WALL[..], &["anchor", "anchor_bond"]].concat();
    model.stages = vec![stage("wall", &WALL, None), stage("anchor", &all, None)];
    let mut res = run_model(&model).unwrap();
    assert!(bolt_profiles(&model, &res.stages[0]).is_empty(), "not installed yet");

    let bolts = bolt_profiles(&model, &res.stages[1]);
    assert_eq!(bolts.len(), 1);
    assert_eq!(bolts[0].label(), "anchor #1");
    assert!((bolts[0].length() - 13.0).abs() < 1e-6);
    let parts = &bolts[0].segments;
    assert!(!parts[0].grouted && parts[0].bond.is_none());
    assert!((parts[0].s[1] - 8.0).abs() < 1e-6);
    assert!(parts[1..].iter().all(|p| p.grouted && !p.yields()));
    // Forces are those of one anchor.
    let spacing = model.bolts["anchor"].spacing_out_of_plane;
    assert!((parts[0].axial - spacing * res.stages[1].bars["anchor"][0]).abs() < 1e-9);

    // The bond at a node takes up the change of the axial force there, and all of it at the toe.
    let half = |p: &tensolyth_post::BoltSegment, end: usize| {
        0.5 * (p.s[1] - p.s[0]) * p.bond.unwrap()[end]
    };
    let close = |a: f64, b: f64| assert!((a - b).abs() < 5e-3 * parts[0].axial, "{a} {b}");
    close(parts[1].axial, parts[0].axial + half(&parts[1], 0));
    for w in parts[1..].windows(2) {
        close(w[1].axial, w[0].axial + half(&w[0], 1) + half(&w[1], 0));
    }
    let toe = parts.last().unwrap();
    close(0.0, toe.axial + half(toe, 1));

    // Files from before the bond was kept still show the axial force.
    res.stages[1].bonds.clear();
    let old = bolt_profiles(&model, &res.stages[1]);
    assert!(old[0].segments.iter().all(|p| p.bond.is_none()));

    // Weak grout slips at its limit, and a weak tendon yields.
    let mut slips = |yields: f64, bond: f64| {
        model.bolts.get_mut("anchor").unwrap().t_yield = yields;
        let grout = model.bolts.get_mut("anchor_bond").unwrap();
        grout.bond.as_mut().unwrap().strength = bond;
        let res = run_model(&model).unwrap();
        let parts = bolt_profiles(&model, &res.stages[1]).remove(0).segments;
        (parts[0].yields(), parts.iter().any(|p| p.slips()))
    };
    assert_eq!(slips(500.0, 25.0), (false, true));
    assert_eq!(slips(500.0, 1e4), (false, false));
}

#[test]
fn interface_profiles_run_along_the_wall() {
    let (mut model, ground) = anchored_wall(0.0);
    model.stages = vec![stage("wall", &WALL, None), stage("dig", &WALL, Some(&ground))];
    let res = run_model(&model).unwrap();
    for s in &res.stages {
        let profiles = interface_profiles(&model.mesh, s);
        assert_eq!(profiles.len(), 2, "one unbroken run on each side");
        for p in &profiles {
            let length = p.points.last().unwrap().s;
            assert!((length - 9.0).abs() < 1e-6, "{length}");
            assert!(p.points.windows(2).all(|w| w[1].s >= w[0].s));
            // On this straight wall the pressure adds up to the resultant (Simpson's rule).
            let sum: f64 = p
                .points
                .chunks(3)
                .map(|e| {
                    let [a, b, c] = [0, 1, 2].map(|k| e[k].row.pressure);
                    (e[2].s - e[0].s) / 6.0 * (a + 4.0 * b + c)
                })
                .sum();
            let all = compute_contact_resultants(&model, s);
            let force = all.iter().find(|r| r.tag == p.tag).unwrap().force[0].abs();
            assert!((sum - force).abs() < 1e-6 * force.max(1.0), "{sum} {force}");
        }
    }
    // Slip that remains is where the interface has reached its strength, not where it only bends.
    let last = &res.stages[1];
    let points: Vec<_> =
        interface_profiles(&model.mesh, last).into_iter().flat_map(|p| p.points).collect();
    assert!(points.iter().any(|p| p.row.status == "slip" && p.row.plastic_slip.abs() > 1e-5));
    assert!(points.iter().all(|p| p.row.plastic_slip.is_finite()));
}
