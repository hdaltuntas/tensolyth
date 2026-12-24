//! Tunnels drawn in CAD, solved with their generated excavation stages.

use tensolyth_cad::{
    append_tunnel_stages, transfer_model, Drawing, LiningSystem, TunnelLayout, TunnelSection,
    TunnelShape,
};
use tensolyth_core::ElemType;
use tensolyth_fem::{run_model, StageResult};
use tensolyth_model::{Fixity, InitialStress, MaterialSpec, Model};

const PRESSURE: f64 = 1000.0;
const RELAXATION: f64 = 0.4;

/// Tunnel in a wide block under equal pressure from all sides, with fresh shotcrete at a share of
/// its final stiffness.
fn lined_tunnel(section: &TunnelSection, half_width: f64, rock: MaterialSpec) -> Model {
    let mut d = Drawing::new(half_width / 8.0);
    d.add_rectangle("rock", 1, -half_width, -half_width, 2.0 * half_width, 2.0 * half_width);
    d.add_refinement_zone("tunnel", section.center, 2.0 * section.radius, 0.2 * section.radius);
    let layout = TunnelLayout::Excavation {
        lined: true,
        interface: true,
    };
    let tunnel = d.add_natm_tunnel(section, layout).unwrap();
    let mut base = tensolyth_examples::surcharge_elastic().unwrap();
    let name = base.materials.keys().next().unwrap().clone();
    base.materials.insert(name, rock);
    base.initial =
        InitialStress::constant_field([-PRESSURE, -PRESSURE, -PRESSURE, 0.0], false);
    base.stages.clear();
    let mut model = transfer_model(&base, d.to_mesh(ElemType::T6).unwrap());
    model.fixities = ["bottom", "top", "left", "right"]
        .map(|side| Fixity::new(side, true, true))
        .into();
    append_tunnel_stages(&mut model, &tunnel, RELAXATION).unwrap();
    for support in tunnel.parts.iter().flat_map(|p| &p.supports) {
        let mut spec = LiningSystem::default().to_liner_spec().unwrap();
        spec.name = support.clone();
        spec.unit_weight = 0.0;
        spec.initial_capacity_percent = 40.0;
        model.liners.insert(support.clone(), spec);
    }
    model
}

fn thrust(s: &StageResult, tag: &str) -> Vec<f64> {
    s.beams[tag].iter().map(|ends| 0.5 * (ends[0][0] + ends[1][0])).collect()
}

#[test]
fn lining_of_a_circular_tunnel_carries_the_analytical_thrust() {
    let section = TunnelSection {
        name: "tunnel".into(),
        shape: TunnelShape::Circle,
        center: [0.0, 0.0],
        radius: 4.0,
        segments: 72,
        ..TunnelSection::default()
    };
    let (e, nu) = (1e6, 0.25);
    let name = tensolyth_examples::surcharge_elastic().unwrap().materials.keys().next().cloned();
    let rock = MaterialSpec::elastic(name.unwrap(), e, nu, 0.0);
    let model = lined_tunnel(&section, 60.0, rock);
    let res = run_model(&model).unwrap();
    assert_eq!(res.stages.len(), 2);
    let forces = thrust(&res.stages[1], "tunnel_lining");
    let mean = forces.iter().sum::<f64>() / forces.len() as f64;

    // Ground and lining ring share what is not yet released, by their radial stiffnesses.
    let liner = &model.liners["tunnel_lining"];
    let fresh = liner.at_shotcrete_capacity(40.0).unwrap();
    let r = section.radius;
    let ring = fresh.e * fresh.a / (1.0 - fresh.nu * fresh.nu) / (r * r);
    let ground = e / ((1.0 + nu) * r);
    let expected = -(1.0 - RELAXATION) * PRESSURE * r * ring / (ring + ground);
    println!("thrust {mean:.0}, analytical {expected:.0} kN/m");
    assert!((mean / expected - 1.0).abs() < 0.03);
    assert!(forces.iter().all(|n| (n / mean - 1.0).abs() < 0.05));
}

#[test]
fn lining_of_a_tunnel_in_three_parts_closes_step_by_step() {
    let section = TunnelSection {
        name: "tunnel".into(),
        center: [0.0, 0.0],
        parts: 3,
        ..TunnelSection::default()
    };
    let base = tensolyth_examples::surcharge_elastic().unwrap();
    let name = base.materials.keys().next().unwrap();
    let rock = MaterialSpec::mohr_coulomb(name, 5e5, 0.25, 250.0, 32.0, 0.0, 0.0)
        .with_rankine_apex(true);
    let model = lined_tunnel(&section, 40.0, rock);
    let res = run_model(&model).unwrap();
    let installed: Vec<usize> = res.stages.iter().map(|s| s.beams.len()).collect();
    assert_eq!(installed, [0, 1, 1, 3, 3, 4]);

    let crown = |s: &StageResult| {
        let at = |c: &[f64; 2]| c[0].abs() < 1e-6 && (c[1] - 5.0).abs() < 1e-6;
        let node = model.mesh.coords.iter().position(at).unwrap();
        s.u[node][1]
    };
    let settlement: Vec<f64> = res.stages.iter().map(|s| -1000.0 * crown(s)).collect();
    println!("crown settlement {settlement:.2?} mm");
    for s in &res.stages {
        for (tag, _) in &s.beams {
            let n = thrust(s, tag);
            let (lo, hi) = n.iter().fold((0.0_f64, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
            println!("{}: {tag} N = {lo:.0} .. {hi:.0}", s.name);
        }
    }
    assert!(settlement[0] > 1.0);
    let last = res.stages.last().unwrap();
    let heading = thrust(last, "tunnel_heading_lining");
    assert!(heading.iter().all(|&n| n < 0.0), "the heading lining is compressed");
    // With the ring closed, thrust passes from one piece to the next.
    let left = thrust(last, "tunnel_bench_lining_left");
    let across = (heading.last().unwrap(), left.first().unwrap());
    assert!((across.0 / across.1 - 1.0).abs() < 0.25, "{across:?}");
}
