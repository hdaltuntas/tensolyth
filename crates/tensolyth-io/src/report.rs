//! HTML report of an analysis: what went in, how it was solved, and what came out, in one file
//! without outside resources.

use crate::figure::{chart_svg, stage_svg, Figure, Series};
use serde::Serialize;
use std::collections::BTreeSet;
use std::fmt::Write;
use std::path::Path;
use tensolyth_core::{Analysis, Drainage, Result, TensoLythError};
use tensolyth_fem::{SolveResult, SrfResult, StageResult, TimePoint};
use tensolyth_mesh::mesh_quality;
use tensolyth_model::{
    Fixity, InitialStress, InitialStressMode, LinerStrength, Model, PoreRule, Roller, SpringPlace,
    Stage, StageLoad, WaterCondition,
};
use tensolyth_post::{
    beam_force_profile, bolt_profiles, compute_contact_resultants, gravity_equilibrium_budget,
    nodal_scalar_field, support_capacity, ScalarField, SectionPart,
};

pub(crate) fn escape_html(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&#39;")
}

const BLUE: &str = "#2a78d6";
const ORANGE: &str = "#eb6834";
const GREEN: &str = "#008300";
const RED: &str = "#d03b3b";

/// A number with a few digits, whatever its size.
fn number(v: f64) -> String {
    let size = v.abs();
    if !v.is_finite() {
        "–".into()
    } else if v == 0.0 {
        "0".into()
    } else if !(0.01..1e6).contains(&size) {
        format!("{v:.3e}")
    } else {
        let decimals = (3.0 - size.log10().floor()).clamp(0.0, 4.0) as usize;
        let text = format!("{v:.decimals$}");
        match text.contains('.') {
            true => text.trim_end_matches('0').trim_end_matches('.').into(),
            false => text,
        }
    }
}

/// A table; cells are escaped. Nothing is written for one without rows.
fn table(out: &mut String, title: &str, head: &[&str], rows: &[Vec<String>]) {
    if rows.is_empty() {
        return;
    }
    let row = |tag: &str, cells: Vec<String>| {
        let cells: String =
            cells.iter().map(|c| format!("<{tag}>{}</{tag}>", escape_html(c))).collect();
        format!("<tr>{cells}</tr>\n")
    };
    let _ = write!(
        out,
        "<h3>{}</h3>\n<div class=\"wide\"><table>\n<thead>{}</thead>\n<tbody>\n{}</tbody>\n</table></div>\n",
        escape_html(title),
        row("th", head.iter().map(|h| h.to_string()).collect()),
        rows.iter().map(|r| row("td", r.clone())).collect::<String>()
    );
}

fn figure(out: &mut String, svg: &str, caption: &str) {
    let _ =
        writeln!(out, "<figure>{svg}<figcaption>{}</figcaption></figure>", escape_html(caption));
}

fn list<T: ToString>(items: impl IntoIterator<Item = T>) -> String {
    let items: Vec<String> = items.into_iter().map(|i| i.to_string()).collect();
    if items.is_empty() {
        "–".into()
    } else {
        items.join(", ")
    }
}

/// Parameters of a material law, as they are named in project files.
fn parameters(params: &impl Serialize) -> (String, String) {
    let unit = |key: &str| match key {
        "e" | "c" | "sy" | "h" | "sigci" | "sig_t" | "p_min" | "p_ref" | "e_n" | "g_n" | "e50"
        | "eoed" | "eur" | "g0" => " kPa",
        "phi" | "psi" | "angle" => "°",
        _ => "",
    };
    let Ok(serde_json::Value::Object(map)) = serde_json::to_value(params) else {
        return Default::default();
    };
    let law = map.get("model").and_then(|v| v.as_str()).unwrap_or("").replace('_', " ");
    let text = map.iter().filter(|(k, _)| *k != "model" && *k != "law").filter_map(|(k, v)| {
        let value = match v {
            serde_json::Value::Number(n) => number(n.as_f64()?),
            serde_json::Value::Bool(b) => if *b { "yes" } else { "no" }.into(),
            serde_json::Value::String(s) => s.replace('_', " "),
            // A group of further values, such as the small-strain stiffness.
            serde_json::Value::Object(_) => return Some(parameters(v).1),
            _ => return None,
        };
        Some(format!("{k} = {value}{}", unit(k)))
    });
    (law, list(text))
}

fn water(w: &WaterCondition) -> String {
    match w {
        WaterCondition::None => "dry".into(),
        WaterCondition::PiezoLine { polyline } => {
            let points = polyline.iter().map(|p| format!("({}, {})", number(p[0]), number(p[1])));
            format!("piezometric line {}", list(points))
        }
        WaterCondition::Seepage { head_bcs, flux_bcs, seepage_faces } => {
            let heads =
                head_bcs.iter().map(|h| format!("h = {} m on {}", number(h.head), h.node_set));
            let flux =
                flux_bcs.iter().map(|f| format!("q = {} m/s on {}", number(f.q), f.edge_set));
            let faces = seepage_faces.iter().map(|f| format!("seepage face {f}"));
            format!("seepage: {}", list(heads.chain(flux).chain(faces)))
        }
    }
}

fn points(line: &[[f64; 2]]) -> String {
    list(line.iter().map(|p| format!("({}, {})", number(p[0]), number(p[1]))))
}

fn pore_rule(rule: &PoreRule) -> String {
    match rule {
        PoreRule::Dry => "dry".into(),
        PoreRule::Line { polyline, hu } => {
            let hu = hu.map_or("from its slope".into(), number);
            format!("piezometric line {} with Hu {hu}", points(polyline))
        }
        PoreRule::Overburden { ru } => format!("Ru = {}", number(*ru)),
        PoreRule::Grid { points } => format!("interpolated from {} points", points.len()),
    }
}

fn support(f: &Fixity) -> String {
    let held = match f.roller {
        Some(Roller::Along(angle)) => format!("held at {}°", number(angle)),
        Some(Roller::Normal) => "held across its surface".into(),
        None => {
            let parts = [(f.ux, "x"), (f.uy, "y"), (f.rz, "rotation")];
            format!("held in {}", list(parts.iter().filter(|p| p.0).map(|p| p.1)))
        }
    };
    format!("{} {held}", f.node_set)
}

/// What a stage has beyond regions, supports, loads, and water.
fn stage_notes(s: &Stage) -> Vec<String> {
    let mut notes: Vec<String> = Vec::new();
    notes.extend(s.fixities.iter().map(support));
    notes.extend(s.released.iter().map(|set| format!("{set} released")));
    notes.extend(s.springs.iter().map(|k| {
        let [a, b] = k.stiffness.map(number);
        match &k.place {
            SpringPlace::Nodes(set) => {
                format!("springs '{}' at {set}: kx = {a}, ky = {b} kN/m/m", k.name)
            }
            SpringPlace::Bed(set) => {
                let only = if k.compression_only { ", compression only" } else { "" };
                format!("bed '{}' on {set}: kn = {a}, ks = {b} kPa/m{only}", k.name)
            }
        }
    }));
    notes.extend(
        s.pore_rules.iter().map(|(m, rule)| format!("pore pressure in {m}: {}", pore_rule(rule))),
    );
    if s.dry_excavations {
        notes.push("excavations pumped dry".into());
    }
    notes.extend(
        s.core_support.iter().map(|(r, v)| format!("core {r} still supports {} %", number(*v))),
    );
    notes.extend(
        s.core_softening.iter().map(|(r, v)| format!("core {r} softened to {} %", number(*v))),
    );
    if let Some(d) = &s.dynamics {
        let peak = |r: &[[f64; 2]]| r.iter().map(|p| p[1].abs()).fold(0.0, f64::max);
        notes.push(format!(
            "shaking for {} s in {} steps, base acceleration up to {} m/s2",
            number(d.duration),
            d.steps,
            number(peak(&d.record).max(peak(&d.vertical_record)))
        ));
        notes.extend(d.compliant_base.iter().map(|set| format!("compliant base {set}")));
        notes.extend(d.free_field.iter().map(|set| format!("free field at {set}")));
        notes.extend(d.viscous.iter().map(|set| format!("viscous boundary {set}")));
    }
    notes
}

fn initial_stress(i: &InitialStress) -> String {
    let mut text = match i.mode {
        InitialStressMode::Gravity => "gravity loading".to_string(),
        InitialStressMode::K0Field => "K0 field".to_string(),
        InitialStressMode::Field => match i.principal {
            Some(p) => format!(
                "principal stresses {} at {}°, {}, and {} kPa out of plane",
                number(p.s1),
                number(p.angle),
                number(p.s3),
                number(p.sz)
            ),
            None => "constant field".to_string(),
        },
        InitialStressMode::None => "none".to_string(),
    };
    if i.mode == InitialStressMode::K0Field {
        text += &i.k0_z.map(|k| format!(", K0 = {} out of plane", number(k))).unwrap_or_default();
        if i.locked != [0.0; 2] {
            text += &format!(", locked in {} and {} kPa", number(i.locked[0]), number(i.locked[1]));
        }
    }
    text
}

fn inputs(out: &mut String, model: &Model) {
    out.push_str("<h2>Model</h2>\n");
    let q = mesh_quality(&model.mesh);
    let elements: usize = model.mesh.continuum_blocks().map(|(_, b)| b.ne()).sum();
    let types: BTreeSet<String> =
        model.mesh.continuum_blocks().map(|(_, b)| format!("{:?}", b.etype)).collect();
    let analysis = match model.analysis {
        Analysis::PlaneStrain => "plane strain",
        Analysis::Axisymmetric => "axisymmetric",
    };
    let s = &model.settings;
    let rows = [
        ("Analysis", analysis.to_owned()),
        ("Mesh", format!("{} nodes, {elements} elements ({})", model.mesh.nn(), list(types))),
        ("Smallest angle in the mesh", format!("{:.1}°", q.min_angle_deg)),
        ("Initial stress", initial_stress(&model.initial)),
        ("Supports", list(model.fixities.iter().map(support))),
        ("Water before the first stage", water(&model.initial.water)),
        ("Solver", format!("{:?}, force tolerance {}", s.method, number(s.tol_force))),
    ];
    table(out, "Overview", &["Item", "Value"], &rows.map(|(a, b)| vec![a.into(), b]));

    let rows: Vec<_> = model
        .materials
        .iter()
        .map(|(name, m)| {
            let (law, mut params) = parameters(&m.params);
            if let Some(r) = &m.residual {
                let left = parameters(&r.strength).1;
                params += &format!("; residual at plastic strain {}: {left}", number(r.strain));
            }
            for set in &m.joint_sets {
                params += &format!("; joint set: {}", parameters(set).1);
            }
            let drainage = match m.drainage {
                Drainage::Drained => "drained",
                Drainage::UndrainedA => "undrained A",
                Drainage::UndrainedB => "undrained B",
                Drainage::UndrainedC => "undrained C",
            };
            let used = model.region_material.iter().filter(|(_, n)| *n == name).map(|(r, _)| r);
            vec![
                name.clone(),
                law,
                params,
                format!("{} / {}", number(m.gamma_unsat), number(m.gamma_sat)),
                drainage.into(),
                match m.k_angle {
                    0.0 => format!("{} / {}", number(m.k_sat[0]), number(m.k_sat[1])),
                    tilt => format!(
                        "{} / {} at {}°",
                        number(m.k_sat[0]),
                        number(m.k_sat[1]),
                        number(tilt)
                    ),
                },
                list(used),
            ]
        })
        .collect();
    let head = [
        "Material",
        "Law",
        "Parameters",
        "Unit weight unsat. / sat. [kN/m3]",
        "Drainage",
        "Permeability kx / ky [m/s]",
        "Regions",
    ];
    table(out, "Materials", &head, &rows);

    let rows: Vec<_> = model
        .liners
        .iter()
        .map(|(tag, l)| {
            let mut section = Vec::new();
            if let Some(c) = l.section.as_ref().and_then(|s| s.concrete.as_ref()) {
                section.push(format!(
                    "concrete t = {} m, fc = {} kPa, ft = {} kPa",
                    number(c.thickness),
                    number(c.compressive),
                    number(c.tensile)
                ));
            }
            if let Some(s) = l.section.as_ref().and_then(|s| s.steel.as_ref()) {
                section.push(format!(
                    "steel A = {} m2 every {} m, fy = {} kPa",
                    number(s.area),
                    number(s.spacing),
                    number(s.yield_strength)
                ));
            }
            vec![
                tag.clone(),
                number(l.e),
                number(l.a),
                number(l.i),
                number(l.a_s),
                number(l.unit_weight),
                if l.shotcrete_ea > 0.0 {
                    format!("{} %", number(l.initial_capacity_percent))
                } else {
                    "–".into()
                },
                list(section),
                match l.yields_at {
                    None => "elastic".into(),
                    Some(LinerStrength::Section) => "yields at the strength of its section".into(),
                    Some(LinerStrength::Given { compression, tension, moment }) => format!(
                        "yields at {} kN/m compression, {} kN/m tension, {} kNm/m",
                        number(compression),
                        number(tension),
                        number(moment)
                    ),
                },
                match &l.layer_of {
                    Some(line) => format!("on {line}, {} m off", number(l.offset)),
                    None => format!("{} m off", number(l.offset)),
                },
            ]
        })
        .collect();
    let head = [
        "Liner",
        "E [kPa]",
        "A [m2/m]",
        "I [m4/m]",
        "Shear area [m2/m]",
        "Unit weight [kN/m3]",
        "Fresh shotcrete stiffness",
        "Section",
        "Strength",
        "Position",
    ];
    table(out, "Liners", &head, &rows);

    let rows: Vec<_> = model
        .bolts
        .iter()
        .map(|(tag, b)| {
            let bond = b.bond.as_ref();
            vec![
                tag.clone(),
                number(b.ea),
                number(b.t_yield),
                number(b.pretension),
                number(b.spacing_out_of_plane),
                bond.map_or("–".into(), |b| number(b.stiffness)),
                bond.map_or("–".into(), |b| match b.friction * b.perimeter {
                    0.0 => number(b.strength),
                    _ => format!(
                        "{} + friction {}° over {} m",
                        number(b.strength),
                        number(b.friction),
                        number(b.perimeter)
                    ),
                }),
                if b.tension_only { "tension only" } else { "–" }.into(),
            ]
        })
        .collect();
    let head = [
        "Bolt",
        "EA [kN]",
        "Yield [kN]",
        "Pretension [kN]",
        "Spacing [m]",
        "Bond stiffness [kN/m2]",
        "Bond strength [kN/m]",
        "Notes",
    ];
    table(out, "Bolts and anchors", &head, &rows);

    let rows: Vec<_> = model
        .interfaces
        .iter()
        .map(|(tag, i)| {
            vec![
                tag.clone(),
                format!("{:?}", i.law),
                number(i.kn),
                number(i.ks),
                number(i.c),
                number(i.phi),
                number(i.psi),
                number(i.sig_t),
                if i.jcs > 0.0 {
                    format!("{} / {}", number(i.jrc), number(i.jcs))
                } else {
                    "–".into()
                },
            ]
        })
        .collect();
    let head = [
        "Interface",
        "Law",
        "kn [kPa/m]",
        "ks [kPa/m]",
        "c [kPa]",
        "phi [°]",
        "psi [°]",
        "Tensile strength [kPa]",
        "JRC / JCS [kPa]",
    ];
    table(out, "Interfaces and joints", &head, &rows);

    let regions = model.mesh.regions();
    let excavated = |s: &Stage| {
        let gone = |r: &&i32| s.active_regions.as_ref().is_some_and(|a| !a.contains(r));
        list(regions.iter().filter(gone))
    };
    let rows: Vec<_> = model
        .stages
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let loads = s.loads.iter().map(|l| match l {
                StageLoad::Edge(e) => {
                    let mut text = format!(
                        "qn = {}, qt = {} kPa on {}",
                        number(e.qn),
                        number(e.qt),
                        e.edge_set
                    );
                    if e.q != [0.0; 2] {
                        text += &format!(", qx = {}, qy = {} kPa", number(e.q[0]), number(e.q[1]));
                    }
                    if let Some(p) = &e.profile {
                        let axis = if p.vertical { "y" } else { "x" };
                        text += &format!(", times {} along {axis}", points(&p.points));
                    }
                    text
                }
                StageLoad::Point(p) => {
                    let [x, y] =
                        p.at.or(model.mesh.coords.get(p.node).copied()).unwrap_or([f64::NAN; 2]);
                    format!(
                        "({}, {}) kN at ({}, {})",
                        number(p.fx),
                        number(p.fy),
                        number(x),
                        number(y)
                    )
                }
            });
            let mut notes: Vec<String> = Vec::new();
            if s.load_split < 1.0 {
                notes.push(format!("{} % of the load change", number(100.0 * s.load_split)));
            }
            if s.reset_displacements {
                notes.push("displacements reset".into());
            }
            if s.drained {
                notes.push("excess pore pressures dissipate".into());
            }
            if let Some(t) = &s.time {
                notes.push(format!("lasts {} days", number(t.duration / 86_400.0)));
                if t.transient_seepage {
                    notes.push("transient seepage".into());
                }
            }
            notes.extend(
                s.drains
                    .iter()
                    .map(|d| format!("drain at {} (h = {} m)", d.node_set, number(d.head))),
            );
            notes.extend(s.sealed.iter().map(|set| format!("{set} is sealed")));
            if s.seismic_kh != 0.0 || s.seismic_kv != 0.0 {
                notes.push(format!("kh = {}, kv = {}", number(s.seismic_kh), number(s.seismic_kv)));
            }
            notes.extend(stage_notes(s));
            notes
                .extend(s.material_override.iter().map(|(r, m)| format!("region {r} becomes {m}")));
            vec![
                (i + 1).to_string(),
                s.name.clone(),
                excavated(s),
                list(&s.active_structures),
                list(loads),
                water(&s.water),
                list(notes),
            ]
        })
        .collect();
    let head = ["#", "Stage", "Regions without ground", "Supports", "Loads", "Water", "Notes"];
    table(out, "Construction stages", &head, &rows);
}

/// The value of largest size in a field and where it is.
fn extreme(model: &Model, values: &[f64]) -> Option<(f64, [f64; 2])> {
    let known = values.iter().zip(&model.mesh.coords).filter(|(v, _)| v.is_finite());
    known.max_by(|a, b| a.0.abs().total_cmp(&b.0.abs())).map(|(v, c)| (*v, *c))
}

fn solution(out: &mut String, model: &Model, result: &SolveResult) {
    out.push_str("<h2>Solution</h2>\n");
    let rows: Vec<_> = result
        .stages
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let budget = gravity_equilibrium_budget(model, s, i);
            let [weight, reaction, imbalance] = match &budget {
                Ok(b) => [
                    number(b.total_weight),
                    number(b.reaction_sum[1]),
                    format!("{:.2e}", b.relative_imbalance),
                ],
                Err(_) => ["–"; 3].map(String::from),
            };
            // Excavated ground has points too, which never yield.
            let ground = model.mesh.blocks.iter().zip(&s.plastic);
            let present = ground
                .filter(|(b, _)| b.region.is_some_and(|r| s.active_regions.contains(&r)))
                .flat_map(|(_, flags)| flags);
            let points = present.clone().count().max(1);
            let yielding = present.filter(|f| **f != Default::default()).count();
            vec![
                (i + 1).to_string(),
                s.name.clone(),
                s.steps.to_string(),
                s.iterations.to_string(),
                weight,
                reaction,
                imbalance,
                format!("{:.1} %", 100.0 * yielding as f64 / points as f64),
            ]
        })
        .collect();
    let head = [
        "#",
        "Stage",
        "Load steps",
        "Iterations",
        "Weight [kN/m]",
        "Vertical reaction [kN/m]",
        "Weight and reaction differ by",
        "Yielding points",
    ];
    table(out, "Convergence and balance", &head, &rows);
    out.push_str("<p class=\"note\">Reactions also carry loads, uplift, and seismic forces, so weight and reaction only agree in stages without them. Forces are per radian in axisymmetry.</p>\n");

    for s in result.stages.iter().filter(|s| !s.time_steps.is_empty()) {
        type Value = fn(&TimePoint) -> f64;
        let charts: [(&str, &str, Value); 2] = [
            ("largest displacement", "|u| [mm]", |t| 1000.0 * t.max_disp),
            ("largest excess pore pressure", "p [kPa]", |t| t.max_excess),
        ];
        for (name, unit, value) in charts {
            let points = s.time_steps.iter().map(|t| [t.time / 86_400.0, value(t)]).collect();
            let series = Series { name: name.into(), color: BLUE, points, dots: false };
            let title = format!("{}: {name}", s.name);
            figure(out, &chart_svg(&title, "Time in the stage [days]", unit, &[series]), &title);
        }
    }

    for s in &result.stages {
        let Some(d) = &s.dynamic else { continue };
        for (name, motion) in &d.points {
            for (what, unit, k) in [("displacement", "ux [m]", 0), ("acceleration", "ax [m/s2]", 4)]
            {
                let points = d.time.iter().zip(motion).map(|(&t, m)| [t, m[k]]).collect();
                let series = Series { name: what.into(), color: BLUE, points, dots: false };
                let title = format!("{}: horizontal {what} of {name}", s.name);
                figure(out, &chart_svg(&title, "Time in the stage [s]", unit, &[series]), &title);
            }
        }
    }

    let mut rows = Vec::new();
    for (i, s) in result.stages.iter().enumerate() {
        for (field, sign, name) in [
            (ScalarField::DispMag, 1.0, "Displacement [m]"),
            (ScalarField::Uy, 1.0, "Vertical displacement [m]"),
            (ScalarField::S3, -1.0, "Largest effective compression [kPa]"),
            (ScalarField::GammaMax, 1.0, "Shear strain [-]"),
            (ScalarField::Pore, 1.0, "Pore pressure [kPa]"),
        ] {
            let values: Vec<f64> =
                nodal_scalar_field(&model.mesh, s, field).iter().map(|v| v * sign).collect();
            if let Some((v, [x, y])) = extreme(model, &values).filter(|(v, _)| *v != 0.0) {
                rows.push(vec![
                    (i + 1).to_string(),
                    s.name.clone(),
                    name.into(),
                    number(v),
                    format!("({}, {})", number(x), number(y)),
                ]);
            }
        }
    }
    table(out, "Extremes in the ground", &["#", "Stage", "Value", "Extreme", "At [m]"], &rows);
}

fn supports(out: &mut String, model: &Model, result: &SolveResult) {
    let mut liners = Vec::new();
    let mut bolts = Vec::new();
    let mut contacts = Vec::new();
    for (i, s) in result.stages.iter().enumerate() {
        let stage = || vec![(i + 1).to_string(), s.name.clone()];
        for (tag, forces) in &s.beams {
            let ends = || forces.iter().flatten();
            let range = |k: usize| {
                let (lo, hi) =
                    ends().fold((f64::MAX, f64::MIN), |(lo, hi), f| (lo.min(f[k]), hi.max(f[k])));
                if lo > hi {
                    "–".into()
                } else {
                    format!("{} to {}", number(lo), number(hi))
                }
            };
            let upto: Vec<_> = result.stages[..=i].iter().enumerate().collect();
            let factor = |part| {
                let least = support_capacity(model, &upto, tag, part)?.smallest();
                Some(least[0].min(least[1]))
            };
            let safety = [("concrete", SectionPart::Concrete), ("steel", SectionPart::Steel)]
                .into_iter()
                .filter_map(|(name, part)| match factor(part)? {
                    least if least.is_finite() => Some(format!("{name} {least:.2}")),
                    _ => Some(format!("{name} without load")),
                });
            let hinges = s.beam_plastic.get(tag).map(|p| p.iter().flatten().map(|r| r.abs()));
            let hinge = match hinges.map(|h| h.fold(0.0, f64::max)) {
                Some(largest) if largest > 0.0 => number(1000.0 * largest),
                _ => "–".into(),
            };
            let around = s.beam_hoop.get(tag).into_iter().flatten().flatten().map(|f| f[0]);
            let hoop = match around.fold((f64::MAX, f64::MIN), |(l, h), n| (l.min(n), h.max(n))) {
                (lo, hi) if lo <= hi => format!("{} to {}", number(lo), number(hi)),
                _ => "–".into(),
            };
            liners.push(
                [
                    stage(),
                    vec![tag.clone(), range(0), range(1), range(2), hoop, list(safety), hinge],
                ]
                .concat(),
            );
        }
        for b in bolt_profiles(model, s) {
            let most = |f: fn(&tensolyth_post::BoltSegment) -> f64| {
                b.segments.iter().map(f).fold(0.0, f64::max)
            };
            let share = most(|p| p.axial.abs() / p.axial_limit);
            let state = [
                (b.segments.iter().any(|p| p.yields()), "yields"),
                (b.segments.iter().any(|p| p.slips()), "grout slips"),
            ];
            bolts.push(
                [
                    stage(),
                    vec![
                        b.label(),
                        number(b.length()),
                        number(most(|p| p.axial.abs())),
                        format!("{:.0} %", 100.0 * share),
                        list(state.into_iter().filter(|s| s.0).map(|s| s.1)),
                    ],
                ]
                .concat(),
            );
        }
        for c in compute_contact_resultants(model, s) {
            contacts.push(
                [
                    stage(),
                    vec![
                        c.tag.clone(),
                        number(c.max_pressure),
                        number(1000.0 * c.max_gap),
                        format!("({}, {})", number(c.force[0]), number(c.force[1])),
                    ],
                ]
                .concat(),
            );
        }
    }
    let springs: Vec<_> = result
        .stages
        .iter()
        .enumerate()
        .flat_map(|(i, s)| {
            s.springs.iter().map(move |(name, f)| {
                vec![(i + 1).to_string(), s.name.clone(), name.clone(), number(f[0]), number(f[1])]
            })
        })
        .collect();
    if liners.is_empty() && bolts.is_empty() && contacts.is_empty() && springs.is_empty() {
        return;
    }
    out.push_str("<h2>Supports and interfaces</h2>\n");
    let head = [
        "#",
        "Stage",
        "Liner",
        "N [kN/m] (tension +)",
        "V [kN/m]",
        "M [kNm/m]",
        "Hoop N [kN/m]",
        "Smallest safety factor",
        "Largest hinge rotation [mrad]",
    ];
    table(out, "Liner forces", &head, &liners);
    let head =
        ["#", "Stage", "Bolt", "Length [m]", "Largest force [kN]", "Share of yield", "State"];
    table(out, "Bolt forces", &head, &bolts);
    let head = [
        "#",
        "Stage",
        "Interface",
        "Largest pressure [kPa]",
        "Largest opening [mm]",
        match model.analysis {
            Analysis::PlaneStrain => "Effective force on face 1 [kN/m]",
            Analysis::Axisymmetric => "Effective force on face 1 [kN/rad]",
        },
    ];
    table(out, "Interfaces", &head, &contacts);
    let head = ["#", "Stage", "Spring", "Fx on the model [kN/m]", "Fy on the model [kN/m]"];
    table(out, "Springs", &head, &springs);

    let Some(last) = result.last() else { return };
    for tag in last.beams.keys() {
        let Some(p) = beam_force_profile(&model.mesh, last, tag) else { continue };
        for (name, unit, values) in [
            ("axial force", "N [kN/m]", &p.axial_n),
            ("shear force", "V [kN/m]", &p.shear_v),
            ("moment", "M [kNm/m]", &p.moment_m),
        ] {
            let points = p.s.iter().zip(values).map(|(&s, &v)| [s, v]).collect();
            let series = Series { name: name.into(), color: BLUE, points, dots: false };
            let title = format!("{tag}: {name}");
            let svg = chart_svg(&title, "Distance along the liner [m]", unit, &[series]);
            figure(out, &svg, &format!("{title} in stage '{}'", last.name));
        }
    }
}

fn strength_reduction(out: &mut String, model: &Model, srf: &SrfResult) {
    out.push_str("<h2>Strength reduction</h2>\n");
    let _ = writeln!(
        out,
        "<p>Critical strength reduction factor: <strong>{:.3}</strong> (equilibrium at {:.3}, none at {:.3}; {} trials).</p>",
        srf.factor, srf.bracket.0, srf.bracket.1, srf.trials.len()
    );
    if let Some(o) = &srf.options {
        let kept = o.excluded_materials.iter().chain(&o.excluded_interfaces);
        let area = o.search_area.map_or("whole model".into(), |[a, b]| {
            format!("({}, {}) to ({}, {})", number(a[0]), number(a[1]), number(b[0]), number(b[1]))
        });
        let rows = [
            vec!["Search area".into(), area],
            vec!["Keep their strength".into(), list(kept)],
            vec!["Tolerance".into(), number(o.tol)],
        ];
        table(out, "Settings", &["Item", "Value"], &rows);
    }
    let mut trials: Vec<_> = srf.trials.iter().collect();
    trials.sort_by(|a, b| a.factor.total_cmp(&b.factor));
    let held: Vec<[f64; 2]> = trials
        .iter()
        .filter(|t| t.converged && t.max_disp.is_finite())
        .map(|t| [1000.0 * t.max_disp, t.factor])
        .collect();
    let largest = held.iter().map(|p| p[0]).fold(0.0, f64::max);
    // Without equilibrium there is no displacement, so these stand at the end of the curve.
    let failed = trials.iter().filter(|t| !t.converged).map(|t| [largest, t.factor]).collect();
    let series = [
        Series { name: "Curve".into(), color: BLUE, points: held.clone(), dots: false },
        Series { name: "Equilibrium".into(), color: GREEN, points: held, dots: true },
        Series { name: "Failure".into(), color: RED, points: failed, dots: true },
    ];
    let svg = chart_svg("Strength reduction", "Largest displacement [mm]", "SRF", &series);
    figure(
        out,
        &svg,
        "Trials; those without equilibrium have no displacement and stand at the right edge",
    );
    if let Some(critical) = srf.critical.as_ref().and_then(|c| c.last()) {
        let shown = Figure::new("Maximum shear strain at failure", ScalarField::GammaMax);
        figure(out, &stage_svg(model, critical, &shown), "Shear band on the verge of failure");
    }
}

fn figures(out: &mut String, model: &Model, stage: &StageResult) {
    let _ = writeln!(out, "<h2>Contours of the last stage</h2>");
    for (title, field) in [
        ("Displacement", ScalarField::DispMag),
        ("Vertical effective stress", ScalarField::Syy),
        ("Maximum shear strain", ScalarField::GammaMax),
        ("Strength factor", ScalarField::StrengthFactor),
        ("Pore pressure", ScalarField::Pore),
    ] {
        let values = nodal_scalar_field(&model.mesh, stage, field);
        if values.iter().any(|v| v.is_finite() && *v != 0.0) {
            let shown = Figure::new(title, field);
            figure(
                out,
                &stage_svg(model, stage, &shown),
                &format!("{title} in stage '{}'", stage.name),
            );
        }
    }
}

const STYLE: &str = "body{font-family:system-ui,sans-serif;margin:2rem auto;padding:0 1.5rem;max-width:72rem;color:#1e293b;line-height:1.45}\
h1,h2,h3{color:#0f172a}h2{margin-top:2.2rem;border-bottom:2px solid #cbd5e1}\
table{border-collapse:collapse;width:100%;font-size:.87rem}.wide{overflow-x:auto}\
th,td{border:1px solid #cbd5e1;padding:.35rem .55rem;text-align:left;vertical-align:top}th{background:#f1f5f9}\
figure{margin:1.4rem 0;break-inside:avoid}svg{width:100%;height:auto;border:1px solid #e2e8f0}\
figcaption,.note{font-size:.85rem;color:#475569}@media print{body{margin:0;max-width:none}h2{break-after:avoid}}";

/// The whole report as an HTML page.
pub fn html_report(model: &Model, result: &SolveResult, srf: Option<&SrfResult>) -> String {
    let mut out = format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\"/>\n<title>TensoLyth Analysis Report</title>\n<style>{STYLE}</style>\n</head>\n<body>\n<h1>TensoLyth Analysis Report</h1>\n<p class=\"note\">Units: kN, m, kPa. Stresses are tension positive and pore pressures compression positive unless noted.</p>\n"
    );
    inputs(&mut out, model);
    solution(&mut out, model, result);
    supports(&mut out, model, result);
    if let Some(srf) = srf {
        strength_reduction(&mut out, model, srf);
    }
    if let Some(last) = result.last() {
        figures(&mut out, model, last);
        history(&mut out, result);
    }
    out.push_str("</body>\n</html>\n");
    out
}

/// Largest displacement over the stages.
fn history(out: &mut String, result: &SolveResult) {
    if result.stages.len() < 2 {
        return;
    }
    let largest = |s: &StageResult| {
        let sizes = s.u.iter().map(|u| u[0].hypot(u[1])).filter(|v| v.is_finite());
        1000.0 * sizes.fold(0.0, f64::max)
    };
    let points = (1..).zip(&result.stages).map(|(i, s)| [f64::from(i), largest(s)]).collect();
    let series = Series { name: "Displacement".into(), color: ORANGE, points, dots: false };
    let svg = chart_svg("Largest displacement by stage", "Stage", "|u| [mm]", &[series]);
    figure(out, &svg, "Displacements start again at zero where a stage resets them");
}

pub fn export_html_report(
    path: &Path,
    model: &Model,
    result: &SolveResult,
    srf: Option<&SrfResult>,
) -> Result<()> {
    std::fs::write(path, html_report(model, result, srf))
        .map_err(|e| TensoLythError::Io(format!("HTML write failed: {e}")))
}
