//! CSV and JSON exports for nodal results, beam N-V-M forces, contact points/history/audit,
//! and Query Line profiles.

use std::path::Path;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_fem::{SolveResult, StageResult};
use tensolyth_model::{Mesh, Model};
use tensolyth_post::{
    bolt_profiles, compute_contact_resultants, extract_contact_history, extract_contact_results,
    nodal_scalar_field, spr_stress, LineProfile, ScalarField,
};

pub fn export_nodes_csv(path: &Path, mesh: &Mesh, stage: &StageResult) -> Result<()> {
    let mut wtr = csv::Writer::from_path(path)
        .map_err(|e| TensoLythError::Io(format!("CSV open failed: {e}")))?;
    wtr.write_record([
        "node",
        "x",
        "y",
        "ux",
        "uy",
        "sxx",
        "syy",
        "szz",
        "txy",
        "von_mises",
        "eps_p",
        "pore",
        "rx",
        "ry",
    ])
    .map_err(|e| TensoLythError::Io(format!("CSV header: {e}")))?;

    let sigs = spr_stress(mesh, stage);
    let vm = nodal_scalar_field(mesh, stage, ScalarField::VonMises);
    let ep = nodal_scalar_field(mesh, stage, ScalarField::EpsP);
    let pore = nodal_scalar_field(mesh, stage, ScalarField::Pore);

    for i in 0..mesh.nn() {
        let c = mesh.coords[i];
        let u = stage.u[i];
        let s = sigs[i];
        wtr.write_record(&[
            i.to_string(),
            format!("{:.6}", c[0]),
            format!("{:.6}", c[1]),
            format!("{:.6e}", u[0]),
            format!("{:.6e}", u[1]),
            format!("{:.4}", s[0]),
            format!("{:.4}", s[1]),
            format!("{:.4}", s[2]),
            format!("{:.4}", s[3]),
            format!("{:.4}", vm[i]),
            format!("{:.6e}", ep[i]),
            format!("{:.4}", pore[i]),
            format!("{:.6e}", stage.reactions[i][0]),
            format!("{:.6e}", stage.reactions[i][1]),
        ])
        .map_err(|e| TensoLythError::Io(format!("CSV row: {e}")))?;
    }
    wtr.flush().map_err(|e| TensoLythError::Io(format!("CSV flush: {e}")))
}

pub fn export_beams_csv(path: &Path, stage: &StageResult) -> Result<()> {
    let mut wtr = csv::Writer::from_path(path)
        .map_err(|e| TensoLythError::Io(format!("CSV open failed: {e}")))?;
    // The hoop columns are only there for the rings of axisymmetric models.
    let mut header = vec!["tag", "elem", "N0", "V0", "M0", "N1", "V1", "M1"];
    if !stage.beam_hoop.is_empty() {
        header.extend(["Nhoop0", "Mhoop0", "Nhoop1", "Mhoop1"]);
    }
    wtr.write_record(header).map_err(|e| TensoLythError::Io(format!("CSV header: {e}")))?;

    for (tag, elems) in &stage.beams {
        for (e, f) in elems.iter().enumerate() {
            let mut row = vec![tag.clone(), e.to_string()];
            row.extend(f.iter().flatten().map(|v| format!("{v:.4}")));
            if !stage.beam_hoop.is_empty() {
                let ring = stage.beam_hoop.get(tag).and_then(|r| r.get(e));
                let ring = ring.copied().unwrap_or([[f64::NAN; 2]; 2]);
                row.extend(ring.iter().flatten().map(|v| format!("{v:.4}")));
            }
            wtr.write_record(&row).map_err(|e| TensoLythError::Io(format!("CSV row: {e}")))?;
        }
    }
    wtr.flush().map_err(|e| TensoLythError::Io(format!("CSV flush: {e}")))
}

/// Forces along every bolt and anchor, per bolt. Empty cells are values that do not exist.
pub fn export_bolts_csv(path: &Path, model: &Model, stage: &StageResult) -> Result<()> {
    let mut wtr = csv::Writer::from_path(path)
        .map_err(|e| TensoLythError::Io(format!("CSV open failed: {e}")))?;
    wtr.write_record([
        "tag",
        "bolt",
        "segment",
        "s0_m",
        "s1_m",
        "x0",
        "y0",
        "x1",
        "y1",
        "axial_kN",
        "axial_limit_kN",
        "bond0_kN_m",
        "bond1_kN_m",
        "bond0_limit_kN_m",
        "bond1_limit_kN_m",
        "yields",
        "slips",
    ])
    .map_err(|e| TensoLythError::Io(format!("CSV header: {e}")))?;
    let optional = |v: Option<f64>| v.map(|v| format!("{v:.4}")).unwrap_or_default();
    for bolt in bolt_profiles(model, stage) {
        for (i, p) in bolt.segments.iter().enumerate() {
            let [a, b] = p.nodes.map(|n| model.mesh.coords[n]);
            wtr.write_record(&[
                bolt.tag.clone(),
                bolt.number.to_string(),
                (i + 1).to_string(),
                format!("{:.6}", p.s[0]),
                format!("{:.6}", p.s[1]),
                format!("{:.6}", a[0]),
                format!("{:.6}", a[1]),
                format!("{:.6}", b[0]),
                format!("{:.6}", b[1]),
                format!("{:.4}", p.axial),
                format!("{:.4}", p.axial_limit),
                optional(p.bond.map(|q| q[0])),
                optional(p.bond.map(|q| q[1])),
                optional(p.bond_limit.map(|l| l[0])),
                optional(p.bond_limit.map(|l| l[1])),
                p.yields().to_string(),
                p.slips().to_string(),
            ])
            .map_err(|e| TensoLythError::Io(format!("CSV row: {e}")))?;
        }
    }
    wtr.flush().map_err(|e| TensoLythError::Io(format!("CSV flush: {e}")))
}

pub fn export_contact_points_csv(path: &Path, mesh: &Mesh, stage: &StageResult) -> Result<()> {
    let mut wtr = csv::Writer::from_path(path)
        .map_err(|e| TensoLythError::Io(format!("CSV open failed: {e}")))?;
    wtr.write_record([
        "tag",
        "elem",
        "point",
        "x",
        "y",
        "pressure_kPa",
        "shear_kPa",
        "gap_m",
        "slip_m",
        "status",
        "plastic_slip_m",
    ])
    .map_err(|e| TensoLythError::Io(format!("CSV header: {e}")))?;
    for row in extract_contact_results(mesh, stage) {
        wtr.write_record(&[
            row.tag,
            row.elem.to_string(),
            row.point.to_string(),
            format!("{:.6}", row.coord[0]),
            format!("{:.6}", row.coord[1]),
            format!("{:.4}", row.pressure),
            format!("{:.4}", row.shear),
            format!("{:.6e}", row.gap),
            format!("{:.6e}", row.slip),
            row.status.to_string(),
            format!("{:.6e}", row.plastic_slip),
        ])
        .map_err(|e| TensoLythError::Io(format!("CSV row: {e}")))?;
    }
    wtr.flush().map_err(|e| TensoLythError::Io(format!("CSV flush: {e}")))
}

pub fn export_contact_history_csv(path: &Path, model: &Model, result: &SolveResult) -> Result<()> {
    let mut wtr = csv::Writer::from_path(path)
        .map_err(|e| TensoLythError::Io(format!("CSV open failed: {e}")))?;
    wtr.write_record([
        "stage",
        "stage_name",
        "tag",
        "closed",
        "open",
        "max_pressure_kPa",
        "max_gap_m",
        "Fy_kN_m",
    ])
    .map_err(|e| TensoLythError::Io(format!("CSV header: {e}")))?;
    for h in extract_contact_history(model, result) {
        wtr.write_record(&[
            (h.stage_index + 1).to_string(),
            h.stage_name,
            h.tag,
            h.closed_count.to_string(),
            h.open_count.to_string(),
            format!("{:.4}", h.max_pressure),
            format!("{:.6e}", h.max_gap),
            format!("{:.4}", h.fy_resultant),
        ])
        .map_err(|e| TensoLythError::Io(format!("CSV row: {e}")))?;
    }
    wtr.flush().map_err(|e| TensoLythError::Io(format!("CSV flush: {e}")))
}

pub fn export_contact_audit_json(path: &Path, model: &Model, stage: &StageResult) -> Result<()> {
    let res = compute_contact_resultants(model, stage);
    let json = serde_json::to_string_pretty(&res)
        .map_err(|e| TensoLythError::Io(format!("JSON serialize failed: {e}")))?;
    std::fs::write(path, json).map_err(|e| TensoLythError::Io(format!("write failed: {e}")))
}

pub fn export_query_profile_csv(
    path: &Path,
    profile: &LineProfile,
    field_label: &str,
) -> Result<()> {
    let mut wtr = csv::Writer::from_path(path)
        .map_err(|e| TensoLythError::Io(format!("CSV open failed: {e}")))?;
    wtr.write_record(["s_m", "x_m", "y_m", field_label])
        .map_err(|e| TensoLythError::Io(format!("CSV header: {e}")))?;
    for ((&s, &c), &v) in profile.s.iter().zip(&profile.coords).zip(&profile.values) {
        wtr.write_record(&[
            format!("{s:.6}"),
            format!("{:.6}", c[0]),
            format!("{:.6}", c[1]),
            format!("{v:.6e}"),
        ])
        .map_err(|e| TensoLythError::Io(format!("CSV row: {e}")))?;
    }
    wtr.flush().map_err(|e| TensoLythError::Io(format!("CSV flush: {e}")))
}
