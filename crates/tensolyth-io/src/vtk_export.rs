//! ParaView VTU (XML UnstructuredGrid) export using canonical SPR stress recovery.

use base64::engine::general_purpose::STANDARD as B64;
use base64::Engine;
use std::fs::File;
use std::io::Write;
use std::path::Path;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_fem::StageResult;
use tensolyth_model::Mesh;
use tensolyth_post::{nodal_scalar_field, spr_stress, ScalarField};

fn encode_f64(data: &[f64]) -> String {
    let byte_len = (data.len() * 8) as u64;
    let mut raw = Vec::with_capacity(8 + data.len() * 8);
    raw.extend_from_slice(&byte_len.to_le_bytes());
    for &v in data {
        let clean = if v.is_finite() { v } else { 0.0 };
        raw.extend_from_slice(&clean.to_le_bytes());
    }
    B64.encode(&raw)
}

fn encode_i32(data: &[i32]) -> String {
    let byte_len = (data.len() * 4) as u64;
    let mut raw = Vec::with_capacity(8 + data.len() * 4);
    raw.extend_from_slice(&byte_len.to_le_bytes());
    for &v in data {
        raw.extend_from_slice(&v.to_le_bytes());
    }
    B64.encode(&raw)
}

fn encode_u8(data: &[u8]) -> String {
    let byte_len = data.len() as u64;
    let mut raw = Vec::with_capacity(8 + data.len());
    raw.extend_from_slice(&byte_len.to_le_bytes());
    raw.extend_from_slice(data);
    B64.encode(&raw)
}

/// Export an active stage result to ParaView `.vtu` binary XML format.
pub fn export_vtu(path: &Path, mesh: &Mesh, stage: &StageResult) -> Result<()> {
    let nn = mesh.nn();
    let mut pts = Vec::with_capacity(nn * 3);
    for c in &mesh.coords {
        pts.push(c[0]);
        pts.push(c[1]);
        pts.push(0.0);
    }

    let mut conn: Vec<i32> = Vec::new();
    let mut offsets: Vec<i32> = Vec::new();
    let mut types: Vec<u8> = Vec::new();
    let mut regions: Vec<i32> = Vec::new();

    for (_, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !stage.active_regions.contains(&reg) {
            continue;
        }
        let vtk_t = b.etype.vtk_type();
        for e in 0..b.ne() {
            for &nid in b.elem(e) {
                conn.push(nid as i32);
            }
            offsets.push(conn.len() as i32);
            types.push(vtk_t);
            regions.push(reg);
        }
    }
    let ncells = types.len();

    let mut u_vec = Vec::with_capacity(nn * 3);
    for u in &stage.u {
        u_vec.push(if u[0].is_finite() { u[0] } else { 0.0 });
        u_vec.push(if u[1].is_finite() { u[1] } else { 0.0 });
        u_vec.push(0.0);
    }

    let sigs = spr_stress(mesh, stage);
    let mut sig_flat = Vec::with_capacity(nn * 4);
    for s in &sigs {
        sig_flat.extend_from_slice(s);
    }
    let vm = nodal_scalar_field(mesh, stage, ScalarField::VonMises);
    let eps_p = nodal_scalar_field(mesh, stage, ScalarField::EpsP);
    let pore = nodal_scalar_field(mesh, stage, ScalarField::Pore);

    let mut f = File::create(path)
        .map_err(|e| TensoLythError::Io(format!("cannot create VTU file: {e}")))?;
    writeln!(f, r#"<?xml version="1.0"?>"#)
        .and_then(|_| {
            writeln!(
                f,
                r#"<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">"#
            )
        })
        .and_then(|_| writeln!(f, r#"  <UnstructuredGrid>"#))
        .and_then(|_| {
            writeln!(
                f,
                r#"    <Piece NumberOfPoints="{nn}" NumberOfCells="{ncells}">"#
            )
        })
        .and_then(|_| writeln!(f, r#"      <Points>"#))
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Float64" NumberOfComponents="3" format="binary">{}</DataArray>"#,
                encode_f64(&pts)
            )
        })
        .and_then(|_| writeln!(f, r#"      </Points>"#))
        .and_then(|_| writeln!(f, r#"      <Cells>"#))
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Int32" Name="connectivity" format="binary">{}</DataArray>"#,
                encode_i32(&conn)
            )
        })
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Int32" Name="offsets" format="binary">{}</DataArray>"#,
                encode_i32(&offsets)
            )
        })
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="UInt8" Name="types" format="binary">{}</DataArray>"#,
                encode_u8(&types)
            )
        })
        .and_then(|_| writeln!(f, r#"      </Cells>"#))
        .and_then(|_| writeln!(f, r#"      <PointData Vectors="displacement" Scalars="von_mises">"#))
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Float64" Name="displacement" NumberOfComponents="3" format="binary">{}</DataArray>"#,
                encode_f64(&u_vec)
            )
        })
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Float64" Name="stress" NumberOfComponents="4" format="binary">{}</DataArray>"#,
                encode_f64(&sig_flat)
            )
        })
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Float64" Name="von_mises" format="binary">{}</DataArray>"#,
                encode_f64(&vm)
            )
        })
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Float64" Name="eps_p" format="binary">{}</DataArray>"#,
                encode_f64(&eps_p)
            )
        })
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Float64" Name="pore_pressure" format="binary">{}</DataArray>"#,
                encode_f64(&pore)
            )
        })
        .and_then(|_| writeln!(f, r#"      </PointData>"#))
        .and_then(|_| writeln!(f, r#"      <CellData Scalars="region">"#))
        .and_then(|_| {
            writeln!(
                f,
                r#"        <DataArray type="Int32" Name="region" format="binary">{}</DataArray>"#,
                encode_i32(&regions)
            )
        })
        .and_then(|_| writeln!(f, r#"      </CellData>"#))
        .and_then(|_| writeln!(f, r#"    </Piece>"#))
        .and_then(|_| writeln!(f, r#"  </UnstructuredGrid>"#))
        .and_then(|_| writeln!(f, r#"</VTKFile>"#))
        .map_err(|e| TensoLythError::Io(format!("VTU write failed: {e}")))
}
