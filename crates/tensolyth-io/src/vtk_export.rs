//! ParaView export: one VTU file (XML UnstructuredGrid) per stage and a PVD collection of them.

use crate::report::escape_html as escape;
use base64::engine::general_purpose::STANDARD as B64;
use base64::Engine;
use std::fmt::Write;
use std::path::{Path, PathBuf};
use tensolyth_core::{ElemType, Result, Stress4, TensoLythError};
use tensolyth_fem::{SolveResult, StageResult};
use tensolyth_model::Mesh;
use tensolyth_post::{
    extract_contact_results, nodal_scalar_field, spr_stress, spr_total_stress, ContactPointRow,
    ScalarField,
};

/// Bytes as VTK wants them inline: their number and then themselves.
fn encode(data: impl IntoIterator<Item = u8>) -> String {
    let mut raw = vec![0; 8];
    raw.extend(data);
    let length = (raw.len() - 8) as u64;
    raw[..8].copy_from_slice(&length.to_le_bytes());
    B64.encode(&raw)
}

fn floats(out: &mut String, name: &str, width: usize, data: &[f64]) {
    let data = encode(data.iter().flat_map(|v| v.to_le_bytes()));
    let _ = writeln!(
        out,
        r#"        <DataArray type="Float64" Name="{name}" NumberOfComponents="{width}" format="binary">{data}</DataArray>"#
    );
}

fn integers(out: &mut String, name: &str, data: &[i32]) {
    let data = encode(data.iter().flat_map(|v| v.to_le_bytes()));
    let _ = writeln!(
        out,
        r#"        <DataArray type="Int32" Name="{name}" format="binary">{data}</DataArray>"#
    );
}

/// The six components `XX YY ZZ XY YZ XZ` that ParaView takes for a symmetric tensor.
fn tensors(stress: &[Stress4]) -> Vec<f64> {
    stress.iter().flat_map(|&[xx, yy, zz, xy]| [xx, yy, zz, xy, 0.0, 0.0]).collect()
}

/// Results of elements that only some types have; the others keep `NaN`, which ParaView leaves
/// blank.
const CELL_FIELDS: [&str; 9] = [
    "axial_force",
    "shear_force",
    "moment_start",
    "moment_end",
    "bond_force",
    "contact_pressure",
    "contact_shear",
    "contact_gap",
    "contact_slip",
];

#[derive(Default)]
struct Cells {
    nodes: Vec<i32>,
    offsets: Vec<i32>,
    types: Vec<u8>,
    regions: Vec<i32>,
    structures: Vec<i32>,
    kinds: Vec<i32>,
    values: Vec<[f64; CELL_FIELDS.len()]>,
}

impl Cells {
    fn add(&mut self, nodes: &[usize], vtk: u8, kind: ElemType, region: i32, structure: i32) {
        self.nodes.extend(nodes.iter().map(|&n| n as i32));
        self.offsets.push(self.nodes.len() as i32);
        self.types.push(vtk);
        self.kinds.push(kind as i32);
        self.regions.push(region);
        self.structures.push(structure);
        self.values.push([f64::NAN; CELL_FIELDS.len()]);
    }
}

fn cells(mesh: &Mesh, stage: &StageResult) -> (Cells, Vec<String>) {
    let mut cells = Cells::default();
    let mut names: Vec<String> = Vec::new();
    for (_, b) in mesh.continuum_blocks() {
        let Some(region) = b.region.filter(|r| stage.active_regions.contains(r)) else { continue };
        for el in b.conn.chunks(b.nen()) {
            cells.add(el, b.etype.vtk_type(), b.etype, region, -1);
        }
    }
    let contacts = extract_contact_results(mesh, stage);
    let mut contact_map: std::collections::HashMap<(&str, usize), Vec<&ContactPointRow>> =
        std::collections::HashMap::new();
    for c in &contacts {
        contact_map.entry((c.tag.as_str(), c.elem)).or_default().push(c);
    }
    for (_, b) in mesh.structural_blocks() {
        let Some(tag) = b.tag.as_ref() else { continue };
        let known = stage.beams.contains_key(tag)
            || stage.bars.contains_key(tag)
            || stage.interfaces.contains_key(tag);
        if !known {
            continue;
        }
        let structure = names.iter().position(|n| n == tag).unwrap_or_else(|| {
            names.push(tag.clone());
            names.len() - 1
        }) as i32;
        for (e, el) in b.conn.chunks(b.nen()).enumerate() {
            // Lines in the ground; slip nodes have no place of their own, and the two faces of an
            // interface touch.
            let (nodes, vtk) = match b.etype {
                ElemType::Iface6 => (&el[..3], 21),
                _ => (&el[..2], 3),
            };
            cells.add(nodes, vtk, b.etype, -1, structure);
            let Some(values) = cells.values.last_mut() else { continue };
            match b.etype {
                ElemType::Beam2 => {
                    if let Some([p, q]) = stage.beams.get(tag).and_then(|f| f.get(e)) {
                        values[0] = 0.5 * (p[0] + q[0]);
                        values[1] = 0.5 * (p[1] + q[1]);
                        (values[2], values[3]) = (p[2], q[2]);
                    }
                }
                ElemType::Iface4 | ElemType::Iface6 => {
                    if let Some(own) = contact_map.get(&(tag.as_str(), e)) {
                        let mean = |f: fn(&ContactPointRow) -> f64| {
                            own.iter().map(|c| f(c)).sum::<f64>() / own.len() as f64
                        };
                        values[5] = mean(|c| c.pressure);
                        values[6] = mean(|c| c.shear);
                        values[7] = mean(|c| c.gap);
                        values[8] = mean(|c| c.slip);
                    }
                }
                _ => {
                    let axial = stage.bars.get(tag).and_then(|f| f.get(e));
                    values[0] = axial.copied().unwrap_or(f64::NAN);
                    if b.etype == ElemType::Bond4 {
                        let bond = stage.bonds.get(tag).and_then(|f| f.get(e));
                        values[4] = bond.map_or(f64::NAN, |q| 0.5 * (q[0] + q[1]));
                    }
                }
            }
        }
    }
    (cells, names)
}

/// Write a stage as a ParaView `.vtu` file: the active ground, liners, bolts, and interfaces.
///
/// Stresses are tension positive and forces are per metre out of the plane. Values that do not
/// exist are `NaN`, but displacements are zero there so that the grid can be warped.
pub fn export_vtu(path: &Path, mesh: &Mesh, stage: &StageResult) -> Result<()> {
    let (cells, names) = cells(mesh, stage);
    let points: Vec<f64> = mesh.coords.iter().flat_map(|c| [c[0], c[1], 0.0]).collect();
    let vectors = |v: &[[f64; 2]]| -> Vec<f64> {
        let finite = |x: f64| if x.is_finite() { x } else { 0.0 };
        v.iter().flat_map(|p| [finite(p[0]), finite(p[1]), 0.0]).collect()
    };

    let mut out = String::from("<?xml version=\"1.0\"?>\n");
    out.push_str("<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n");
    out.push_str("  <UnstructuredGrid>\n");
    if !names.is_empty() {
        // Text goes into VTK as character codes with a zero after each name.
        let codes = names.iter().flat_map(|n| n.bytes().chain([0]));
        let codes: Vec<String> = codes.map(|b| b.to_string()).collect();
        let _ = writeln!(
            out,
            "    <FieldData>\n        <DataArray type=\"String\" Name=\"structure_names\" NumberOfTuples=\"{}\" format=\"ascii\">{}</DataArray>\n    </FieldData>",
            names.len(),
            codes.join(" ")
        );
    }
    let _ = writeln!(
        out,
        "    <Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">\n      <Points>",
        mesh.nn(),
        cells.types.len()
    );
    floats(&mut out, "points", 3, &points);
    out.push_str("      </Points>\n      <Cells>\n");
    integers(&mut out, "connectivity", &cells.nodes);
    integers(&mut out, "offsets", &cells.offsets);
    let _ = writeln!(
        out,
        r#"        <DataArray type="UInt8" Name="types" format="binary">{}</DataArray>"#,
        encode(cells.types.iter().copied())
    );
    out.push_str(
        "      </Cells>\n      <PointData Vectors=\"displacement\" Scalars=\"von_mises\">\n",
    );
    floats(&mut out, "displacement", 3, &vectors(&stage.u));
    floats(&mut out, "reaction", 3, &vectors(&stage.reactions));
    let effective = spr_stress(mesh, stage);
    let total = spr_total_stress(mesh, stage);
    for (name, stress) in [("stress", &effective), ("total_stress", &total)] {
        if stress.iter().any(|s| s[0].is_finite()) {
            floats(&mut out, name, 6, &tensors(stress));
        }
    }
    for (name, field) in
        [("s1", ScalarField::S1), ("s3", ScalarField::S3), ("von_mises", ScalarField::VonMises)]
    {
        let values = effective.iter().map(|s| field.of_stress(s).unwrap_or(f64::NAN));
        floats(&mut out, name, 1, &values.collect::<Vec<_>>());
    }
    for (name, field) in [
        ("eps_p", ScalarField::EpsP),
        ("gamma_max", ScalarField::GammaMax),
        ("volumetric_strain", ScalarField::Ev),
        ("strength_factor", ScalarField::StrengthFactor),
        ("pore_pressure", ScalarField::Pore),
        ("excess_pore_pressure", ScalarField::ExcessPore),
        ("head", ScalarField::Head),
    ] {
        let values = nodal_scalar_field(mesh, stage, field);
        if values.iter().any(|v| v.is_finite()) {
            floats(&mut out, name, 1, &values);
        }
    }
    if let Some(motion) = &stage.dynamic {
        if motion.peak_acceleration.len() == mesh.nn() {
            floats(&mut out, "peak_acceleration", 1, &motion.peak_acceleration);
        }
    }
    out.push_str("      </PointData>\n      <CellData Scalars=\"region\">\n");
    integers(&mut out, "region", &cells.regions);
    integers(&mut out, "structure", &cells.structures);
    integers(&mut out, "element_type", &cells.kinds);
    for (k, name) in CELL_FIELDS.iter().enumerate() {
        let values: Vec<f64> = cells.values.iter().map(|v| v[k]).collect();
        if values.iter().any(|v| v.is_finite()) {
            floats(&mut out, name, 1, &values);
        }
    }
    out.push_str("      </CellData>\n    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n");
    std::fs::write(path, out).map_err(|e| TensoLythError::Io(format!("VTU write failed: {e}")))
}

/// Write every stage as a VTU file next to a `.pvd` collection, which ParaView opens as a series
/// with the stage number as its time. Returns the files written, the collection first.
pub fn export_pvd(path: &Path, mesh: &Mesh, result: &SolveResult) -> Result<Vec<PathBuf>> {
    let path = path.with_extension("pvd");
    let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("stage").to_owned();
    let mut files = vec![path.clone()];
    let mut out = String::from("<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"1.0\" byte_order=\"LittleEndian\">\n  <Collection>\n");
    for (i, stage) in result.stages.iter().enumerate() {
        let name = format!("{stem}_{:03}.vtu", i + 1);
        let file = path.with_file_name(&name);
        export_vtu(&file, mesh, stage)?;
        let _ = writeln!(
            out,
            "    <DataSet timestep=\"{}\" group=\"\" part=\"0\" name=\"{}\" file=\"{}\"/>",
            i + 1,
            escape(&stage.name),
            escape(&name)
        );
        files.push(file);
    }
    out.push_str("  </Collection>\n</VTKFile>\n");
    std::fs::write(&path, out).map_err(|e| TensoLythError::Io(format!("PVD write failed: {e}")))?;
    Ok(files)
}
