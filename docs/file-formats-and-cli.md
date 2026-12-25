# Project File Formats, Exports, & CLI (`tensolyth-io`, `tensolyth-cli`)

## 1. `.tlproj` Project Bundle Format

A `.tlproj` file is a Deflate-compressed ZIP archive written atomically via temporary file + rename (`save_project_bundle` / `load_project_bundle` in `crates/tensolyth-io/src/project_zip.rs`). Duplicate ZIP member names are rejected on load, `Model::validate()` is enforced, and `validate_solve_result` verifies that all deserialized nodal and Gauss-point arrays match `model.mesh`.

| Archive Member | Required | Contents |
|---|---|---|
| `manifest.json` | Optional (v1 default) | `{"app": "TensoLyth", "schema_version": 1}`; `mesh_outdated` if the drawing was edited after meshing, and `drawing_unrelated` if it is not the geometry of the model (both default to `false`) |
| `drawing.json` | Optional | Parametric 2D CAD `Drawing` (regions, holes, lines, bolts, refinement zones, mesh size) |
| `model.json` | Optional (required for headless CLI solve) | Validated `Model` (`Mesh`, `materials`, `fixities`, `stages`, `initial`, `settings`, `liners`, `bolts`, `interfaces`) |
| `results.json` | Optional | Multi-stage `SolveResult` (`StageResult` displacements, rotations, reactions, GP stresses, plastic flags, pore/excess pore pressures, nodal heads, beam N-V-M, bolt axial forces, grout bond, interface tractions and plastic slip). Files from before the last two were stored open without them |
| `srf.json` | Optional | `SrfResult` (`factor`, `bracket`, `trials`, the `critical` stage, and the `options` it was run with). `null` numbers here and in `results.json` stand for values that do not exist, such as displacements of excavated nodes |

> [!NOTE]
> Unmeshed work-in-progress CAD drawings (`drawing.json` without `model.json`) can be saved and reopened directly in `.tlproj` from the desktop workbench, and meshed `.tlproj` archives preserve the parametric CAD `Drawing` for later editing and remeshing.

## 2. Export Formats

- **Standalone Model & CAD JSON:**
  - `.json` (`save_model_json` / `load_model_json`): Standalone serialized `Model`.
  - `.tlcad.json`: Standalone serialized `Drawing`.
- **ParaView Unstructured Grid (`.vtu`, `vtk_export.rs`):**
  - Base64/XML VTK `UnstructuredGrid` exporting active continuum elements (`T3`, `T6`, `Q4`, `Q8`) with nodal `displacement`, `reaction`, Zienkiewicz-Zhu SPR `stress`, principal stresses, and pore/head fields.
- **CSV Tabular Exports (`csv_export.rs`):**
  - Nodal coordinates, displacements, reactions, and recovered SPR stresses (`export_nodes_csv`).
  - Liner `Beam2` end forces `[N, V, M]` (`export_beams_csv`).
  - Contact/interface point tables (with `plastic_slip_m` as the last column), stage history, and audit JSON (`export_contact_points_csv`, `export_contact_history_csv`, `export_contact_audit_json`).
  - Multi-point Query Line profiles (`export_query_profile_csv`).
- **HTML Summary Report (`report.rs`):**
  - Self-contained HTML stage convergence, maximum displacement, and maximum equivalent plastic strain summary with HTML-escaped stage labels.

## 3. Command-Line Interface (`tensolyth-cli`)

```powershell
# Validate a model JSON or .tlproj without solving
cargo run --release --bin tensolyth-cli -- check model.tlproj

# Solve a multi-stage model and export final-stage VTU, CSV, and updated .tlproj
cargo run --release --bin tensolyth-cli -- run model.tlproj --out solved.tlproj --vtu out.vtu --csv nodes.csv --beams-csv beams.csv --report report.html

# Run Strength Reduction Factor (SRF) slope/tunnel stability analysis
cargo run --release --bin tensolyth-cli -- srf slope.tlproj --f-first 1.0 --growth 1.5 --tol 0.01
# Keep the strength of a material and limit the factors to try
cargo run --release --bin tensolyth-cli -- srf slope.tlproj --f-max 5 --exclude rock

# List or run any of the 8 built-in geotechnical validation examples
cargo run --release --bin tensolyth-cli -- example --list
cargo run --release --bin tensolyth-cli -- example rs2_b5_embedded_tieback --vtu tieback.vtu

# Execute the built-in benchmark suite
cargo run --release --bin tensolyth-cli -- benchmark
```
