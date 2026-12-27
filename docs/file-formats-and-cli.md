# Project File Formats, Exports, & CLI (`tensolyth-io`, `tensolyth-cli`)

## 1. `.tlproj` Project Bundle Format

A `.tlproj` file is a Deflate-compressed ZIP archive written atomically via temporary file + rename (`save_project_bundle` / `load_project_bundle` in `crates/tensolyth-io/src/project_zip.rs`). Duplicate ZIP member names are rejected on load, `Model::validate()` is enforced, and `validate_solve_result` verifies that all deserialized nodal and Gauss-point arrays match `model.mesh`.

| Archive Member | Required | Contents |
|---|---|---|
| `manifest.json` | Optional (v1 default) | `{"app": "TensoLyth", "schema_version": 2}`. Files of a newer version are refused with a message; `mesh_outdated` if the drawing was edited after meshing, and `drawing_unrelated` if it is not the geometry of the model (both default to `false`) |
| `drawing.json` | Optional | Parametric 2D CAD `Drawing` (regions, holes, lines, bolts, refinement zones, mesh size) |
| `model.json` | Optional (required for headless CLI solve) | Validated `Model` (`Mesh`, `materials`, `fixities`, `stages`, `initial`, `settings`, `liners`, `bolts`, `interfaces`) |
| `results.json`, `results.bin` | Optional | Multi-stage `SolveResult` (`StageResult` displacements, rotations, reactions, GP stresses, plastic flags, pore/excess pore pressures, nodal heads, beam N-V-M, bolt axial forces, grout bond, interface tractions and plastic slip). Files from before the last two were stored open without them |
| `srf.json`, `srf.bin` | Optional | `SrfResult` (`factor`, `bracket`, `trials`, the `critical` stage, and the `options` it was run with). `null` numbers here and in `results.json` stand for values that do not exist, such as displacements of excavated nodes |

The `.bin` members hold the large arrays of results (displacements, reactions, stresses, strains, plastic flags, pore pressures, heads) as named little-endian lists that come back bit by bit. The JSON members keep everything else. Version 1 files have it all in JSON and still open; versions of TensoLyth from before version 2 cannot read the results in new files.

> [!NOTE]
> Unmeshed work-in-progress CAD drawings (`drawing.json` without `model.json`) can be saved and reopened directly in `.tlproj` from the desktop workbench, and meshed `.tlproj` archives preserve the parametric CAD `Drawing` for later editing and remeshing.

## 2. Export Formats

- **Standalone Model & CAD JSON:**
  - `.json` (`save_model_json` / `load_model_json`): Standalone serialized `Model`.
  - `.tlcad.json`: Standalone serialized `Drawing`.
- **ParaView Unstructured Grid (`.vtu`, `vtk_export.rs`):**
  - Base64/XML VTK `UnstructuredGrid` exporting active continuum elements (`T3`, `T6`, `Q4`, `Q8`) with nodal `displacement`, `reaction`, Zienkiewicz-Zhu SPR `stress`, principal stresses, and pore/head fields.
  - Active liners, bolts, anchors, and interfaces are line cells with their forces (`axial_force`, `shear_force`, `moment_start`, `moment_end`, `bond_force`, `contact_*`). `stress` and `total_stress` are symmetric 3D tensors with 6 components. Missing values are `NaN`.
  - `export_pvd` writes a `.vtu` for each stage and a `.pvd` that opens them as a time series.
- **CSV Tabular Exports (`csv_export.rs`):**
  - Nodal coordinates, displacements, reactions, and recovered SPR stresses (`export_nodes_csv`).
  - Liner `Beam2` end forces `[N, V, M]` (`export_beams_csv`), with the hoop force and moment in four more columns for axisymmetric models.
  - Axial force and grout bond along bolts and anchors with their limits (`export_bolts_csv`).
  - Contact/interface point tables (with `plastic_slip_m` as the last column), stage history, and audit JSON (`export_contact_points_csv`, `export_contact_history_csv`, `export_contact_audit_json`). Resultants are those of the effective tractions on face 1, without the water in the joint, and per radian in axisymmetric models.
  - Multi-point Query Line profiles (`export_query_profile_csv`).
- **Figures (`figure.rs`):**
  - `.svg`: contour bands of one field with the supports, the water table, legend, title, and scale bar.
  - `.dxf`: contour lines on one layer per level with the value as elevation, plus outlines and supports. Coordinates are in metres and undeformed.
- **HTML Report (`report.rs`):**
  - One file without outside resources: materials, section properties, stage sequence, convergence and balance of each stage, extremes with their place, liner, bolt, and interface forces with safety factors where the section is known, N-V-M charts, contours of the last stage, and the strength reduction with its curve and shear band.

## 3. Command-Line Interface (`tensolyth-cli`)

```powershell
# Validate a model JSON or .tlproj without solving
cargo run --release --bin tensolyth-cli -- check model.tlproj

# Solve a multi-stage model and write final-stage VTU and CSV, a report, and the solved .tlproj
cargo run --release --bin tensolyth-cli -- run model.tlproj --save solved.tlproj --vtu out.vtu --csv nodes.csv --beams-csv beams.csv --html report.html
# One stage, or all of them (writes out.pvd, out_001.vtu, out_002.vtu, bolts_001.csv, ...)
cargo run --release --bin tensolyth-cli -- run model.tlproj --stage 2 --svg stage2.svg --dxf stage2.dxf --field syy
cargo run --release --bin tensolyth-cli -- run model.tlproj --all-stages --vtu out.vtu --bolts-csv bolts.csv

# Run Strength Reduction Factor (SRF) slope/tunnel stability analysis
cargo run --release --bin tensolyth-cli -- srf slope.tlproj --f-first 1.0 --growth 1.5 --tol 0.01
# Keep the strength of a material and limit the factors to try
cargo run --release --bin tensolyth-cli -- srf slope.tlproj --f-max 5 --exclude rock
# Write the critical state, on the verge of failure
cargo run --release --bin tensolyth-cli -- srf slope.tlproj --vtu critical.vtu --svg band.svg --field gamma-max --html report.html --save solved.tlproj
# If the model does not stand at full strength (SRF < 1), both files hold the strength reduction alone

# List or run any of the 12 built-in geotechnical validation examples
cargo run --release --bin tensolyth-cli -- example --list
cargo run --release --bin tensolyth-cli -- example rs2_b5_embedded_tieback --vtu tieback.vtu

# Solve all examples and compare them with their references
cargo run --release --bin tensolyth-cli -- benchmark
```
