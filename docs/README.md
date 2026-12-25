# TensoLyth Documentation

**TensoLyth** is a pure-Rust, MIT-licensed 2D plane-strain and axisymmetric geotechnical finite element analysis (FEA) suite built around high-performance parallel sparse linear algebra (`faer` + `rayon`), staged construction, elasto-plasticity, soil-structure interaction, saturated-unsaturated groundwater seepage, Strength Reduction Factor (SRF) stability, parametric CAD/DXF modeling, and a native desktop workbench (`eframe` / `egui`).

## Documentation Map

| Guide | Scope |
|---|---|
| [Architecture](architecture.md) | 10-crate layered workspace DAG (`L0`–`L6`), data lifecycle, and `faer` + `rayon` execution model |
| [FEM & Geomechanics](fem-and-geomechanics.md) | Continuum/structural/interface formulations, constitutive models, Ruiz-equilibrated sparse LU, incremental substep nonlinear solver, seepage, and SRF |
| [CAD & Meshing](cad-and-meshing.md) | Parametric 2D CAD, automatic boundary edge classification, `spade` CDT splitting & graded refinement, NATM tunnel/lining designers, and remesh transfer |
| [File Formats & CLI](file-formats-and-cli.md) | `.tlproj` bundle schema (`manifest.json`, `drawing.json`, `model.json`, `results.json`, `srf.json`, and their `.bin` arrays), VTU/PVD/CSV/SVG/DXF/HTML exports, and `tensolyth-cli` commands |
| [Desktop Workbench](desktop-workbench.md) | Guided 8-step GUI workflow, CAD drafting shortcuts, property editors, cached 60 FPS post-processing, and Interpret diagnostics |
| [Verification & Roadmap](verification-and-roadmap.md) | Analytical & benchmark verification suite and the `P1`–`P3` RS2 parity roadmap |

## Core Engineering Conventions

- **Consistent Units:** `kN`, `m`, `kPa` (`kN/m^2`), `s`, angles in **degrees**.
- **Axisymmetric Convention:** `x = r >= 0` (radial coordinate), `y = z` (vertical coordinate); internal/external forces and equilibrium budgets are integrated **per radian**.
- **Stress & Strain Sign Convention:**
  - **Continuum stress `[sxx, syy, szz, txy]`:** **Tension positive** (`s1 >= s2 >= s3`). Geotechnical compression-positive major/minor principal stresses are recovered via `PrincipalStress::geotech_sigma1()` (`-s3`) and `geotech_sigma3()` (`-s1`).
  - **Strain `[exx, eyy, ezz, gxy]`:** Tension positive, engineering shear strain `gxy = du_x/dy + du_y/dx`.
  - **Pore water pressure `p`, `pe`:** **Compression positive** (`sig_total = sig_effective - m * p`).
  - **Boundary edge traction `EdgeLoad`:** `qn > 0` is a compressive normal pressure pushing **into** the active material.
  - **Goodman / unilateral interface `[sigma_n', tau_s]`:** Tension positive for `sigma_n'`, opening positive for `gap_n`.

## Build & Verification Commands

```powershell
# Launch the native TensoLyth desktop workbench
cargo run --release --bin tensolyth

# Inspect and run built-in geotechnical validation benchmarks from the CLI
cargo run --release --bin tensolyth-cli -- example --list
cargo run --release --bin tensolyth-cli -- example plaxis_bishop_slope --vtu slope.vtu

# Run the full workspace check and verification test suite
cargo check --workspace --all-targets
cargo test --workspace --release
```
