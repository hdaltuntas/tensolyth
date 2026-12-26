# TensoLyth

![TensoLyth](assets/splash.png)

**TensoLyth** is a pure-Rust, MIT-licensed 2D plane-strain and axisymmetric geotechnical finite element analysis (FEA) suite featuring parallel sparse direct solvers (`faer` + `rayon`), staged construction, excavation & support interaction, saturated-unsaturated groundwater seepage, elasto-plasticity, Strength Reduction Factor (SRF) stability, parametric CAD/DXF modeling, and a native desktop workbench (`eframe` / `egui`).

## Workspace Architecture

| Layer | Crate | Purpose |
|---|---|---|
| L0 | `tensolyth-core` | Units, element types, analysis/drainage enums, unified error types |
| L1 | `tensolyth-model` | `Mesh`, `MaterialSpec`, boundaries, stages, `SolverSettings`, cross-reference validation |
| L2 | `tensolyth-mesh` | Structured (`T3`/`T6`/`Q4`/`Q8`) & unstructured `spade` CDT/Ruppert meshing, graded sizing, structural & zero-thickness interface topology |
| L3 | `tensolyth-fem` | Elements (`Q4` B-bar, `T3`, `T6`, `Q8`), constitutive models (Elastic, Mohr-Coulomb + Rankine apex, Drucker-Prager, Von Mises, Hoek-Brown 2002, Modified Cam-Clay, Hardening Soil, Soft Soil with creep, residual strength, layered and jointed rock), Ruiz-equilibrated `faer` parallel Sparse LU + `rayon` assembly, staged seepage, `BEAM2`/`BAR2`/`BOND4`/`TENDON3`/`IFACE` mechanics, incremental substep nonlinear solver, SRF, 1D Terzaghi consolidation |
| L4 | `tensolyth-post` | Zienkiewicz-Zhu SPR stress recovery (`Default` & `High` quadrature), principal stresses, query line profiles, contact & equilibrium audits |
| L5a | `tensolyth-cad` | Parametric 2D CAD modeler, automatic boundary edge classification, NATM tunnel & composite lining designers, remesh model transfer, DXF import/export |
| L5b | `tensolyth-io` | `.tlproj` ZIP project bundle (`Drawing` + `Model` + `SolveResult` + `SrfResult`), JSON, ParaView VTU, CSV, HTML reports |
| L6 | `tensolyth-examples` | Built-in validation benchmarks (Elastic Surcharge, PLAXIS 01A Footing, PLAXIS phi-c/Bishop Slope, PLAXIS Dupuit Seepage, RS2 Intro Tunnel/Trench, RS2 B5 Embedded Tieback, Unilateral Contact, Lined Tunnel, Hoek-Brown Tunnel, Cam-Clay Triaxial Test, Layered K0, Seismic Slope) |
| L6 | `tensolyth-cli` | Headless command-line runner (`run`, `srf`, `check`, `example`, `benchmark`) |
| L6 | `tensolyth-gui` | Native desktop workbench (`eframe` / `egui` / `egui_plot`) |

## Quick Start

```powershell
# Launch the native TensoLyth desktop workbench
cargo run --release --bin tensolyth

# Run built-in validation examples from the CLI
cargo run --release --bin tensolyth-cli -- example --list
cargo run --release --bin tensolyth-cli -- example plaxis_bishop_slope

# Run the full FEA verification & regression test suite
cargo test --workspace --release
```

## Documentation

Full technical documentation lives in [`docs/`](docs/README.md):

- [Workspace Architecture](docs/architecture.md)
- [Finite Element Engine & Geomechanics](docs/fem-and-geomechanics.md)
- [Parametric 2D CAD & Mesh Generation](docs/cad-and-meshing.md)
- [Project File Formats, Exports, & CLI](docs/file-formats-and-cli.md)
- [Desktop Workbench Guide](docs/desktop-workbench.md)
- [Verification Suite & RS2 Parity Roadmap](docs/verification-and-roadmap.md)

## Conventions

- **Units:** `kN`, `m`, `kPa`, `s`, angles in degrees. Axisymmetric quantities are **per radian** (`x = r`, `y = z`).
- **Sign convention:** **Tension positive** for continuum stress `[sxx, syy, szz, txy]`, engineering shear strain `[exx, eyy, ezz, gxy]`, and compression positive for pore water pressures `p`, `pe`.
- `EdgeLoad.qn > 0` is a compressive normal **pressure** pushing into the material.

## License

MIT — see [LICENSE](LICENSE).
