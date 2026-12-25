# TensoLyth Workspace Architecture

TensoLyth is organized as a strict 10-crate Directed Acyclic Graph (DAG) across six architectural layers (`L0` through `L6`). Lower layers never depend on UI, file containers, or higher-level orchestration crates.

## Crate Layering & Responsibilities

```mermaid
flowchart TD
    Core["L0: tensolyth-core (Units, Enums, Errors)"]
    Model["L1: tensolyth-model (Mesh, MaterialSpec, Stages, Validation)"]
    Mesh["L2: tensolyth-mesh (Structured, Spade CDT, Interfaces, Sizing)"]
    Fem["L3: tensolyth-fem (Elements, Constitutive, Faer LU, Rayon, Seepage, SRF)"]
    Post["L4: tensolyth-post (SPR Recovery, Query Lines, Contact & Balance Audits)"]
    Cad["L5a: tensolyth-cad (Parametric 2D CAD, NATM Tunnel/Lining, Remesh Transfer, DXF)"]
    Io["L5b: tensolyth-io (.tlproj Bundle, Model JSON, VTU/PVD, CSV, SVG/DXF Figures, HTML Report)"]
    Ex["L6: tensolyth-examples (Validation & Geotechnical Benchmarks)"]
    Cli["L6: tensolyth-cli (Headless Runner & SRF CLI)"]
    Gui["L6: tensolyth-gui (Native eframe/egui Workbench)"]

    Core --> Model
    Model --> Mesh
    Model --> Fem
    Mesh --> Cad
    Fem --> Post
    Post --> Io
    Cad --> Io
    Mesh --> Ex
    Model --> Ex
    Io --> Cli
    Fem --> Cli
    Ex --> Cli
    Io --> Gui
    Cad --> Gui
    Post --> Gui
    Fem --> Gui
    Ex --> Gui
```

| Layer | Crate | Key Types & Responsibilities |
|---|---|---|
| **L0** | `tensolyth-core` | `Analysis` (`PlaneStrain`, `Axisymmetric`), `Drainage` (`Drained`, `UndrainedA`, `UndrainedB`, `UndrainedC`), `ElemType` (`T3`, `T6`, `Q4`, `Q8`, `Beam2`, `Bar2`, `Bond4`, `Tendon3`, `Iface4`, `Iface6`), `PlasticFlag`, `GAMMA_W`, `TensoLythError` |
| **L1** | `tensolyth-model` | `Mesh`, `ElementBlock`, `MaterialSpec`, `ConstitutiveParams`, `LinerSpec`, `BoltSpec`, `BondSlipSpec`, `InterfaceSpec`, `Fixity`, `Displacement`, `StageLoad`, `WaterCondition`, `InitialStress`, `Stage`, `SolverSettings`, `Model::validate()` |
| **L2** | `tensolyth-mesh` | `rectangle`, `rectangle_mixed`, `Domain`, `unstructured_mesh_sized` (`spade` CDT + intersection splitting + Ruppert & graded refinement), `DistanceSize`, `CompositeSize`, `add_beams`, `add_bar`, `add_embedded_bonded_bar`, `add_unbonded_tendon`, `insert_interface`, `mesh_quality` |
| **L3** | `tensolyth-fem` | `BlockGeometry`, constitutive integrators (`LinearElastic`, `MohrCoulomb`, `DruckerPrager`, `HoekBrown`, `ModifiedCamClay`, `HardeningSoil`, `SoftSoil`, `Softening`, `JointedRock`, `LayeredElastic`), `SparseBuilder` / `SparseLU` (`faer` + Ruiz equilibration + `SymbolicCache`), `solve_seepage_staged`, `solve_nonlinear`, `run_model_with_callbacks`, `strength_reduction`, `run_consolidation` |
| **L4** | `tensolyth-post` | `spr_stress` (region-grouped Zienkiewicz-Zhu SPR supporting `GaussOrder::Default` and `GaussOrder::High`), `nodal_scalar_field`, `principal_stresses`, `line_profile`, `gravity_equilibrium_budget`, `compute_contact_resultants`, `beam_force_profile` |
| **L5a** | `tensolyth-cad` | `Drawing`, `CadRegion`, `CadLine`, `CadBolt`, `auto_classify_polygon_edges`, `TunnelSection`, `LiningSystem`, `populate_missing_structure_specs`, `transfer_model`, `parse_cli_coord`, `snap_to_point`, `move_handle`, `import_dxf`, `export_dxf` |
| **L5b** | `tensolyth-io` | `ProjectBundle` (`.tlproj` ZIP archive with `manifest.json`, `drawing.json`, `model.json`, `results.json`, `srf.json`, and binary arrays), `validate_solve_result`, `export_vtu`, `export_pvd`, `export_nodes_csv`, `export_beams_csv`, `export_bolts_csv`, `export_svg`, `export_contour_dxf`, `export_contact_*`, `export_html_report` |
| **L6** | `tensolyth-examples` | Curated geotechnical benchmarks (`surcharge_elastic`, `plaxis_01a_footing`, `plaxis_bishop_slope`, `plaxis_dupuit_seepage`, `rs2_intro_tunnel_trench`, `rs2_b5_embedded_tieback`, `unilateral_contact`, `lined_tunnel`, `hoek_brown_tunnel`, `cam_clay_triaxial`, `layered_k0`, `seismic_slope`) |
| **L6** | `tensolyth-cli` | Headless batch CLI (`run`, `srf`, `check`, `example`, `benchmark`) |
| **L6** | `tensolyth-gui` | Desktop CAD + FEA + Interpret workbench (`TensoLythApp`, `PostCache`, background worker threads with cooperative `AtomicBool` cancellation) |

## End-to-End Data Lifecycle

1. **Authoring (`tensolyth-cad`):** The engineer drafts regions, voids, liners, piles, bolts, and refinement zones in a `Drawing` (or imports DXF / uses the NATM Tunnel Designer). Solid polygons automatically classify exterior edges (`bottom`, `left`, `right`, `top`, `{region}_edge_{k}`).
2. **Meshing & Topology (`tensolyth-mesh`):** `Drawing::to_mesh` compiles the `Drawing` into a `Domain`, splits intersecting constraints in `spade`, refines triangles to the composite size field, orders named edge sets deterministically along polylines, inserts `Beam2`/`Bar2` elements, and splits zero-thickness `Iface4`/`Iface6` seams (keeping buried pile toes welded and boundary node/edge sets conforming).
3. **Model Transfer & Wiring (`tensolyth-cad::transfer` + `tensolyth-model`):** `transfer_model` and `populate_missing_structure_specs` preserve prior material, stage, fixity, and load definitions across remeshing, remap point loads geometrically, and ensure every structural/interface tag in the mesh has a valid property specification verified by `Model::validate()`.
4. **Parallel Staged Solve (`tensolyth-fem`):**
   - Evaluates stage groundwater (`PiezoLine` or `Seepage` tying inactive interfaces).
   - Initializes in-situ stress (`None`, `Field`, multi-layer `K0Field` integrated to actual ground surface `y_surf(x)`, or `Gravity`).
   - Advances each construction stage across adaptive load substeps `lam_k`, committing continuum, bolt, bond-slip, and interface plastic states incrementally at each accepted substep.
   - Evaluates continuum Gauss-point constitutive return mappings and element stiffness matrices in parallel across CPU cores via `rayon` (with deterministic element-order reduction) and solves linear systems with Ruiz-equilibrated `faer` sparse LU reusing `SymbolicLu` across Newton iterations.
5. **Post-Processing & Persistence (`tensolyth-post`, `tensolyth-io`, `tensolyth-gui`):** `PostCache` memoizes Zienkiewicz-Zhu SPR nodal stresses, scalar contour fields, mesh quality, and stage equilibrium budgets for 60 FPS interactive inspection, while `.tlproj` persists the full `ProjectBundle` (`Drawing` + `Model` + `SolveResult` + `SrfResult`).
