# Verification Suite & RS2 Parity Roadmap

## 1. Built-In Verification & Regression Suite

The verification tests live in `crates/tensolyth-fem/tests`, next to unit tests in every crate, and execute in five to twelve minutes, depending on the machine, under `--release`:

| Category | Verification Case | Reference / Target |
|---|---|---|
| **Sparse Linear Algebra** | `SparseLU` unsymmetric solve, Ruiz mixed-stiffness scaling ($10^{12}$ vs $10^0$), symbolic cache reuse, and Hager-Higham near-singular rejection | Exact residual `< 1e-12` and `Err(SingularSystem)` on rank-deficient systems |
| **Continuum Patch & SPR** | 1D confined oedometer compression across `T3`, `T6`, `Q4` (B-bar), and `Q8`, plus `GaussOrder::High` SPR stress recovery | Exact analytical settlement $u_y = -q H / E_{\text{oed}}$ and exact $\sigma_{yy} = -q, \sigma_{xx} = -K_0 q$ |
| **Planar Regions & Meshing** | Crossing, overlapping, nested, and T-junction boundaries; element size and angle limits in every face; region ID stability and assignment inheritance across CAD edits; two-layer compression on a polygon cut by a split line | Exact face areas, element area `<= 0.65 h^2`, and exact settlement $q (H_1/E_{\text{oed},1} + H_2/E_{\text{oed},2})$ |
| **Constitutive Models** | Mohr-Coulomb stiff rock ($E = 30\text{ GPa}$) + Rankine apex, triaxial compression, Von Mises equivalent plastic strain, Hoek-Brown 1D/edge/apex & $1/F$ SRF scaling, Modified Cam-Clay compression & shallow tensile cutoff | Exact yield-surface satisfaction and analytical apex/triaxial limits |
| **Advanced Laws** (`tests/material_tests.rs`, `tests/advanced_laws.rs`) | Triaxial and oedometer paths of Hardening Soil and Soft Soil, creep over time, residual strength, layered stiffness, strength of jointed rock by angle, tangents, a slope, a pit, a brittle tunnel, and tunnels in four joint networks | `E50`, `Eoed`, `Eur`, `K0nc`, `lambda*`, `kappa*`, and `mu*` come back from the tests, Jaeger's curve, closed-form closure of a brittle tunnel within 10 %, and the SRF of a block on a Barton-Bandis joint |
| ** Bearing & Cavity Benchmarks** | Prandtl strip footing ($c = 10\text{ kPa}, \phi = 0$) & Kirsch circular tunnel under isotropic in-situ field stress | Analytical Prandtl $(2 + \pi)c = 51.42\text{ kPa}$ and Kirsch hoop stress $2 p_0$ |
| **Structural & Tieback Coupling** | Timoshenko cantilever deflection, lined circular tunnel (`40%` relaxation + shotcrete hoop compression), and RS2 B5 staged sheet-pile with `TENDON3 + BOND4` tieback | Exact Przemieniecki bending + shear deflection $P L^3/(3EI) + P L/(G A_s)$ |
| **Interfaces & Contact** | Double-sided wall interface set preservation, welded buried sheet-pile toe topology, dilatant Goodman shear return & unloading history, and unilateral contact closing/opening | Positive-definite dilatant shear tangent, zero sub-toe continuum tearing, and contact resultant audit |
| **Result Diagrams & Capacity** | Equilibrium of a tieback from head to toe, interface pressure integrated along a wall, discharge through straight and slanted lines (`T3`, `T6`, `Q4`, `Q8`, axisymmetric, around a cutoff wall), M-N / V-N envelopes, and force shares of ribs and curing shotcrete | Exact uniform flow, Dupuit $k (h_1^2 - h_2^2) / 2L$ within 15 %, and shares that add up to the section forces |
| **Groundwater & Undrained** | Dupuit earth-dam steady seepage, active-set seepage face ($h \le y$), staged inactive-interface head continuity, active pit ponded water, `UndrainedA` consolidation, `UndrainedC` total-stress balance, and 1D Terzaghi $U(T_{90}) = 0.90$ | Exact boundary heads, $h \le y$ on exit face, and zero excess pore after drained consolidation |
| **Consolidation & Transient Flow** (`tests/time_dependent.rs`) | Column drained at one or both ends (`T3`, `T6`, `Q4`, `Q8`), clay on sand, an excavation in clay, undrained strip load on irregular meshes, heads after a sudden change, a draining column, tilted permeability, drains, permeable walls, sealed joints, and suction in a vertical cut | Terzaghi settlement within 1.2 % and pressure within 1.5 % of the load, heads of the diffusion equation within 0.6 % of the drop, and long-term settlement and SRF equal to the drained analysis |
| **Slope Stability & Persistence** | PLAXIS $\phi$-$c$ / Bishop slope SRF + gravity equilibrium budget + `.tlproj` full `ProjectBundle` (`Drawing` + `Model` + `SolveResult` + `SrfResult`) & VTU round-trip | Equilibrium imbalance `< 1e-3`, validated FoS bracket, and lossless CAD/model reload |
| **Supports, Loads & Field Stress** (`tests/supports_and_loads.rs`) | Oblique rollers, supports and springs by stage, load profiles, pore pressures by material, tectonic stress, core support and softening | A turned block behaves like a level one, exact spring settlements and resultants, no movement under the initial stress |
| **Yielding Linings & Reinforcement** (`tests/reinforcement.rs`) | Plastic hinges, M-N interaction, lining layers, bolts across the mesh, friction bolts, geogrids | Plastic collapse load of a propped cantilever, two layers bend like one section, crossing and conforming bolts agree |
| **Regressions** (`tests/regressions.rs`) | Wet ground at rest under every drainage and initial stress, shaft lining and round plate in axisymmetric models, softening to nothing, supports that come back, contact forces, suction and zero Poisson's ratio in SRF, small loads, names that do not exist | $N_\theta = p r$, plate deflection $q a^4 / 64 D$ within 1 %, no movement at rest, weight above an interface, and clear errors |
| **Dynamics** (`tests/dynamics.rs`) | Sudden load, wave through a compliant base, free-field sides, Rayleigh damping | Twice the static movement, the wave leaves without coming back, level ground stays level |
| **Files & Exports** | Binary results, version 1, damaged, and newer `.tlproj` files, VTU/PVD contents, bolt table, SVG/DXF figures, HTML report, and excavation outlines | Results equal bit by bit, and clear errors for damaged or newer files |

### Benchmarks

`tensolyth-cli benchmark` solves the 12 models of `tensolyth-examples` and compares each with a reference. It prints the result, the reference, the difference, and the solving time, and exits with an error if a difference is above its tolerance.

| References | Models |
|---|---|
| Closed-form or separately integrated solution | `surcharge_elastic`, `plaxis_dupuit_seepage` (Charny), `unilateral_contact`, `hoek_brown_tunnel`, `cam_clay_triaxial`, `layered_k0` |
| Bishop's method with a search for the critical circle | `plaxis_bishop_slope`, `seismic_slope` |
| The same model with elements a quarter as large | `plaxis_01a_footing` (uniform load, so a flexible footing), `rs2_intro_tunnel_trench`, `rs2_b5_embedded_tieback`, `lined_tunnel` |

The last group shows that the mesh is fine enough and that results have not changed. It does not compare with PLAXIS or RS2.

The CI workflow runs formatting, clippy, the tests, and the benchmarks on Windows, Ubuntu, and macOS. On Ubuntu it runs the tests a second time with overflow checks and debug assertions (`--profile checked`), which release builds leave out.

## 2. Roadmap Toward Full Rocscience RS2 Parity

With `P0` numerical, topological, solver (`faer` + `rayon`), and persistence defects resolved, future development is structured into three progressive milestones:

### Milestone P1 — RS2 Modeler & Planar Graph CAD Workflow
- **Automatic PSLG / DCEL Planar Face Partitioning (done):** Intersect arbitrary *External*, *Material*, *Excavation*, *Stage*, and *Joint* boundaries into a half-edge planar graph that automatically extracts minimal closed regions (so split lines partition regions directly).
- **Persistent Pre-Solve Stage Tabs & Live Canvas Styling (done):** Display bottom stage tabs in both CAD and Mesh views before solving, showing material fills, excavated voids, active supports, restraints, loads, and piezometric lines per stage.
- **Direct Pick-on-Canvas Assignment (done):** Click/paint material and excavation assignments on regions, pick boundary segments on canvas for restraints/loads/seepage BCs, and draw piezometric lines.
- **Advanced Snapping & DXF (done):** Add Nearest-Edge, Midpoint, Intersection, and Perpendicular OSNAP glyphs + expanded DXF (`ARC`, `CIRCLE`, `POLYLINE`, `bulge`, layer mapping).
- **Multi-Bench NATM & Unified CAD Tiebacks (done):** Wire `TunnelSection::{parts, heading_level, invert_level}` to auto-generate top-heading/bench/invert regions + perimeter liners, and author `TENDON3 + BOND4` grouted tiebacks directly from CAD.

### Milestone P2 — RS2 Interpret Visualization & Reporting
- **Batched GPU Contours (`egui::epaint::Mesh`, done):** Subdivide `T6`/`Q8` elements into per-vertex interpolated sub-triangles in a single GPU draw call with discrete iso-bands, contour lines, cross-stage range locking, and geotechnical compression-positive ($\sigma_1 \ge \sigma_3$) toggles.
- **SRF Critical Failure Mechanism & Curve (done):** Visualize the critical SRF shear band ($\gamma_{\max}$ maximum shear strain contour + deformed slip mechanism) and plot **SRF vs. Maximum Displacement** in Interpret.
- **Strength Factor, Total Stress & Strain Contours (done):** Strength over stress for every plastic model, total stresses, strains, and the undeformed outline over deformed results.
- **Support Capacity Envelopes & Groundwater Layers (done):** On-canvas bolt and interface diagrams with charts, **M-N / V-N liner support capacity plots**, phreatic surface ($p = 0$), Darcy flow vectors, equipotentials, and discharge sections.
- **Queries, Exports & Reports (done):** Data tips, polyline and excavation queries, stage history, `.pvd` series with structural elements, binary results in `.tlproj`, PNG/SVG/DXF figures, and a full HTML report.

### Milestone P3 — Advanced Constitutive Laws, Coupled Biot Consolidation, & Meshing
- **True 2D Coupled Biot Hydromechanical Consolidation (`u-p`) & Transient Seepage (done):** Monolithic `T6P3` / `Q8P4` and stabilized `T3` / `Q4` consolidation over the duration of a stage, transient unsaturated flow, tilted permeability, suction strength, drains, and permeable or sealed structures.
- **Advanced Soil, Rock, & Joint Models (done):** Hardening Soil (`HS` / `HS-Small`), Soft Soil, Peak-to-Residual (strain-softening) Generalized Hoek-Brown & Mohr-Coulomb, Anisotropic / Jointed Rock (ubiquitous joints), Barton-Bandis rock joints, and stochastic Discrete Fracture Network (DFN) joint generators.
- **Advanced Supports, Loads & Dynamics (done):** Yielding and layered linings, friction and cable bolts, geogrids, bolts across the mesh, staged and oblique supports, springs and Winkler beds, load profiles, pore pressures by material (`Hu`, `Ru`, grids), tectonic stresses, core support and softening, and dynamic stages with absorbing boundaries.
- **Quad-Dominant & Radial Meshing (done):** Paired quadrilaterals, rings of nodes around openings, mid-side nodes on true arcs, mesh smoothing, and Jacobian checks.
