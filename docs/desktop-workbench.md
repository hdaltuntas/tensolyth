# TensoLyth Desktop Workbench (`tensolyth-gui`)

`tensolyth-gui` (`cargo run --release --bin tensolyth`) provides a native single-binary desktop engineering workbench powered by `eframe`, `egui`, and `egui_plot`.

## 1. Guided 8-Step Geotechnical Workflow

The top workflow bar guides modeling and analysis from draft geometry to post-processing:

1. **Geometry** — Draft polygonal soil/rock layers, excavation voids, slopes, or parametric circular/NATM tunnel sections, or import 2D DXF geometry.
2. **Supports** — Place liners, double-sided interface piles/sheet-piles, single bolts, or spaced bolt patterns, and homogenize shotcrete + steel-rib sections in the Composite Lining Designer.
3. **Fixity & Load** — Configure boundary restraints (`ux`, `uy`, `rz`), stage pressures/shears, and imposed displacements on auto-classified boundary sets.
4. **Mesh** — Generate conforming `T6` meshes with local circular refinement zones and inspect preflight angle/area/aspect-ratio diagnostics.
5. **Materials** — Define Elastic, Mohr-Coulomb (with optional Rankine apex), Drucker-Prager, Von Mises, Generalized Hoek-Brown, or Modified Cam-Clay properties, drainage modes, and hydraulics.
6. **Stages** — Manage staged excavations (`active_regions`), support installation (`active_structures`), relaxation (`load_split`), piezometric lines or FEA seepage BCs, and pseudo-static seismic coefficients (`kh`, `kv`).
7. **Solve / Run SRF** — Execute multi-stage nonlinear FEA or Strength Reduction Factor stability on a background worker thread with live stage/load-factor/residual feedback and cooperative cancellation (`Cancel Solve`). If CAD geometry was modified since the last mesh, clicking `Solve` or `Run SRF` automatically remeshes and transfers model definitions first.
8. **Results (Interpret)** — Inspect contours, deformed meshes, structural diagrams, yield modes, query lines, contact resultants, and equilibrium audits.

### Stage Tabs

The tabs below the canvas are visible in both `CAD Modeler` and `Mesh & Results` once a model exists. They select the one stage that the canvas, Stage Manager, and result windows all work on.

- `+` adds a stage that continues from the last one: regions, supports, material overrides, loads, imposed displacements, water, and seismic coefficients carry over, because the solver reads them as totals in every stage. `load_split`, `Reset disp`, and `Drained` start fresh.
- Right-click a tab to rename, duplicate, move, or delete the stage. Everything except renaming discards solved results.

Before solving, the canvas shows how the selected stage is set up: regions coloured and labelled by material (including overrides), excavated regions as dashed outlines, supports that are not installed yet faint, restraints and loads on the remaining ground, and the piezometric line. In CAD mode, regions drawn since the last mesh show the assignments they will inherit; restraints and loads belong to mesh nodes and reappear after meshing.

### Bolts and Anchors

`Rock Joint / Contact` draws a discontinuity between ground and ground. `Pile` can have an interface on both sides or on one, seen from its first point to its last. `Point Load` places a force by click or by coordinates in the stages in scope; it keeps its position when the mesh changes. Below the global mesh size, choose the element type and a finer mesh near excavations, supports, and joints.

The Stage Manager sets K0, surface level, stress tensor, and water of the initial stresses, and the shotcrete stiffness per stage. K0 and the van Genuchten parameters of each material are in the Material Library.

The tunnel designer can divide the excavation into heading, bench, and invert, line the perimeter with the section of the Lining Designer, and generate the excavation stages. Generating stages meshes the drawing and appends, for each part, one stage that excavates it and releases a share of the ground forces, and one that installs its lining and bolts. Shotcrete has the given fresh stiffness in the stage that installs it and full stiffness afterwards.

The bolt tools and the tunnel designer draw end-anchored bolts, fully bonded bolts, or tieback anchors with a grouted length. Bolts drawn with the same `Group` share properties and are installed together; an empty group makes a new one. `EA`, yield force `Ty`, and `Pre` (pretension) are per bolt in kN and divided by the out-of-plane spacing. They are set when a group is created and can be changed later under `Structure & Interface Properties`. The canvas draws grouted parts thicker.

Pretension is the tendon force before the ground and the wall yield to it, so the force after the installation stage is lower.

### Assigning on the Canvas

`Assign on Canvas` in the left panel works on the selected stage. `Esc` ends it.

- **Regions:** Pick a material, `Excavate`, or `Restore`, then click regions or drag a window around them. Materials apply to all stages, from this stage on, or to this stage only. Right-clicking a region offers the same without a tool.
- **Edges and corners (CAD mode):** Click to pick, double-click to follow a chain up to the next junction or sharp turn, or drag a window. `Free`, `Fix X`, `Fix Y`, and `Fix XY` replace the restraint of exactly the picked pieces in every stage. Loads (`qn`, `qt`, and a factor) and seepage conditions are added to this stage or to this and later ones. A seepage condition replaces a piezometric line in those stages.
- **Piezometric line:** Draw it with the drafting tool of that name, right-click to finish, and drag its vertices with `Select / Drag Vertex`. Later stages with the same line follow.

Assigning in CAD mode meshes the drawing first if it changed. The Stage Manager lists loads and seepage conditions for editing and deleting.

## 2. Viewport Controls & CAD Shortcuts

- **Camera Navigation:**
  - **Pan:** Middle-mouse drag (or primary drag on background in `Select / Drag` and `Mesh & Results` modes).
  - **Zoom-to-Cursor:** Mouse scroll wheel scales smoothly around the world coordinate under the cursor.
  - **Fit View:** Toolbar `Fit View` button reframes active CAD or mesh extents.
- **Drafting Aids & Keyboard Shortcuts:**
  - `OSNAP` (12 px vertex snap), `ORTHO` (horizontal/vertical lock), `SNAP` (grid increment snap), and `GRID` overlay toggles in the bottom status bar.
  - `Ctrl+Z` / `Ctrl+Y` (or `Ctrl+Shift+Z`): Undo and redo of drawing and model edits in one order (up to 100 steps). Meshing is not a step; undoing past it brings the earlier mesh back.
  - `Esc`: Cancel active multi-point CAD drafting or Query Line picking.
  - **Right-click** (or `Finish` button): Close/finalize the active polygon or polyline.
  - **CLI Coordinate Box:** Supports `"x,y"`, `"@dx,dy"`, and `"@L<angle_deg"`.

## 3. Cached 60 FPS Post-Processing & Interpret Tools

- **`PostCache` Memoization:** Zienkiewicz-Zhu SPR nodal stress recovery (`spr_stress`), active scalar contour arrays, mesh quality diagnostics, and multi-stage gravity equilibrium budgets are cached per stage/field and invalidated only when the model or solve result changes—keeping viewport panning, zooming, and deformation-slider scrubbing smooth at 60 FPS.
- **Deformed Overlays & Yield Symbols:**
  - Scrubbing `Deform x` updates the continuum mesh, structural elements, filled `Beam2` `Axial N` / `Shear V` / `Moment M` diagrams, principal stress trajectories, boundary restraint/load symbols, and plastic markers coherently in deformed space.
  - Plastic elements distinguish **shear yielding (`✕`)** from **tensile / apex yielding (`○`)**.
- **Interactive Inspection Windows:**
  - **Interpret Window:** Stage playback animation and double-click nodal stress/displacement readout.
  - **Query Line Profile:** Interactive 2-point canvas picker, multi-stage `egui_plot` comparison charts, and CSV export.
  - **Structural Forces:** Arc-length `N-V-M` liner charts and bolt/tendon peak axial force summaries.
  - **Contact & Equilibrium Audits:** Per-stage interface normal/shear resultant forces, gap/slip counts, and global vertical force-balance verification.
