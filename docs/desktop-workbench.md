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
- Right-click a tab to rename, duplicate, move, or delete the stage. Everything except renaming discards solved results. Stage edits are not part of CAD undo.

Before solving, the canvas shows how the selected stage is set up: regions coloured and labelled by material (including overrides), excavated regions as dashed outlines, supports that are not installed yet faint, restraints and loads on the remaining ground, and the piezometric line. In CAD mode, regions drawn since the last mesh show the assignments they will inherit; restraints and loads belong to mesh nodes and reappear after meshing.

## 2. Viewport Controls & CAD Shortcuts

- **Camera Navigation:**
  - **Pan:** Middle-mouse drag (or primary drag on background in `Select / Drag` and `Mesh & Results` modes).
  - **Zoom-to-Cursor:** Mouse scroll wheel scales smoothly around the world coordinate under the cursor.
  - **Fit View:** Toolbar `Fit View` button reframes active CAD or mesh extents.
- **Drafting Aids & Keyboard Shortcuts:**
  - `OSNAP` (12 px vertex snap), `ORTHO` (horizontal/vertical lock), `SNAP` (grid increment snap), and `GRID` overlay toggles in the bottom status bar.
  - `Ctrl+Z` / `Ctrl+Y` (or `Ctrl+Shift+Z`): Pre-mutation CAD Undo and Redo (up to 100 states).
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
