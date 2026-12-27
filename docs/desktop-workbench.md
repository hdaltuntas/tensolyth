# TensoLyth Desktop Workbench (`tensolyth-gui`)

`tensolyth-gui` (`cargo run --release --bin tensolyth`) provides a native single-binary desktop engineering workbench powered by `eframe`, `egui`, and `egui_plot`.

## 1. Guided 8-Step Geotechnical Workflow

The top workflow bar guides modeling and analysis from draft geometry to post-processing:

1. **Geometry** — Draft polygonal soil/rock layers, excavation voids, slopes, or parametric circular/NATM tunnel sections, or import 2D DXF geometry.
2. **Supports** — Place liners, double-sided interface piles/sheet-piles, single bolts, or spaced bolt patterns, and homogenize shotcrete + steel-rib sections in the Composite Lining Designer.
3. **Fixity & Load** — Configure boundary restraints (`ux`, `uy`, `rz`), stage pressures/shears, and imposed displacements on auto-classified boundary sets.
4. **Mesh** — Generate conforming `T3`, `T6`, `Q4`, or `Q8` meshes with local refinement zones, `Nodes on true arcs`, and `Radial rings` around round openings, and inspect preflight angle/area/aspect-ratio/Jacobian diagnostics.
5. **Materials** — Define Elastic, Mohr-Coulomb (with optional Rankine apex), Drucker-Prager, Von Mises, Generalized Hoek-Brown, Modified Cam-Clay, Hardening Soil, Soft Soil, or layered elastic properties, residual strength, joint sets, drainage modes, and hydraulics.
6. **Stages** — Manage staged excavations (`active_regions`), support installation (`active_structures`), relaxation (`load_split`), piezometric lines or FEA seepage BCs, and pseudo-static seismic coefficients (`kh`, `kv`).
7. **Solve / Run SRF** — Execute multi-stage nonlinear FEA or Strength Reduction Factor stability on a background worker thread with live stage/load-factor/residual feedback and cooperative cancellation (`Cancel Solve`). If CAD geometry was modified since the last mesh, clicking `Solve` or `Run SRF` automatically remeshes and transfers model definitions first.
8. **Results (Interpret)** — Inspect contours, deformed meshes, structural diagrams, yield modes, query lines, contact resultants, and equilibrium audits.

### Stage Tabs

The tabs below the canvas are visible in both `CAD Modeler` and `Mesh & Results` once a model exists. They select the one stage that the canvas, Stage Manager, and result windows all work on.

- `+` adds a stage that continues from the last one: regions, supports, material overrides, loads, imposed displacements, water, and seismic coefficients carry over, because the solver reads them as totals in every stage. `load_split`, `Reset disp`, `Drained`, and `Takes time` start fresh.
- Right-click a tab to rename, duplicate, move, or delete the stage. Everything except renaming discards solved results; the name field of the Stage Manager keeps them too.

Before solving, the canvas shows how the selected stage is set up: regions coloured and labelled by material (including overrides), excavated regions as dashed outlines, supports that are not installed yet faint, restraints and loads on the remaining ground, and the piezometric line. In CAD mode, regions drawn since the last mesh show the assignments they will inherit; restraints and loads belong to mesh nodes and reappear after meshing.

### Bolts and Anchors

`Rock Joint / Contact` draws a discontinuity between ground and ground. `Pile` can have an interface on both sides or on one, seen from its first point to its last. `Point Load` places a force by click or by coordinates in the stages in scope; it keeps its position when the mesh changes. Below the global mesh size, choose the element type and a finer mesh near excavations, supports, and joints.

`Joints...` opens the Joint Network window: parallel joints, cross-jointed beds, random Baecher joints, or Voronoi blocks, in all of the ground or in a box. `Another one` draws other joints with the same statistics. `Edit` next to a network in the Model Explorer opens it again, and `Update` replaces it. The strength of its joints is under `Structure & Interface Properties`, where an interface can be `Coulomb` or `Barton-Bandis` (`JRC`, `JCS`, `phi_r`).

The Material Library shows in red what is wrong with the values of a material. Creep of Soft Soil needs stages with a duration.

The Stage Manager sets K0, surface level, stress tensor, and water of the initial stresses, and the shotcrete stiffness per stage. K0, the van Genuchten parameters, the tilt of the permeability, water storage, and suction strength of each material are in the Material Library.

`Takes time` in the Stage Manager gives a stage a duration in days, during which the excess pore pressures of undrained materials dissipate. `Transient seepage` also lets the heads of the stage change over that time; use it with drained materials, since undrained ones already delay the change. `+ Drain` and `+ Sealed` take a named boundary from the list next to them. The Interpret window charts the largest displacement and excess pore pressure over the time of the stage. `Lets water through` for liners and `Holds water back` for joints are under `Structure & Interface Properties`. For undrained stages on `T3` meshes, turn on `Pore pressures as unknowns when undrained` in the project settings.

The tunnel designer can divide the excavation into heading, bench, and invert, line the perimeter with the section of the Lining Designer, and generate the excavation stages. Generating stages meshes the drawing and appends, for each part, one stage that excavates it and releases a share of the ground forces, and one that installs its lining and bolts. Shotcrete has the given fresh stiffness in the stage that installs it and full stiffness afterwards.

The bolt tools and the tunnel designer draw end-anchored bolts, fully bonded bolts, or tieback anchors with a grouted length. Bolts drawn with the same `Group` share properties and are installed together; an empty group makes a new one. `EA`, yield force `Ty`, and `Pre` (pretension) are per bolt in kN and divided by the out-of-plane spacing. They are set when a group is created and can be changed later under `Structure & Interface Properties`. The canvas draws grouted parts thicker.

Pretension is the tendon force before the ground and the wall yield to it, so the force after the installation stage is lower.

`Tension only (cable)` makes a bolt go slack in compression, and `Crosses the mesh` draws one that the mesh does not follow. `Geogrid / Geotextile` draws reinforcement that only pulls. Under `Structure & Interface Properties`, a liner can yield, sit off its line, and get another lining along the same line.

### Supports, Springs and Shaking of a Stage

`Supports and springs of this stage` in the Stage Manager adds supports, turns off those of the model, and places springs at nodes or beds along edges. `Pore pressure rules` sets the pore pressure of single materials, `Tunnel core` the support and softening of regions, and `Dynamic stage` the record, base, sides, and damping of an earthquake. `Motion of a Dynamic Stage` charts the watched points.

### Assigning on the Canvas

`Assign on Canvas` in the left panel works on the selected stage. `Esc` ends it.

- **Regions:** Pick a material, `Excavate`, or `Restore`, then click regions or drag a window around them. Materials apply to all stages, from this stage on, or to this stage only. Right-clicking a region offers the same without a tool.
- **Edges and corners (CAD mode):** Click to pick, double-click to follow a chain up to the next junction or sharp turn, or drag a window. `Free`, `Fix X`, `Fix Y`, and `Fix XY` replace the restraint of exactly the picked pieces in every stage. Loads (`qn`, `qt`, and a factor) and seepage conditions are added to this stage or to this and later ones. A seepage condition replaces a piezometric line in those stages.
- **Piezometric line:** Draw it with the drafting tool of that name, right-click to finish, and drag its vertices with `Select / Edit`. Later stages with the same line follow. `Excavations are pumped dry` in the Stage Manager keeps the water off the faces of excavated ground, which are otherwise under water below the line.

Assigning in CAD mode meshes the drawing first if it changed. The Stage Manager lists loads and seepage conditions for editing and deleting.

### Editing on the Canvas

`Select / Edit` selects, drags, and deletes objects.

- **Select:** Click an outline. Clicking the same place again goes on to the next object there, so a wall on the edge of a pit and the pit itself can both be reached.
- **Drag:** Vertices, bolt ends, and the center or rim of refinement zones. A region vertex takes along whatever is attached to the boundary: vertices of other regions and lines at the same place, and vertices, bolt heads, and point loads on the edges that move. These keep their position along the edge. A vertex of a selected line takes other lines and bolt heads along but leaves the regions as they are.
- A polygon cannot be drawn or dragged so that its edges cross, and a tieback cannot become shorter than its grout.
- **Delete:** `Delete` removes the selected object, or the selected vertex of a line. `Esc` gives up a drag.

### Saving

`Save` (`Ctrl+S`) writes to the file of the project and `Save As` (`Ctrl+Shift+S`) to another one. A `*` in the title bar marks unsaved work, including new results. Closing the window, opening a project, or loading an example asks first. Undoing back to the saved state removes the `*`.

## 2. Viewport Controls & CAD Shortcuts

- **Camera Navigation:**
  - **Pan:** Middle-mouse drag (or primary drag on background in `Select / Edit` and `Mesh & Results` modes).
  - **Zoom-to-Cursor:** Mouse scroll wheel scales smoothly around the world coordinate under the cursor.
  - **Fit View:** Toolbar `Fit View` button reframes active CAD or mesh extents.
- **Drafting Aids & Keyboard Shortcuts:**
  - `OSNAP`, `ORTHO` (horizontal/vertical lock), `SNAP` (grid increment snap), and `GRID` overlay toggles in the bottom status bar.
  - `OSNAP` reaches 12 px and marks what it found: square for an endpoint, triangle for a midpoint, cross for an intersection, right angle for a perpendicular from the last point, and hourglass for the nearest point on an edge. With `SNAP` on, points on an edge go to where it crosses the grid. The `...` button chooses the kinds.
  - `Ctrl+Z` / `Ctrl+Y` (or `Ctrl+Shift+Z`): Undo and redo of drawing and model edits in one order (up to 100 steps). Meshing is not a step; undoing past it brings the earlier mesh back. Results stay when only names of stages or strengths that the solver does not use change.
  - `Esc`: Drop the command being typed, then cancel drafting, dragging, or Query Line picking.
  - **Right-click**, `Enter`, or the `Finish` button: Finish the active polygon or polyline. Clicking its first point closes a polygon.
  - **Command Line** (bottom right in CAD mode): Just start typing. It takes `x,y`, `@dx,dy`, and `@L<angle_deg` for the next point, `u` to take back the last one, and `c` or `close` to close the shape.

## 3. Cached 60 FPS Post-Processing & Interpret Tools

- **`PostCache` Memoization:** Zienkiewicz-Zhu SPR nodal stress recovery (`spr_stress`), active scalar contour arrays, mesh quality diagnostics, and multi-stage gravity equilibrium budgets are cached per stage/field and invalidated only when the model or solve result changes—keeping viewport panning, zooming, and deformation-slider scrubbing smooth at 60 FPS.
- **Contours (`contour.rs`):** Elements are split at their mid-side nodes and centers and drawn as one GPU mesh that looks its values up in the palette, so colours and band limits also hold inside elements. Where a field has no values, the material colour shows.
  - **Palette:** Turbo, Viridis, Coolwarm, Blues, or Jet (classic RS2). Pore pressures and heads have a palette of their own, Blues at first.
  - **Fill:** `Smooth`, `Bands`, or `Off`, with or without contour lines between 2 to 40 bands.
  - **Scale:** the selected `Stage`, `All stages`, or a `Custom` range kept for each field. The last two do not move when the stage changes. Values beyond a custom range get the colour at its end.
  - **Stress sign:** `Tension +` as stored, or geotechnical `Compression +` with `s1` the largest compression. It applies to the canvas, Query Line (with its CSV), and the node inspector. VTU, nodal CSV, and HTML exports stay tension positive, and pore pressure is compression positive in both.
- **Fields:** Displacements, effective and total stresses, strength factor, strains (`exx`, `eyy`, volumetric `ev`, `gamma_max`, `eps_p`), pore pressures, and head. The sign switch applies to stresses and strains. Results from older files lack strength factors, strains, and total stresses until solved again.
- **Undeformed outline:** With `Deform x` above 0, thin grey lines over the contours show where the outer boundary and the edges of excavations were.
- **SRF Stability (`srf_window.rs`):** `SRF Options` opens the settings: first, smallest, and largest factor, tolerance, a search area typed in or picked with two clicks, and materials and interfaces that keep their strength. While it runs, each finished trial appears in the log and on the curve of SRF against maximum displacement. Trials without equilibrium are red along the top, since they have no displacement.
  - `Critical SRF State` next to the stage tabs shows the last stage on the verge of failure in all contours, diagrams, result windows, and VTU/CSV exports. `gamma_max [-]` shows the shear band.
- **Deformed Overlays & Yield Symbols:**
  - Scrubbing `Deform x` updates the continuum mesh, structural elements, filled `Beam2` `Axial N` / `Shear V` / `Moment M` diagrams, principal stress trajectories, boundary restraint/load symbols, and plastic markers coherently in deformed space.
  - **Bolts (`result_layers.rs`):** Axial force per bolt or grout bond along bolts and anchors. A thick red line means the bolt yields, a dashed one that the grout slips. Click a bolt to open its charts.
  - **Interfaces:** Normal pressure, shear stress, plastic slip, or opening. `Size [px]` is the length of the largest value, which is labelled.
- **Groundwater:** For stages solved with seepage conditions: the water table (`p = 0`) with its triangle, flow vectors whose length goes with the root of the velocity, and equipotentials labelled with their head. `Discharge section` takes two clicks and shows the flow through the line between them with an arrow in its direction. Every element crossed by the line counts, so end the line outside the ground to catch the whole flow.
- **Yield symbols:**
  - Plastic elements distinguish **shear yielding (`✕`)** from **tensile / apex yielding (`○`)**.
- **Data tips (`data_tips.rs`):** Rest the pointer on the ground for its coordinates, region, material, and contour value, and on a support for `N/V/M`, bolt force, or interface stresses. `Data tips` turns them off.
- **Exports (`File` menu):** VTU of the stage, PVD of all stages, CSV tables, HTML report, SVG and DXF of the contour, and a PNG of the canvas at three times the screen resolution with title block and scale bar (`snapshot.rs`). The status text tells if a file could not be written.
- **Interactive Inspection Windows:**
  - **Interpret Window:** Stage playback animation and double-click nodal stress/displacement readout, with a stage history of the value on the canvas at that node.
  - **Query Line Profile:** `Pick Line` takes corners until a double click or `Enter`; `Pick Excavation` takes the outline of the nearest excavation or tunnel with one click. One curve for each stage, and CSV export.
  - **Structural Forces:** Arc-length `N-V-M` liner charts, and axial force and grout bond along one chosen bolt with their limits.
  - **Support Capacity (`capacity_window.rs`):** Forces of a liner in the selected stage against its M-N and V-N envelopes for safety factors of 1.0, 1.2, 1.5, and 2.0, for the concrete or the steel in it. Linings from the Lining Designer bring their section along; for others, enter it in the window. Changing strengths does not discard results, and the window warns if the section does not have the stiffness the liner was solved with.
  - **Contact & Equilibrium Audits:** Tractions, gap, and slip along one chosen interface, per-stage interface normal/shear resultant forces, gap/slip counts, and global vertical force-balance verification.
