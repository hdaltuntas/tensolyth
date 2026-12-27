# Finite Element Engine & Geomechanics (`tensolyth-fem`)

## 1. Continuum Elements (`elements.rs`)

TensoLyth supports 2D **Plane Strain** and **Axisymmetric** (`x = r`, `y = z`, integrated per radian) continuum blocks:

- **`T3`:** 3-node linear triangle (`1` GP default, `3` GPs under `GaussOrder::High`).
- **`T6`:** 6-node quadratic triangle (`3` GPs default, `6` GPs under `GaussOrder::High`) — recommended default for plasticity and slope SRF.
- **`Q4`:** 4-node bilinear quadrilateral with **Hughes B-bar** volumetric strain-projection (`2x2` default, `3x3` under `GaussOrder::High`) to prevent volumetric locking in undrained and low-dilation plastic flows.
- **`Q8`:** 8-node serendipity quadratic quadrilateral (`3x3` Gauss quadrature, or `2x2` under `GaussOrder::Reduced`, which keeps it from locking in undrained stages).

## 2. Constitutive Models (`materials/*`)

All active continuum constitutive models implement `ConstitutiveModel: Send + Sync` and return consistent elasto-plastic tangent matrices (`D_ep`). Laws 1-5 have **analytical consistent elasto-plastic tangent matrices** (`D_ep`), including the exact coaxial principal-axis spin modulus `G_spin` in principal-space models:

1. **Linear Elastic (`elastic.rs`):** Isotropic Hookean elasticity (`E, nu`).
2. **Mohr-Coulomb (`mohr_coulomb.rs`):** Exact multi-surface active-set return mapping in sorted principal stress space (`s1 >= s2 >= s3`), handling single shear/tension planes, two-surface shear-shear and shear-tension edges, and three-surface corners/apices, including those where the tension cutoff meets the shear planes (optional Rankine apex `c * cot(phi)` or explicit tension cutoff `sig_t`, stabilized by `apex_stiffness_ratio`).
3. **Drucker-Prager & Von Mises (`drucker_prager.rs`):** Smooth conical / cylindrical return mapping with inscribed, circumscribed, or plane-strain Mohr-Coulomb matching (`DpMatch`), linear isotropic hardening `h`, and exact equivalent plastic strain `q[0] = sqrt(2/3 * e_p : e_p)`. With softening (`h < 0`), the strength ends at zero, also within a step. A strength reduction divides `h` as well.
4. **Generalized Hoek-Brown 2002 (`hoek_brown.rs`):**
   - Computes `(mb, s, a)` from `(GSI, mi, D)` with optional Hoek-Diederichs blast-disturbance modulus reduction (`MaterialSpec::with_disturbance`).
   - Uses guarded 1D Newton-bisection on the smooth main surface, exact analytical 1D reduction on left (`s1 == s2`) and right (`s2 == s3`) triaxial edges, and an explicit tensile-apex flow-cone check so compressive rock states never jump to the tensile apex.
5. **Modified Cam-Clay (`mcc.rs`):**
   - Borja & Lee (1990) implicit logarithmic pressure-dependent elasticity (`K(p) = ((1 + e0)/kappa) * (p + p_min)`) coupled with a local damped 3x3 Newton solver in `(p, pc, dlam)`.
   - Includes the exact Borja-Lee hypoelastic derivative `dg_tr / d(dv) = beta * g_tr` in both elastic and elasto-plastic consistent tangents and projects tensile shallow-crust states cleanly onto the zero-confinement origin (`PlasticFlag::Apex`).
   - The preconsolidation pressure is `OCR` times that of the initial stress. As for laws 6-9, `OCR` has no effect with gravity loading.
6. **Hardening Soil (`hardening_soil.rs`):**
   - Hyperbolic shear hardening from `E50`, an elliptic cap for compression from `Eoed` and `K0nc`, and unloading with `Eur`. All stiffnesses follow the smaller compression with the exponent `m`, starting from `p_ref`. Dilation follows Rowe, without contraction below the critical state angle.
   - `SmallStrain` adds the stiffness `G0` at small strains, falling with the shear strain since the last turn of the loading (`gamma_07`).
   - The cap uses the von Mises stress instead of the skewed one of the original paper, which is the same on the oedometer path. `Eur` must exceed `2 E50 / (2 - Rf)`.
7. **Soft Soil & Soft Soil Creep (`soft_soil.rs`):** Volume follows the logarithm of the stress with `lambda*` in first loading and `kappa*` otherwise. With `mu*` the clay creeps instead of yielding in compression, so first loading needs time: only stages with a duration (`Stage::time`) creep.
8. **Peak & Residual Strength (`softening.rs`):** `MaterialSpec::residual` lets Mohr-Coulomb and Hoek-Brown rock fall to a residual strength at a given plastic strain, or at once if that is 0 (brittle). There is no internal length, so failing bands are one element wide and results depend on the mesh.
9. **Layered & Jointed Rock (`elastic.rs`, `jointed.rs`):** `TransverselyIsotropic` has other stiffnesses along and across its layers. `MaterialSpec::joint_sets` adds close parallel joints with their own strength (ubiquitous joints) to any law of constant stiffness.

Laws 6-9 return to all of their yield surfaces together (`surfaces.rs`) and use tangents found by differences. Their state starts from the initial stresses and `OCR`. With gravity loading the ground is loaded for the first time, so there `OCR` has no effect; use the K0 field for overconsolidated ground.

## 3. Drainage & Groundwater Coupling (`pore.rs`, `seepage.rs`, `coupled.rs`)

- **Drainage Modes:**
  - `Drained`: Zero excess pore pressure; effective stress equals total stress plus steady pore pressure (`sig_tot = sig_eff - m * p`).
  - `UndrainedA` (Effective strength `c', phi'` + pore-water bulk stiffness `Kw / n`, defaulting to `100 * K_eff`) and `UndrainedB` (`phi = 0, c = su` + `Kw / n`): Accumulate incremental excess pore pressure `pe_new = pe_old - (Kw / n) * deps_v`, dissipated when a later stage sets `stage.drained = true`.
  - `UndrainedC`: Total-stress undrained analysis (`phi_u = 0, c = su, E_u, nu_u`); steady Biot pore forces are skipped automatically to prevent double counting. The stresses of these regions are total, so `K0Field` applies K0 to the whole vertical stress there, and interfaces and friction bolts beside them take the pore pressure off it.
- **Consolidation (`coupled.rs`, `Stage::time`):** In a stage with a duration, the excess pore pressures of `UndrainedA` and `UndrainedB` ground are unknowns next to the displacements, and both are solved together (Biot's `u-p` equations, backward Euler).
  - The pressures live at the element corners (`T6P3`, `Q8P4`). `T3` and `Q4` get the pressure-projection term of Bochev and Dohrmann.
  - Water leaves through free surfaces, into `Drained` ground, at drains, and where a head or seepage face is set. It does not leave where the model was cut out of the ground (edges fixed across their direction), along watertight liners, or through the node sets in `Stage::sealed`.
  - Time steps grow in proportion to their number, since pressures change fastest at first. Loads of the stage grow evenly over its duration; put a sudden load in a stage without time before it.
  - Ground that fails can keep moving in ever smaller steps. A time step cut into more than 100 parts stops the analysis with that message.
  - `SolverSettings::mixed_undrained` uses the same unknowns in stages without time. In undrained stages, `T3` settles only a small part of the right amount without it.
  - Interfaces have no excess pore pressure of their own; it is part of their normal stress.
- **Saturated-Unsaturated Seepage (`seepage.rs`):**
  - Solves $\nabla \cdot (\mathbf{K}_{\text{sat}} k_r(\psi) \nabla h) = 0$ with van Genuchten-Mualem relative permeability $k_r(\psi)$, Picard relaxation, and active-set seepage-face boundary switching ($h = y$ under outflow, zero-flux when inflow would be required).
  - `solve_seepage_staged` ties hydraulic head DOFs across interfaces except where an active wall or lining runs along them. Un-installed walls and rock joints therefore let water through. `LinerSpec::permeable` opens a liner, and `InterfaceSpec::impermeable` closes a joint.
  - `MaterialSpec::k_angle` tilts the axes of the permeability.
  - `Stage::drains` limits the head at a node set. A drain only takes water; where the head is lower, it does nothing.
  - **Transient (`StageTime::transient_seepage`):** Heads start from those of the stage before and change over the duration, with specific storage `storage`, and pores that empty along the van Genuchten curve (`porosity`, `residual_saturation`). The mixed form of Celia et al. (1990) loses no water in long steps. The heads do not depend on the deformation of the ground, and the deformation sees those at the end of the stage, reached evenly over its duration. Use it with `Drained` materials: in `UndrainedA` and `UndrainedB` ground the excess pressures already delay the change of the heads, so transient heads would delay it twice. Steady heads are right there. For a drawdown, make the slope a seepage face and also set the lowered head on it: nodes above that head act as seepage face.
- **Suction (`MaterialSpec::suction`):** Ignored by default. `Saturation` counts the effective saturation times the suction as effective stress (Bishop), and `Angle` counts `tan(phi_b) / tan(phi)` of it. Both stop at a limit. A strength reduction lowers `phi_b` like `phi`, so the strength from suction is divided by the factor as well.
- **Submerged Ponded Water Tractions (`pore.rs`):**
  - `add_submerged_boundary_pressure` dynamically detects active exposed continuum faces (`count == 1` among active regions, including newly excavated submerged pit/trench floors and walls) in both `PiezoLine` and `Seepage` (`HeadBC`) modes while skipping normal-restrained far-field truncation boundaries.
  - By default an excavation below the water table is full of water. `Stage::dry_excavations` pumps it dry: faces whose ground was taken out carry no water pressure, while lakes on ground that was never excavated stay. The water table itself does not change, so lower it below the floor of an open pit as well, or the floor is lifted.

## 4. Structural & Interface Elements (`structural.rs`, `assembly.rs`)

- **Timoshenko Liners / Walls (`BEAM2`):** Exact Przemieniecki (1968) plane-strain (`E / (1 - nu^2)`) and axisymmetric (`r`-weighted) Timoshenko beam element with zero shear locking, gravity/seismic self-weight (`unit_weight * a`), and installation-stage green-shotcrete stiffness scaling (`initial_capacity_percent`). When the shotcrete cures in the next stage, the forces already in the lining stay; the full stiffness applies to later deformation only. `Stage::liner_capacity` gives the stiffness for a stage explicitly. A support that is taken out and activated again later is a new one: it starts without force, and shotcrete starts green.
  - **Rings:** In axisymmetric models a liner is a shell of revolution. The hoop strain `u_r / r` gives a hoop force `N = E' A (u_r / r + nu e_s)`, and the turn of the wall a hoop moment, both coupled with those along the element. `StageResult::beam_hoop` holds them. The hoop stiffness is that of the section per metre, so it is too high for walls of separate piles or sheets with loose joints. Liners that yield (`yields_at`) are not available here.
- **Bolts & Pretensioned Tiebacks (`BAR2`, `BOND4`, `TENDON3`):**
  - `BAR2`: End-anchored bolt with out-of-plane spacing, pretension, and incremental elasto-plastic yield history (`+- T_y`).
  - `BOND4`: 4-node (`[host0, host1, slip0, slip1]`) embedded grouted bar with dedicated scalar slip DOFs and incremental 2-point Newton-Cotes elastic-perfectly-plastic bond-slip springs (`k_bond`, `tau_max`).
  - `TENDON3`: 3-node (`[head_node, tail_host, tail_slip]`) unbonded pretensioned free-length tendon connected in series to a `BOND4` grouted anchor zone.
- **Interfaces & Rock Joints (`IFACE4`, `IFACE6`):**
  - Inactive interfaces tie `face2` DOFs to `face1` DOFs via Union-Find in `DofMap` with an explicit `owner_mask`.
  - An element of an active interface transmits traction only while both faces rest on active ground, an active beam, or another such interface in series (`DofMap::live_interfaces`). Elsewhere, such as along a wall above the pit floor, it is left out and its points are reported as open. A wall face bared this way takes the piezometric water pressure of the pit directly.
  - When ground is placed against such an element again, it starts free of traction.
  - `InterfaceLaw::Goodman`: Projects initial effective tractions strictly from active continuum elements on either face at installation, tracks persistent plastic uplift and shear slip `[gn_p, gs_p]`, couples joint pore water pressure (`sig_n_tot = sig_n' - p_j`), and uses the exact dilatant return mapping:
    $$\sigma'_n = \sigma'_{n,\text{tr}} - \Delta\lambda \, k_n \tan\psi, \qquad \mathbf{K}_{\text{loc}} = \frac{k_n k_s}{k_s + k_n \tan\phi \tan\psi} \begin{bmatrix} 1 & -s \tan\psi \\ -s \tan\phi & \tan\phi \tan\psi \end{bmatrix}$$
  - Near separation, `Goodman` shear strength is also limited to `1.5 * (sig_t - sig_n')` (`SEPARATION_SLOPE`, or `2 tan(phi)` if steeper), so it fades to zero instead of dropping there. A sudden drop leaves load levels without equilibrium when the joint has cohesion. Dilation works on both sides of separation: a joint that opens by less than its slip lifts it stays in contact, so the traction has no jump there. `sig_t` counts up to `c / tan(phi)`.
  - An open joint slides freely. Its slip is taken as plastic, so it closes again without shear.
  - `InterfaceLaw::BartonBandis`: Rough rock joint with the peak friction `phi_r + JRC log10(JCS / sig_n')`, at most 70 degrees, and half of the roughness angle as dilation. It has no tensile strength. SRF divides the resulting shear strength by the factor.
  - `InterfaceLaw::UnilateralNormal`: Frictionless gap-based unilateral penalty contact.

- **Yielding liners (`LinerSpec::yields_at`):** The axial force and the moment stay inside a convex region (`yield_sides`), either from the concrete and steel of the section or from given limits. Shotcrete strengths grow with its stiffness. `offset` moves the section off the drawn line, and `layer_of` puts another lining on the same line with stages of its own.
- **Friction, cable, and geogrid elements:** `BondSlipSpec::friction` adds the ground pressure on `perimeter` to the bond strength (Swellex, Split Set, cable bolts). The pressure is that of the last load step. `BoltSpec::tension_only` lets cables and geogrids go slack.
- **Bolts across the mesh (`ties.rs`):** The nodes of such a bolt follow the ground element they lie in (`HangingNode`), so the mesh needs no lines along it.

## 5. Supports, Loads & Field Stress

- **Supports:** `Stage::fixities` adds supports in a stage at the present position of the nodes, and `Stage::released` turns off those of the model. A `Roller` holds one oblique direction or the one across the surface.
- **Springs (`springs.rs`):** At nodes, or as a Winkler bed along edges, optionally only in compression. They are free of force where they are installed.
- **Loads:** `EdgeLoad::q` acts along x and y, and `LoadProfile` varies a load over x or the height.
- **Pore pressures by material (`pore_rules.rs`):** An own piezometric line with `Hu`, a share `Ru` of the weight above, or values at points. Water in front of free surfaces and in interfaces still follows the water of the stage.
- **Field stress:** `PrincipalField` gives principal stresses with their direction. `K0Field` takes another ratio out of plane (`k0_z`) and pressures that do not depend on depth (`locked`). Water standing on the ground counts in the vertical stress, unless the surface level is given.
- **Tunnel cores:** `core_support` keeps a share of the pressure of excavated regions, and `core_softening` leaves a share of the stiffness and stress before excavation.

## 6. Dynamic Stages (`dynamic.rs`)

`Stage::dynamics` adds inertia, Rayleigh damping, and time integration by the HHT method (Newmark for a factor of 0). Loads of the stage grow over its duration.

- **Base:** Rigid, with displacements relative to it, or compliant, where waves leave through the base and the record is that of rock outcrop.
- **Sides:** `viscous` edges absorb waves (Lysmer and Kuhlemeyer). `free_field` edges, which must be vertical, move with a column of ground that shakes as if there were no model.
- **Limits:** Plane strain only, and not in strength reductions. Watch points record the motion of the nearest node.

## 7. Parallel Sparse Solver, Incremental Nonlinear Driver, & SRF

- **Ruiz-Equilibrated `faer` Sparse LU (`linsolve.rs`):**
  - Applies 3 sweeps of two-sided Ruiz infinity-norm equilibration ($\tilde{A} = D_r A D_c$) so mixed rock/penalty stiffnesses ($10^{11}$) and rotational/slip DOFs ($10^1$) remain well-conditioned.
  - Factorizes $\tilde{A}$ with `faer` COLAMD + supernodal/simplicial parallel sparse LU, caching `SymbolicLu<usize>` in `SymbolicCache` across Newton and Picard iterations whenever the sparsity pattern is unchanged.
  - Verifies numerical nonsingularity via a 3-step Hager-Higham 1-norm inverse condition estimator (`rcond_1 >= 1e-12`), returning `TensoLythError::SingularSystem` on singular or near-singular tangents.
- **Incremental Staged Nonlinear Driver (`nonlinear.rs`, `static_solver.rs`):**
  - After a load step fails, the next try shortens Newton steps that would raise the residual. Full steps can overshoot where friction alone holds a piece of ground, however small the load step is. In the trials of a strength reduction, the try ends at the second iteration that finds no smaller residual (`MOST_LOST_IN_TRIALS`).
  - Supports `NewtonRaphson`, `ModifiedNewton`, `Hybrid`, and `InitialStiffness` with adaptive step cutting/growth, a relative force tolerance (`tol_force`), displacement-control reaction force scaling, and post-correction residual verification.
  - Commits continuum, bolt, bond-slip, and interface plastic state variables incrementally at every accepted load substep `lam_k` and evaluates continuum blocks in parallel across CPU cores via `rayon`.
- **Strength Reduction Factor (`srf.rs`):**
  - Brackets and bisects the critical safety factor across all plastic materials (`MohrCoulomb`, `DruckerPrager`, `VonMises`, `HoekBrown` scaling both `sigci` and `mi` by `1/F`, `ModifiedCamClay`, and the advanced laws with their residual and joint strengths) and `Goodman` and `BartonBandis` interfaces while locking unfactored initial $K_0$ and caching stage seepage solutions. If the seepage finds no solution, the reduction stops with that error instead of taking it for a failure of the slope.
  - Dividing `sigci` and `mi` of Hoek-Brown rock divides the shear strength by the factor at every confinement. The tensile strength `s sigci / mb` stays as it is, because no other choice of the parameters does both. Where rock fails in tension, the factor is therefore on the high side.
  - `SrfOptions` limits the factors to `f_min`-`f_max`, keeps the strength of `excluded_materials` and `excluded_interfaces`, and reduces only elements centered in `search_area` if there is one.
  - `SrfResult::critical` holds the whole last stage at the accepted factor. Its displacements and strains count from the undeformed ground, not from the last reset: gravity acts on the reduced strength, so most of the mechanism forms before the first reset.
- **Strains:** `StageResult::strain` holds `[exx, eyy, ezz, gxy]` at the Gauss points since the last displacement reset, or since the ground was placed if that came later. The `gamma_max` contour is the largest engineering shear strain in the plane.
- **Strength factor:** `ConstitutiveModel::strength_factor` tells how many times larger the deviatoric stress could be at the same mean stress before the ground yields, tension cutoff included. It is 1 on the yield surface and stops at 10.
  - Modified Cam-Clay also yields without shear, so there the factor is the preconsolidation pressure over that of the ellipse through the stress. Normally consolidated clay has 1.
  - The solver stores the factor in `StageResult::strength_factor` with the strength the stage was solved with. In the critical SRF state that is the reduced strength, so the failing ground shows 1. Elastic materials have none.
- **Bolts and interfaces:** `StageResult::bonds` holds the force between bar and grout per length at both ends of each `BOND4` element; the axial force of a bolt changes along its length by just that force. `StageResult::interface_plastic` holds the irreversible opening and slip, without movement from the time when one face had no ground.
- **Support capacity (`tensolyth-post/src/capacity.rs`):** `LinerSpec::section` describes the concrete and steel in a liner. The solver ignores it.
  - Concrete and steel share `N`, `V`, and `M` by stiffness, with the ribs off the middle as in the Lining Designer. The side they are on is unknown, so the less favourable one counts, for M-N and for V-N on their own. While shotcrete cures, each stage adds its forces in the shares of that stage.
  - Sections stay elastic up to failure. Concrete fails when an extreme fibre (M-N) or a principal stress at mid-depth with `tau = 1.5 V / A` (V-N) reaches its strength; steel fails at the von Mises yield stress. Young shotcrete has `fc` reduced by the square of its stiffness ratio and `ft` by the ratio itself.
- **Groundwater flow (`tensolyth-post/src/flow.rs`):** Velocities are `q = -kr(h) K grad h` at element centers. `discharge` integrates the flow across a line element by element; it is exact for uniform flow and too small on lines that end at a singular point such as the toe of a cutoff wall.
- **Total stress:** `spr_total_stress` subtracts steady and excess pore pressures from the effective stresses. `StageResult::total_stress_regions` lists the `UndrainedC` regions, whose stresses are total already.
