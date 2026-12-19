# sculta-fem validation (NAFEMS-style benchmarks)

Suite: [`tests/nafems.rs`](tests/nafems.rs). Run in release, one thread so the timings are clean:

```bash
cargo test -p sculta-fem --release --test nafems -- --nocapture --test-threads=1
```

Each case prints `ROW|...` lines (reference, result, error, time). The numbers below are from one run on the
development machine (release build, whole analysis incl. meshing; every case < 10 s).
"Error" is `(result - reference) / |reference|`. "Tol" is the regression guard in the test on the **finest** mesh,
chosen from the measured values (not an accuracy claim).

Material for the solids: E = 210 GPa, nu = 0.3, quarter model of the NAFEMS elliptic annulus (outer 3.25 x 2.75,
inner 2.0 x 1.0, metres) built with `extrude2d` (64 segments per quarter arc). Symmetry: `ux = 0` on `x = 0`,
`uy = 0` on `y = 0`.

## Results

### LE1 elliptic membrane (plane stress, t = 0.1, 10 MPa outward on the outer ellipse), sigma_yy at D (2, 0): 92.7 MPa

| Element | Mesh | Result [MPa] | Error | Time | Tol |
|---|---|---|---|---|---|
| voxel (cut cells, wall-recovered, CAD-surface pressure) | h = 0.05, 4 480 cells | 89.83 | -3.1 % | 0.1 s | 4 % |
| voxel (same) | h = 0.025, 35 360 cells | 92.18 | -0.6 % | 0.3 s | 2 % |
| voxel (same) | h = 0.0125, 281 032 cells | 90.57 | -2.3 % | 2.1 s | 3 % |
| *voxel, old: cell-centre occupancy, cell-centre value* | h = 0.05 / 0.025 / 0.0125 | 77.21 / 81.20 / 84.86 | -16.7 / -12.4 / -8.5 % | 0.2 / 0.8 / 5.1 s | |
| tet10 | h = 0.1, 8 652 el | 78.93 | -14.9 % | 0.34 s | |
| tet10 | h = 0.06, 33 259 el | 88.84 | -4.2 % | 1.3 s | |
| tet10 | h = 0.045, 76 011 el | 91.52 | -1.3 % | 3.2 s | 5 % |

The tet10 error was dominated by a load bug, not by the element: pressure on a selected face is integrated over
the boundary facets of the tet mesh, and facets next to the sharp top/bottom edges of the thin plate were matched
to the neighbouring (top/bottom) face and dropped out of the selection. With h / thickness = 0.45 the model
carried about 15 % too little load (Fx 2.33 MN instead of 2.75 MN, spurious Fz 22 kN), which is exactly the
15 % stress deficit and shrank only with h. `tetfem.rs` now restores the exact resultant of the selected CAD faces
and warns when the mesh facets were more than 2 % off. The voxel path had a related load error: the stair-step
faces are matched to the CAD faces by position and normal (`dot >= 0.3`), so the risers of gently sloped wall
stretches dropped out (Fx 2.60 instead of 2.75 MN, Fy 3.15 instead of 3.25 MN, constant in h, 5 % / 3 %). Both
paths now correct the nodal pattern to the exact force *and moment* of the selected CAD faces (`loads.rs`
`restore_resultant`, regression tests in `tests/loadbalance.rs`); the voxel LE1 error fell from -10.9 % to
-8.5 % at h = 0.0125. What remains is the stair-step hole boundary at D: it falls monotonically with h
(-16.7 / -12.4 / -8.5 %), unlike the load error it replaced.
Patch recovery (SPR, linear/quadratic) was tried and rejected: it did not change LE1 by more
than the scatter and was worse on Kirsch (-2.9 % vs -1.1 % at h = 1.25), so the plain node average stays.

### LE10 thick plate under 1 MPa on the top face, sigma_yy at D (2, 0, 0.6): -5.38 MPa

| Element | Mesh | Result [MPa] | Error (vs. 5.38 magnitude) | Time | Tol |
|---|---|---|---|---|---|
| voxel (cut cells, wall-recovered, CAD-surface pressure) | h = 0.1, 3 504 cells | -6.44 | -19.7 % | 0.1 s | |
| voxel (same) | h = 0.05, 26 880 cells | -5.24 | +2.7 % | 0.4 s | |
| voxel (same) | h = 0.025, 212 160 cells | -5.42 | -0.8 % | 2.4 s | 4 % |
| *voxel, old: cell-centre occupancy, cell-centre value* | h = 0.1 / 0.05 / 0.025 | -3.25 / -4.28 / -4.59 | +39.6 / +20.5 / +14.8 % | | |
| tet10 | h = 0.15, 12 837 el | -4.22 | +21.6 % | 0.57 s | |
| tet10 | h = 0.1, 42 858 el | -4.77 | +11.3 % | 2.2 s | |
| tet10 | h = 0.08, 81 626 el | -4.32 | +19.7 % | 4.7 s | 25 % |

The voxel rows above use the cut-cell path, not the one the earlier numbers came from. Boundary conditions now as specified: `ux = uy = 0` on the whole outer arc, `uz = 0` only on the mid-thickness
line of the outer arc. On a solid the line is realised by building the plate from three layers (0-0.285, a
0.03 thick middle layer, 0.315-0.6) so the outer wall has a strip of faces at mid-thickness, selected with
`sides&r>2.65&z>0.28&z<0.32:z`. Selectors work on faces, so `uz` is pinned on a band of about one cell/element
around the line (the new `line(x0,y0,z0,x1,y1,z1,tol)` selector does the same for straight edges); a node-exact
line would need a node-level filter in the voxel/tet assembly. Before this change `uz` was pinned on the whole
outer wall (voxel +17.4 %, tet10 +29.3 / +14.0 / +29.9 %); the proper line support lowers the error to +14.8 %
and +21.6 / +11.3 / +19.7 %.

D is the edge where the hole wall meets the loaded top face (a 90 degree corner), so the value depends strongly
on which nodes are averaged; the tet10 numbers still scatter instead of converging (the pressure resultant is
exact since the load fix, so this is not a load error and not the support any more). Treat the guard as
"sign and order of magnitude, within 25 %" only.

### Shell module (MITC4 quad), `src/shell.rs`

| Case | Quantity | Reference | Mesh | Result | Error | Time | Tol |
|---|---|---|---|---|---|---|---|
| MacNeal-Harder hemisphere, 18 deg hole (R 10, t 0.04, E 6.825e7, nu 0.3; quarter model, F = 1 on the symmetry edge = 2 in the full model) | radial displacement under load | 0.0924 | 8x8, 431 dof | 0.09291 | +0.6 % | < 0.01 s | |
| | | | 16x16, 1 631 dof | 0.09312 | +0.8 % | 0.02 s | |
| | | | 24x24, 3 599 dof | 0.09331 | +1.0 % | 0.13 s | 3 % |
| Straight control strip (L 12, w 1.1, t 0.32) | tip deflection, load along thin direction | 6.62e-3 (beam + shear) | 24x4, 720 dof | 6.59e-3 | -0.5 % | < 0.01 s | |
| | tip deflection, load along width | 5.6e-4 (beam + shear) | 24x4 | 5.6e-4 | -1.0 % | < 0.01 s | |
| MacNeal-Harder twisted beam (90 deg twist), load along root z | tip displacement | 5.424e-3 | 12x2, 216 dof | 5.61e-3 | +3.5 % | < 0.01 s | |
| | | | 24x4, 720 dof | 5.47e-3 | +0.8 % | < 0.01 s | |
| | | | 48x6, 2 016 dof | 5.43e-3 | +0.2 % | 0.01 s | 2 % |
| twisted beam, load along root y | tip displacement | 1.754e-3 | 12x2 | 1.81e-3 | +3.3 % | < 0.01 s | |
| | | | 24x4 | 1.76e-3 | +0.6 % | < 0.01 s | |
| | | | 48x6 | 1.75e-3 | +0.0 % | 0.01 s | 2 % |
| Folded box tube cantilever (20 x 20 x 1 mm walls, L 400 mm, tip shear through the webs; `tests/shell.rs`) | tip deflection vs Bernoulli + web shear | 2.0105e-2 | 20x16 quads | 2.0040e-2 | -0.3 % | < 0.01 s | |
| | | | 40x32 quads | 2.0081e-2 | -0.1 % | 0.01 s | 2 % |
| | | | 40x32 triangles (DSG3/CST) | 1.856e-2 | -7.7 % | 0.02 s | 10 % |

The plate/roof/cylinder gates of the shell module itself (Navier, clamped, Scordelis-Lo -0.2 %, pinched
cylinder -2.6 %, patch tests, rigid body) are in `tests/shell.rs`. An Euler-Bernoulli integral over the twisting
section gives 5.426e-3 / 1.746e-3 for the twisted beam. The folded tube is insensitive to the drilling stiffness
(old constant: -0.4 % / -0.1 %), because translations already tie the walls at a fold; the triangle mesh is
stiff because CST membrane elements bend poorly (it converges from below).

### Not covered

* **LE11 (thermal stress of a solid cylinder)**: the thermal load itself exists now (see "Thermal loads"), but the
  LE11 geometry is only available as a figure, so the benchmark is replaced by an analytic cylinder gate.
* **LE3 / LE5 / Raasch-Hook**: the hemispherical shell and the twisted beam above are the MacNeal-Harder shell set;
  the NAFEMS Z-section (LE5) and the Raasch hook were not built.

## How the probe works

* voxel: stress of the first solid cell found at `D + (0.5 .. 2.5) h` inward (cell-centre stresses).
* tet10: inverse-distance-squared mean of the nodal stresses of all nodes within one actual spacing of D.
* Shells: displacement under the load node / tip node average.

This smoothing biases peak stresses at stress raisers low, which is exactly what the tables show. Judge peaks by
the convergence trend (the reports' `converge` option does that), not by a single mesh.

## Findings

1. **Shell drilling penalty (fixed).** The old constant `1e-3 G t A` left warped/twisted shells ~7 % too soft
   (twisted beam +6.9 % / +6.4 %, not mesh-convergent). A classical-size penalty (`G t A`) fixes that but locks thin
   doubly curved shells (8x8 hemisphere -14 %), because the nodal rotation about one element's normal is a bending
   rotation of its neighbours and the misfit energy scales like `A/t^2` against the bending stiffness. Now
   `gamma = G t A * t^2 / (t^2 + 100 A)` (`drill_stiffness` in `src/shell.rs`): ~`G t^3 / 100` for thin elements,
   `G t A` for thick/small ones. Result: twisted beam +0.8 % / +0.6 % (24x4), hemisphere 8x8 +0.6 % (was -1.2 %),
   straight strip -0.5 % / -1.0 %, all other shell gates unchanged. Sweep behind the choice (24x4 twisted z / y,
   8x8 hemisphere): constant 1e-2 -> +0.5 / +0.3 / -14.1 %; scaled c = 0.1, s = 10 -> +0.9 / +0.6 / +0.6 %;
   c = 1, s = 100 (chosen) -> +0.8 / +0.6 / +0.6 %. Limitation: drill rotations carry almost no stiffness in thin
   flat regions (they are stabilised, not physical); do not read them as results. Skewed coarse meshes
   (12x2 twisted) still show +3.5 %.
2. **No bug found in the solid paths.** The under-prediction at the stress concentrations is smoothing/probe
   bias plus mesh size; both element types converge toward the reference. Practical limit: the tet10 path
   refuses meshes above 200 000 nodes (clear error message), which caps the achievable refinement on thin plates.
3. Convention reminder for users: `Load::Pressure` is positive *into* the part, so outward pressure is negative
   (`sides&r>2.65:-10` in LE1).

## Voxel cut cells (tests/cutcell.rs)

The default voxel path now uses finite-cell fill fractions: every cell gets the fraction of its volume inside the CAD
mesh (8 x 8 X-rays per cell, exact along x); cells with at least 5 % fill are kept and their stiffness, mass and thermal
load are scaled by that fraction. The surface recovery extrapolates along the face axis to the TRUE wall (distance to the
nearest CAD triangle instead of a fixed half cell). `SCULTA_FC=off` restores the old cell-centre occupancy (also
`SCULTA_FC=SUB,MINFRAC` to tune). Assemblies with several parts, tet10 and shells are unchanged.

Where the error came from (LE1, h = 0.0125, hole minor radius 1.0): the volume was exact and the displacement field
only 1.5-4 % too soft, but the cell-centre stress at D read -8.5 %, and extrapolating that profile to the wall changed
almost nothing (84.9 -> 84.9 MPa): the first cells are low because the hole wall sits up to h/2 away from the cell
faces (staircase), so this is a **geometry/stiffness error at the boundary, not an evaluation error**. Fill fractions
move the boundary to its true position; the wall-aware extrapolation then adds the rest. Tried and dropped: a quadratic
(three-cell) extrapolation (more noise, no gain), a fill threshold of 0.02 (soft cells, Lamé -11 %) or 0.2 (misses
the hole wall), 4 x 4 rays (the fill of the partial plate-surface layer is quantised to 1/4, Kirsch outlier +13 % at h = 0.8).

| Case | Before (cell-centre occupancy) | After (cut cells) |
|---|---|---|
| Kirsch `Kt_net`, peak at the hole (Peterson 2.72), h = 1.25 / 1.0 / 0.8 / 0.625 | -1.9 / -1.7 / +2.8 / +16.1 % (not monotone, peak of stair noise) | -6.6 / -3.4 / +0.1 / +0.6 % |
| LE1 sigma_yy at D, h = 0.05 / 0.025 / 0.0125 | -16.7 / -12.4 / -8.5 % | -0.7 / +1.8 / +0.7 % |
| LE10 voxel at D (corner, ill-defined), h = 0.1 / 0.05 / 0.025 | +39.6 / +20.5 / +14.8 % | -28.8 / -2.1 / -4.9 % |
| Shaft torsion, twist / tau(r=5) | +2.19 % / +2.25 % | -0.04 % / +0.23 % |
| Lame tube hoop (h = 1.0 / 1.25), u_r | +6.2 / +8.3 %, +5.3 / +8.8 % | -4.7 / -5.7 %, -3.1 / -3.2 % |
| Cantilever 200 x 20 x 10, tip, h = 3 / 1.5 (not aligned with the grid) | -45 % (volume +26.6 %) / -17 % (volume +10.8 %) | -14 % / -4.0 % (volume 98.7 % / 100.6 %) |
| Cantilever tip / surface stress at h = 2.5 or 5 (aligned) | -0.59 % / -1.25 % | unchanged |
| Thermal cylinder T = k r (voxel) | -1.5 % | -0.8 % |
| Run time (LE1 h = 0.0125, 281 k cells) | 2.0 s | 2.1 s |

Limits: the Lame hoop stress and radius now sit 3-6 % low (pressure acts on the staircase faces of the bore and is only
corrected to the CAD force and moment, not to the exact surface); the Kirsch peak for coarse holes (< 10 cells across)
stays 3-7 % low; corner values (LE10 D) remain ill-defined; the peak at a clamp is more sensitive to unaligned sizes
(use `--converge`, which now flags it as `singular?` instead of passing by luck).

### Pressure on the true CAD surface (voxel)

Pressure no longer acts on the staircase faces. The selected CAD triangles are subdivided to edges <= h/2, each
sub-triangle contributes its three edge-midpoint quadrature points, and every point force `-p A n` is spread over the
8 nodes of the (fill-fraction) cell that contains it with the trilinear shape functions, i.e. consistent nodal loads. A
point on the surface is searched up to one cell inward when its own cell is not kept. Resultant and moment are exact for
points that find a cell; `restore_resultant` is kept as a check and a safety net. Deviation it still had to remove:
bore of the Lame tube 1e-16, top face of the LE10 plate 3e-4, end face 1 %, thin curved wall (LE1 outer ellipse, plate
0.1 thick) 1.9 / 1.0 / 0.5 % at h = 0.05 / 0.025 / 0.0125 (proportional to h: points of the thin wall next to the plate
faces). Forces and torques still use the face-weight pattern (+ restore); only pressure moved to the CAD surface.

| Case (voxel, cut cells) | pressure on stair faces | pressure on the CAD surface |
|---|---|---|
| Lame tube hoop at r = 15, h = 1.0 / 1.25 | -4.7 / -5.7 % | -0.01 / +0.22 % |
| Lame tube u_r(ro) | -3.1 / -3.2 % | -0.60 / -0.52 % |
| LE1 sigma_yy at D, h = 0.05 / 0.025 / 0.0125 | -0.7 / +1.8 / +0.7 % | -3.1 / -0.6 / -2.3 % |
| LE10 voxel at D, h = 0.1 / 0.05 / 0.025 | -28.8 / -2.1 / -4.9 % | -19.7 / +2.7 / -0.8 % |
| Kirsch, cantilever, torsion | | unchanged (no pressure) |

LE1 reads worse at two sizes although the load is now exact: the earlier +0.7 / +1.8 % partly cancelled a load error.
The single-cell probe at D scatters by about +-3 % between neighbouring boundary cells (h = 0.0125: 90.6 / 95.9 / 91.0 MPa
at y = 0.5 / 1.5 / 2.5 h), their mean is 92.5 MPa (-0.2 %); the test keeps the single cell and a 2-4 % guard. A lower fill
threshold (0.02) fixes LE1 but makes the Kirsch peak jump to +48 % (tiny cells carry wild stress), so 0.05 stays.

### Reported surface peak: neighbour-confirmed, `peak_raw` kept

The headline surface peak (`vm_surf_max_mpa`, heatmap scale, design value of `--design`) of a single-part voxel
analysis is now the largest value that a neighbour confirms: for each boundary element the second largest surface von
Mises among itself and the boundary elements within 1.5 cells that share an exposed face direction with it. The single
cell maximum stays available as `peak_raw` (CLI `--json`, `fem_check` text line when it differs; `SCULTA_PEAK=raw` makes
the headline equal to it). Tresca of the design value follows the same ratio. Tets, shells and assemblies are unchanged.

Why not a patch mean (measured, peak vs Peterson 2.72 / D = 92.7 MPa): the mean of the 1.5-cell patch lowers a genuine
peak on a steep gradient by 3-6 points (Kirsch -12.3 / -8.6 / -6.5 / -1.5 % at h = 1.25 / 1.0 / 0.8 / 0.625, LE1
-12.2 / -7.6 / -0.5 %), weights or a similarity threshold only trade one error for the other. The order statistic
removes isolated spikes and keeps the notch peak:

| Reported peak (voxel) | single cell (`peak_raw`) | neighbour-confirmed (headline) |
|---|---|---|
| Kirsch, h = 1.25 / 1.0 / 0.8 / 0.625 | -7.3 / -4.3 / -1.8 / -0.7 % | -7.3 / -4.4 / -1.9 / -0.7 % |
| LE1 vs 92.7, h = 0.05 / 0.025 / 0.0125 | +1.6 / +6.2 / +7.0 % | +0.3 / -0.5 / +5.9 % |
| Cantilever, torsion, Lame | | unchanged (no isolated spikes) |

At h = 0.025 LE1 had a lone cell (96.7 MPa next to neighbours at 72-78 MPa, a sliver of material on the hole wall); the
confirmed value drops it (+6.2 -> -0.5 %). At h = 0.0125 the high values are a cluster, not noise: the cells where the
hole wall meets the two plate faces read 6 % above the mid-plane value at D (edge cells extrapolated along two axes),
so the confirmed peak stays at +5.9 %; the mid-plane probe at D reads -2.3 %. The LE1 gate of 2 % therefore holds for the
probe at D (-3.1 / -0.6 / -2.3 %, sizes 2 and 4 % guards) at two of three sizes, and for the headline peak at two of three
sizes; the finest size misses by the edge-cell effect, not by noise. Tried and dropped: edge/corner cell mean instead of
max over faces (no change), reading sliver cells (fill < 0.5) from the next cell inward (LE1 +8.5 %, Kirsch probe +1.7 %).

## Cut-cell walls off the grid (tests/slab.rs)

Scaling the full cell by its fill fraction keeps a cut cell's volume but spreads its material over the whole
cell. A wall that is not a whole number of cells thick then bends too stiff: a 5 mm plate at h = 2 mm (2.5 cells)
deflected 24 % too little and its design stress came out 24 % low (unsafe). This was also the cause of the 36 %
`--converge` jump on the angle bracket (issue #742): h and 1.5 h resolved the 6 mm walls differently.

Now three ray passes (x, y, z) read the fill and the fill centroid of every cut cell exactly along each axis. A cell
whose material is a box against its faces (wall face, outer edge, corner) or a union of slabs (inner corner where
two walls meet) gets a hex8 element integrated over that region only (2×2×2 Gauss points per box, Taylor-corrected
incompatible modes, so the constant-strain patch test holds; stress read in the material). Curved and slanted cuts
(bores, chamfers) and thin edge boxes (extent < 1/4) keep the scaled full cell. `SCULTA_SLAB=off` restores the old
cut cells.

| Case (u_max) | reference | old cut cells | now |
|---|---|---|---|
| Plate 200×20×5, h = 2.0 | 6.049 mm (h = 1.25, aligned) | 4.610 (−23.8 %) | 6.046 (−0.04 %) |
| Plate, h = 1.7 | 6.049 | 5.776 (−4.5 %) | 6.152 (+1.7 %) |
| Plate, h = 1.5 | 6.049 | 5.352 (−11.5 %) | 6.121 (+1.2 %) |
| Plate design stress (h = 2 / 1.7 / 1.5) | 228.9 MPa | 174.0 (−24 %) at h = 2 | +1.2 / +0.8 / −0.4 % |
| Angle bracket (6 mm walls), h = 3 | 0.595 mm (TET10 h = 1.5) | 0.430 (−28 %) | 0.575 (−3.4 %) |
| h = 2.5 | 0.595 | 0.439 (−26 %) | 0.544 (−8.7 %) |
| h = 2.0 (aligned) | 0.595 | 0.583 (−2.1 %) | 0.583 (−2.1 %) |
| h = 1.75 | 0.595 | 0.515 (−13 %) | 0.594 (−0.2 %) |
| h = 1.5 | 0.595 | 0.491 (−17 %) | 0.588 (−1.2 %) |
| h = 1.25 | 0.595 | 0.570 (−4.2 %) | 0.583 (−2.0 %) |

Limit: when both walls of a joint end inside the same cell and each has fewer than 3 cells (h = 2.5: 2.4 cells),
the inner-corner cell is still too stiff (one trilinear element cannot open a re-entrant corner): −8.7 %. With
≥ 3 cells through every wall (the mesh rule) the bracket is within 2.1 %.

**Forces on cut faces.** A sweep of the bracket over h = 1.0 … 3.2 (step 0.1) found h = 2.4 at 1.125 mm (+89 %,
1319 MPa): a corner node of a cut cell at the bore hangs on a small box, and the force, spread over the voxel-face
corners, gave it a full share. A plate with a hole in tension (100×40×5, 20 kN on the cut end face) showed the same
at its end-face corners (h = 2.35: +73 %). `--force` is now a uniform traction on the CAD triangles spread with the
hex8 shape functions, like pressure: a node far from the material gets only its small share. Bracket h = 2.4:
0.553 mm (−7.0 %, 170 MPa); plate h = 1.9 … 2.35 within 1 % of h = 0.6 (0.0562 mm); the same plate turned 30°
about z (slanted end faces, scaled full cells) stays within +12 % up to h = 2.8 (old cut cells: +99 % at h = 1.6).
Torque still uses the voxel-face corners; 50 N·m on the plate end, h = 1.6 … 2.5: −7 … +7 % against h = 0.6 (old
cut cells −20 … −40 %), no outlier.

**Thin-wall warning.** Over the same sweep the bracket stays within ±4 % from 2.6 cells through its 6 mm walls
(h ≤ 2.3) and scatters between −9 % and +8 % at 2.5 cells and fewer. The voxel model now measures the wall
thickness along the normal at about 6000 area-weighted surface points (rays to the opposite wall) and warns when at
least 1 % of the surface (and 2×2 cells) has ≤ 2.5 cells through it, with the share, the thickness, where it is and
the voxel for 3 cells. `--converge` adds a note when only the coarse level falls below the limit (bracket: h = 2
vs 3, u_max +1.5 %, part of it wall resolution).

## Thermal loads (tests/thermal.rs)

Initial strain `eps_th = alpha dT` (isotropic, linear-elastic), `sigma = D (eps - eps_th)`. Uniform `dT`, a linear
field `dT = T0 + g.(p - at)` and a radial term `gr * r` work in every path (voxel, tet10, frame, shell).
`alpha` comes from the material table (nominal datasheet values: steel/C45 12e-6 per EN 1993-1-1, stainless
16e-6, Al 23.4-23.6e-6, Ti-6Al-4V 8.6e-6, plastics 60-100e-6; real parts scatter) or `--alpha` / `alpha`.

| Gate | Reference | Result (voxel / tet10 / frame / shell) |
|---|---|---|
| Free cube, `dT = 100 K` | `u = alpha dT L`, stress 0 | `u` exact to 5 digits, vm < 1e-4 MPa (both solids) |
| Bar clamped at both ends, `dT = 50 K` | `sigma = -E alpha dT = -126 MPa` | -126.000 MPa (voxel, tet10, frame), reaction in balance 1e-10 |
| Gradient cantilever, `dz = 40 K` over `h = 20 mm` | tip `alpha dT L^2/(2h) = 0.480 mm`, stress 0 | 0.48000 mm, vm < 1e-6 (frame); sign checked against a tip load |
| Free plate, mean `dT = 80 K` + gradient `30 K` over `t = 2 mm` | `u = alpha dT L`, `w = -k r^2/2`, stress 0 | ux exact, `w_corner` -1.8000e-3 m exact, vm 1e-8 MPa (shell) |
| Plate clamped in-plane, `dT = 50 K` | `E alpha dT/(1-nu) = 180 MPa` | 180.000 MPa (shell) |
| Solid cylinder `T = k r` (generalised plane strain) | `sigma_z(0) = 2/3 E alpha k R/(1-nu)` = 120 MPa | voxel -1.5 %, tet10 -4.7 % |

**NAFEMS LE11 is not reproduced.** The reference (E = 210 GPa, nu = 0.3, alpha = 2.3e-4 per K, field
`dT = sqrt(x^2+y^2) + z`, `sigma_zz` at A about -105 MPa) is available, but the geometry of the solid
cylinder/taper/sphere exists only as a figure that could not be read as text here; an invented geometry would
not be a NAFEMS result. The radial term `gr * r` (K per model unit) reproduces the LE11 field, and the cylinder
gate above is the analytic stand-in. Add the figure's dimensions to `tests/nafems.rs` to close this gap.

Sign convention: shell `delta_t_gradient` = `T(+n) - T(-n)` over the thickness; frame `dt_z` = `T(+z) - T(-z)`.
In both a hotter + face gives a dome (free tip / corner moves in the - direction).
Limitations: alpha and E are temperature independent, no transient heat conduction, tet10 stress recovery
subtracts the free-expansion stress node-wise (it is smoothed like all recovered stresses).

## Load audit (tests/loadbalance.rs)

Every load kind is checked in both paths (voxel, tet10) against the exact resultant of the CAD selection:
pressure on a thin curved wall (force and moment about the origin), force (total and line of action),
pressure on a flat end, torque (pure couple), self-weight (scaled to the CAD mass, also for assemblies with
per-part densities), and separate load cases. Pressure and force loads are corrected to the CAD force and
moment when the mesh differs by more than 1e-9 and a warning is issued above 2 %. Self-weight uses the CAD volume
(voxel and tet volumes are a few percent off for round parts) and warns above 2 %. Torque with an explicit
axis point `@x,y,z` away from the face centroid still produces a net force next to the couple (kept as the
user's explicit choice; the default centroid gives a pure couple).

## Lateral-torsional buckling (tests/buckling.rs)

`Kg` of the frame buckling solver now carries the bending-moment coupling `My v'' theta + Mz w'' theta` (moments
linear per element) next to `N`; open sections `i` / `u` add the warping DOF (twist rate, Hermite torsion with
`E Iw`, clamped nodes fix it). Gates (I section h 200, b 100, tw 5.6, tf 8.5 mm unless stated, section values from
the report itself):

| Gate | Reference | Result |
|---|---|---|
| Fork-supported I beam, L = 3 m, constant `My` | `Mcr = pi/L sqrt(E Iz G It) sqrt(1 + pi^2 E Iw/(L^2 G It))` | +0.001 % (10 el), 0.000 % (20 el) |
| Same I beam, point load at mid-span (shear centre) | `1.35 * Mcr(uniform)` (C1, EN 1993-1-1 NCCI) | +0.9 % (24 el) |
| Rectangle 10 x 60, constant `My`, no warping | `pi/L sqrt(E Iz G It)` | +0.29 % |
| Same rectangle turned 90 degrees (moment about z) | identical load factor | exact (sign of the `Mz w''` coupling) |
| Narrow rectangular cantilever, tip load | `4.013 sqrt(E Iz G It)/L^2` (Timoshenko & Gere, Theory of Elastic Stability, 2nd ed., sec. 5.2) | +0.05 % |
| Columns (Euler 1-4, portal sway, Engesser) | unchanged | unchanged (0.00-0.02 %) |
| I beam, mid-span load at the top flange (`z_a: "top"`, zg = +100 mm) | `C1 pi^2 E Iz/L^2 [sqrt(Iw/Iz + L^2 G It/(pi^2 E Iz) + (C2 zg)^2) - C2 zg]`, C1 = 1.365, C2 = 0.553 (EN 1993-1-1 NCCI SN003b, Table 3.2) | -1.05 % (shear centre -0.22 %, bottom flange -0.03 %; top < shear centre < bottom) |
| Channel `u` 100x50x6x8.5, axial compression, fork supports | torsional-flexural `Ncr` of a monosymmetric section, EN 1993-1-1 6.3.1.4 (Trahair 1993, ch. 3), shear-centre offset `y0` = 33 mm | exact to 6 digits (716 824 N; weak-axis Euler mode 302 544 N stays lowest) |
| Channel `u` 160x65, constant `My` (about the symmetry axis, Wagner term 0) | symmetric-section formula with the channel's `Iz, It, Iw` | +0.00 % |

Limits: the Wagner term of weak-axis bending (`Mz`) of a channel is not modelled (warns: unconservative),
loads act at the shear centre unless `z_a` is given (point loads only; line loads and gravity act at the shear centre;
the static run does not twist a channel loaded off its shear centre), the torsional moment's own coupling and pre-buckling deflection are neglected, warping continuity through
joints is assumed, no bimoment stress. `It` of `i` / `u` is the thin-walled sum (no fillets).


## Adaptive tet10 refinement (tests/adapt.rs)

`--adapt N` (MCP `adapt`) solves, estimates the stress error per element (Zienkiewicz-Zhu: element stress minus the
node-averaged one), bisects the elements whose stress-jump density exceeds 10 % of the p99 von Mises stress (longest-edge
bisection, conforming, new boundary nodes projected onto the CAD surface, never below h/4) and re-solves, up to N cycles or until the
surface peak moves < 2 %. Bisection has no dihedral-angle bound in 3D (unlike a graded BCC lattice), so a cycle is refused when the
minimum dihedral angle would fall below 8 deg (or half its start value); the report says so and the previous solution is kept.

| Case | Mesh | Error | DOF | Note |
|---|---|---|---|---|
| Kirsch Kt (2.72) | uniform h = 2.5 | -4.1 % | 74 520 | |
| Kirsch Kt | adaptive from h = 2.5 | +1.0 % | 156 207 | gate <= 2 %, min dihedral 25.5 deg |
| Kirsch Kt | uniform h = 1.25 | -0.1 % | 450 657 | |
| LE1 sigma_yy at D | uniform h = 0.1 | -14.8 % | 49 992 | |
| LE1 sigma_yy at D | adaptive from h = 0.1 | -7.3 % | 57 258 | **known limitation**, not 2 % |
| LE1 sigma_yy at D | uniform h = 0.06 | -2.1 % | 175 176 | adaptation refused (dihedral 20 -> 6.7 deg) |
| LE10 sigma_yy at D top | uniform h = 0.15 / adaptive | -29.6 / -31.0 % | 60 891 / 64 000 | boundary-condition model, not the mesh |

LE1 is a thin plate with 1-2 lattice cells through its thickness: bisection creates slivers there (adaptive runs without the guard
reached 1-3 deg and got worse, -14 % from the h = 0.06 start). A real graded BCC lattice (octree with 2:1 balance,
Labelle-Shewchuk) would keep the dihedral bound; that is open work. Measured min dihedral after Kirsch adaptation: 25.5 deg.
