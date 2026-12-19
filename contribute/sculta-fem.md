# `sculta-fem`: Optional Strength Pre-Check (Linear FEM) Addon

- **Status:** Phases 1–13 on branch `feat/sculta-fem` (not yet committed beyond phase 1–3): voxel FEM with cut cells, tet10, modal, assemblies, thermal, frames (buckling, lateral-torsional buckling), shells with mesh generators, checks; overview and numbers: `crates/sculta-fem/BERICHT_NACHT2.md`
- **Target:** Opt-in workspace crate (`crates/sculta-fem`, excluded from `default-members`)
- **Core Impact:** `0 bytes` on core `sculta` / `sculta.wasm`, `0 tokens` on core `sculta-mcp`
- **Dependencies:** none beyond what the workspace already uses (`sculta-core`, `sculta-lang`, `serde`, `serde_json`, `thiserror`)

> [!IMPORTANT]
> **Pre-sizing, not certification.** `sculta-fem` answers "will this printed or machined part obviously break or bend too far under this load?" within seconds of modeling it. It is not a replacement for a validated FEA package, a standards-based check (Eurocode, ASME, …) or a physical test. Treat a safety factor below ~2 as "needs a real analysis".

## 1. What it does

An agent models a part, then asks one question:

```bash
sculta-fem run beam.sculta --fix min_x --load max_x --force 0,0,-100 --voxel 2.5 --heatmap beam.png
```

```text
FEM OK steel (E=210.0GPa nu=0.30 Re=235.0MPa) h=2.500mm cells=2560 dofs=10935 vox=100.0% mass=0.3140kg [45ms]
  fix=min_x (1 faces, 45 nodes) | R=(-2.577e-8,1.156e-8,100.0)N
  loads: force@max_x (1f) F=(0,0,-100.0)N
  u_max=0.7580mm @(100.0,0,5.000)mm
  vm cell p50=11.205 p99=42.295 max=43.527 | surf p99=56.299 max=57.399 MPa (surf max @(-98.750,8.750,3.750)mm) | SF=Re/max(p99)=4.174
  cg: 20 it (mg:3) res=5.8e-8 eq_err=2.6e-9
heatmap: beam.png (0..56.3 MPa blue->red)
```

- **Headline number:** the **p99 von Mises stress** and the safety factor `SF = yield / max(p99_cell, p99_surf)`. Two stress fields are reported:
  `vm cell` is the element-centre value (`h/2` inside the surface); `vm surf` is the **surface-recovered** value (§2.1), which is what a strength check needs because stress peaks on the surface. The cantilever above has the true clamp-edge fibre stress `M·c/I = 60 MPa`; the cell p99 (42 MPa) under-reads it by 30 %, the surface p99 (56 MPa) by 6 %.
  The raw surface maximum is reported too, and flagged (`warn: surface peak … likely a stress singularity`) when it exceeds `1.5 × p99`,
  because clamp edges, load edges and re-entrant corners have unbounded stress in linear elasticity.
- **Also reported:** maximum displacement and its location, reactions vs applied force (`eq_err`), mass, voxel-vs-mesh volume ratio, CG iterations.
- **Loads (superposed in one solve):** a total **force** on faces, a **pressure** (MPa, pushing into the part), a **torque** (N·m about an axis point) and **gravity** (self-weight from the material density). The `loads:` line lists each one; with more than one it appends `| total F=… M=…`, and the equilibrium check (`eq_err`) uses the total. Moments are reported about the model origin.
- **Exit code `3`** from the CLI when `SF < 1`, so scripts and CI can gate on it.
- **Heatmap:** `--heatmap out.png` renders von Mises on the part surface, blue → red, coloured by the surface-recovered value, scale `0..max(p99_cell, p99_surf)` (override with `--scale-mpa`). The surface is refined conformingly, so no mesh lines appear inside flat regions.

## 2. Method

| Stage | Choice | Why |
|---|---|---|
| Geometry → mesh | **Voxel hexahedra** on a cell-centred cubic grid (`voxel.rs`, X-scanline ray parity, grid centred on the bbox). A cell is solid when its centre is inside the watertight mesh. | Robust on any watertight Sculta output (booleans, lofts, subsurf) — no tet mesher, no failures on slivers. Box-like parts whose sizes are multiples of `h` align exactly. |
| Element | **8-node hexahedron with Wilson incompatible modes**, statically condensed to 24×24 (`element.rs`). Computed once for `E = 1`, `h = 1` and scaled by `E·h`. | Plain trilinear hexes shear-lock in bending (a cantilever a few cells thick comes out several times too stiff). The bubble modes fix that, and since every element is an identical cube the element passes the patch test. |
| Solver | **Matrix-free CG** (`solver.rs`) with a **geometric multigrid V(1,1) preconditioner** (`multigrid.rs`, default; `--precond jacobi` selects plain Jacobi): gather → 24×24 multiply → scatter, no assembled matrix. Models with ≥ 20 000 elements use a **multithreaded matvec** (`std::thread::scope`, no dependencies): stage 1 computes every element's nodal forces in parallel chunks, stage 2 gathers them per node (disjoint node ranges, fixed summation order). Thread count = `available_parallelism()`, override with `SCULTA_FEM_THREADS`; `wasm32` and small models stay serial. | No dependencies, small memory, WASM-friendly. The parallel result is **bit-identical** to the serial one (tested for 2, 3 and 8 threads). |
| Boundary conditions | Sculta `FaceSelector` strings (`min_x`, `top`, `tag:x`, `a&b`, `a\|b`, `!a`) mapped to **exposed voxel faces** within `0.9 h` of a selected mesh triangle with a matching normal (`bc.rs`). Fixed = all three DOFs clamped. Force = total force spread over the selected faces by area; pressure = `p·h²` per exposed voxel face along its inward normal; torque = tangential forces `F_i = w_i (T × r_i⊥) / Σ w_j |r_j⊥|²` (area weights `w`, `r⊥` perpendicular to the torque axis) so the net force is zero and the moment equals `T`; gravity = `ρ·g·h³/8` per element node. | The same selectors an agent already uses for `bevel`, `extrude`, … plus radial tests (below). |
| Checks before solving | Empty or zero-volume part, selector matching nothing, floating (face-disconnected) bodies, collinear fixed set, zero force. | A singular system must fail fast with a clear message instead of hanging CG. |
| Units | SI internally; selectors, `voxel` and reported positions in model units (`units("mm")`). Force in newtons, stress in MPa. | |

Voxel size defaults to `max(thinnest bbox dimension / 6, (volume / max_cells)^(1/3))` with `max_cells = 60 000`.

### 2.0 Coordinate and radial selectors

**Coordinate selectors** `x<V`, `x>V`, `y<V`, `y>V`, `z<V`, `z>V` are evaluated FEM-side with the same rule as the radial ones: a mesh face matches only if **every vertex strictly satisfies** the bound (the core selector tests the face centroid, so the triangles of a big planar face leaked in). Consequently a bound exactly on a feature edge (`z>60` for a band whose quads start at `z = 60`) matches nothing: put it just outside (`z>59`). `min_x` … `max_z`, `top`, `bottom`, `tag:…` are unchanged.

Added in front of the core `FaceSelector` grammar so bores, shafts and hubs can be addressed without tagging: `r<V`, `r>V` (distance from the Z axis), `rx<V`, `rx>V`, `ry<V`, `ry>V` (distance from the X / Y axis), combinable with `&`, `|`, `!`. A mesh face matches only when **all** of its vertices satisfy the bound (not its centroid), so annular end caps of a tube (vertices at both `ri` and `ro`) are not picked up by `r<15`. The flip side: a solid cylinder's flat caps have all vertices on the rim, so `r>19` on a solid cylinder *does* select both caps — combine with `& !top & !bottom` (or use the side tag) when only the wall is meant.

### 2.3 Performance

Release build, macOS, 8 hardware threads, wall time of the solve (`[..ms]` in the summary, includes building the multigrid hierarchy), tolerance `1e-7`. Every run converged. (Smoother re-tuned in Phase 8, see below: iterations dropped 20–45 % except the shaft, 91 → 103; times are best of two on a machine that was not fully idle.)

| Case | Cells | DOFs | Jacobi it | Jacobi 8 thr | **MG it** | **MG 8 thr** | MG 1 thr | MG vs Jacobi (8 thr) |
|---|---|---|---|---|---|---|---|---|
| Kirsch plate, `h = 1.0` | 99 600 | 364 320 | 849 | 4.1 s | **29** | **0.76 s** | 1.9 s | 5.4× |
| Lamé tube, `h = 1.0` | 111 840 | 381 876 | 419 | 2.2 s | **21** | **0.60 s** | 1.6 s | 3.7× |
| Cantilever `200×20×10`, `h = 1.25` | 20 480 | 73 899 | 826 | 0.86 s | **21** | **0.12 s** | 0.29 s | 7.0× |
| Lamé tube, `h = 0.8` | 221 400 | 735 672 | 525 | 5.2 s | **18** | **1.08 s** | 2.8 s | 4.8× |
| Stepped shaft, `h = 1.0` (radial penalty supports) | 125 260 | 411 417 | 1385 | 7.8 s | **103** | **2.21 s** | 6.7 s | 3.5× |

Jacobi 1-thread times were 13.4 s / 7.4 s / 2.65 s / 18.2 s (Kirsch / Lamé 1.0 / cantilever / Lamé 0.8), i.e. multigrid on **one** thread already beats Jacobi on eight. Multigrid iteration counts are essentially independent of `h` (18–29 at 100–220k cells, shaft 103, vs. 419–1385 for Jacobi, which grows `~ 1/h`). Peak memory rises (Lamé `h = 0.8`: 154 → 283 MB) for the coarse stencil operators. Results agree with the Jacobi solve to far better than `1e-5` (stress percentiles identical to 5+ digits, `tests/solver.rs::mg`).

**Multigrid design (`multigrid.rs`).** Coarse levels double the voxel spacing on the node lattice (a coarse node exists where any fine node has it as a trilinear parent, so voids and holes need no special handling). The first coarse operator is the Galerkin product `Pᵀ K P`, assembled straight from the fine elements through eight precomputed 24×24 octant matrices (all elements are identical cubes); deeper levels use a generic sparse triple product on 27-slot 3×3-block stencils. Dirichlet DOFs become identity rows/columns (a coarse node is fixed where the coincident fine node is) and the radial-bearing penalty is propagated by `P`. Smoother: damped Jacobi with `ω = 1.7 / λmax(D⁻¹A)` per level (`λmax` from a 15-step power iteration with a 10 % margin; a fixed `ω = 0.6` was close to unstable on threads, gear teeth and shells, see §4.5), one sweep before and one after the coarse correction, so the cycle is symmetric positive definite and valid for CG; the coarsest level (≤ 900 DOFs, 3–5 levels in the benchmarks) is solved by dense Cholesky with a `1e-6·max diag` regularisation. The fine-level matvec stays the threaded matrix-free operator. Two pitfalls found on the way: with radial supports the body has a free rotation about Z (a near-null mode), and a `1e-10` coarse regularisation amplified round-off there until CG broke down (91 it vs. a stall at residual `6.6e-5`); with `1e-6` it converges, and as a safety net `analyze` re-solves with Jacobi (and warns) if a multigrid solve ever fails to converge. The V-cycle itself is serial; the fine-level matvec and smoothing dominate, so threads still help (6.7 s → 2.2 s for the shaft).

Remaining cost per iteration is memory-bound (stage-2 gather, the serial vector updates, thread spawns), hence 3–3.5× on 8 cores rather than 8×. **Earlier experiment (not kept):** a 3×3 nodal block-Jacobi preconditioner cut iterations by only 1–2 % (849 → 837, 419 → 409, 826 → 808) and gave no wall-time gain; the multigrid above cuts them 12–40×.

### 2.1 Surface stress recovery

Element-centre stress is `h/2` inside the surface, so it under-reads exactly where parts fail (bending fibres, notch roots). For every element with an exposed face the stress tensor is extrapolated outward, per Voigt component, `σ_surf = 1.5 σ_cell − 0.5 σ_neighbour` where the neighbour is the cell on the opposite side of the exposed face (if empty — a thin wall — the cell value is kept), then converted to von Mises. An element with several exposed faces takes the face with the **largest** von Mises: conservative, and a corner cell genuinely touches several surfaces. Interior cell values are unchanged and exposed in `FemSolution::{stress, vm}`; the recovered fields are `stress_surf` / `vm_surf` (`recover_surface`). **Free-surface correction.** On an exposed face that carries no fixity and no load the true traction `σ·n` is zero, but the voxel staircase has the wrong normal. For such faces the extrapolated tensor is projected onto the tangent plane of the **true mesh normal** (nearest mesh triangle within `1.5 h` of the face centre whose normal agrees with the voxel normal, `bc::free_face_normals`): `σ_t = P σ P`, `P = I − n nᵀ`, then von Mises of `σ_t`. Faces in the fix or any load selection keep the raw extrapolation. This lifted the Kirsch surface von Mises `Kt_net` from 2.36 → 2.53 (`h = 1.25`) and 2.45 → 2.58 (`h = 1.0`) against Peterson 2.72 (now −6.9 % / −5.0 % instead of −13 % / −10 %); the tabulated `σxx` component (also projected) is a little lower than before (27.1 / 27.6 MPa) because the normal part is removed. The other validations are unchanged. Limits: the formula is linear, so it is exact for linear fields (bending) and amplifies the already unbounded stress at clamp/load edges (those peaks are flagged as singularities, not sized to), and on staircase boundaries different exposed faces of one cell give slightly different tensors (reduced, not removed, by the correction).

### 2.2 Accuracy and limits

- **Stair-stepping.** Curved or sloped faces become voxel staircases; local stress there is noisy and the peak can be exaggerated, so p99 is the robust figure. `vox=…%` in the summary says how well the voxel volume matches the mesh (warning beyond ±5 %).
- **Thin features.** Walls thinner than about two cells are not resolved (the report warns when the thinnest bbox dimension has fewer than 4 cells). Refine with `--voxel` or `--max-cells`.
- **Linear statics only:** small displacements, isotropic material, one bonded part, no contact, no plasticity, no buckling of solids (frames: linear and lateral-torsional buckling via `buckling: N`, 4.12), no fatigue, thermal only as imposed temperature fields (no heat conduction), dynamics only as natural frequencies. A warning appears when `u_max > 1 %` of the largest dimension (rotations start to matter).
- **Printed plastics** are treated as isotropic bulk material; real FDM parts are markedly weaker across layers.
- **Singularities.** Clamp edges and load edges produce unbounded peak stress; do not size to `max`.
- **Loads on clamped nodes are dropped.** A load that lands on nodes that are also fixed is absorbed by the support (the report says how many pressure-face corners that affects).
- **Cut cells (default for one voxel part).** Every cell carries its filled volume fraction (8×8 X-rays; cells with ≥ 5 % fill are kept; stiffness, mass and thermal load scale with the fraction) and the surface recovery extrapolates to the TRUE wall (distance to the nearest CAD triangle) instead of a fixed half cell. LE1 at D went from −8.5 % to +0.7 %, torsion from +2.2 % to −0.04 %, a cantilever with sizes off the grid from −45 % to −14 % (details and the measured before/after table: `crates/sculta-fem/VALIDATION.md`, "Voxel cut cells"). `SCULTA_FC=off` restores the old occupancy; assemblies, tet10 and shells are unchanged. Cut cells whose material is a box against the cell faces or a union of slabs (inner corner) are integrated over that region only (`HexElement::boxes`, extents from x/y/z ray passes); before, a wall off the grid bent up to 24 % too stiff (issue #742). `SCULTA_SLAB=off` restores the scaled cut cells; details in VALIDATION.md, "Cut-cell walls off the grid". Rows below that predate this change (cell-centre occupancy) are marked in VALIDATION.md. The reported surface peak is the neighbour-confirmed value (second largest in a 1.5-cell boundary patch), the single-cell maximum is `peak_raw` in the JSON (`SCULTA_PEAK=raw` switches the headline back). Pressure is integrated on the CAD triangles (Gauss points spread with the hex8 shape functions), not on staircase faces: Lamé hoop −0.01 % / +0.22 % instead of −4.7 / −5.7 %. Forces (`--force`) are a uniform traction on the same CAD points; the voxel-face corners loaded a node outside a cut cell's material like a surface node (bracket at h = 2.4: +89 %).
- **Stress concentrations** are read at the true wall since the cut-cell change (see above); coarse meshes (bore < 10 cells across) still under-read `Kt` by 3-7 % (Kirsch rows below: the older rows are cell-centre values). Refine `--voxel` or use `--converge` / tet10 there before trusting `Kt`.
- **Curved boundaries converge non-monotonically in `h`** (the staircase changes shape with the grid phase), e.g. the pressurised tube below is +6.0 % / +8.8 % / +5.3 % / +3.3 % in `u_r` at `h = 2.5 / 1.25 / 1.0 / 0.8`. Budget about ±9 % on displacement at 8–10 cells through a curved wall.

## 3. Validation

All values from `cargo test -p sculta-fem --release -- --nocapture` (steel, `E = 210 GPa`, `ν = 0.3`).

| Case | Analytic | Measured | Error |
|---|---|---|---|
| Axial bar `100×10×10 mm`, `F = 1000 N`, `h = 2.5 mm` — tip `u_x` | `0.004762 mm` | `0.004744 mm` | −0.37 % |
| Axial bar — median von Mises | `10 MPa` | `10.0000 MPa` | 0.00 % |
| Cantilever `200×20×10 mm`, `F = 100 N`, `h = 2.5 mm` (4 cells through thickness) — tip `\|u_z\|` | `0.7619 mm` | `0.7574 mm` | −0.59 % |
| Cantilever — `σxx` at mid-span top layer `(0, 0, 3.75)` | `22.50 MPa` | `22.22 MPa` | −1.25 % |
| Cantilever, coarse `h = 5 mm` (2 cells through thickness) — tip `\|u_z\|` | `0.7619 mm` | `0.7563 mm` | −0.74 % (no shear locking) |
| **Shaft torsion** `cyl(r=10, L=100, segs=64)`, fix `bottom`, `T = 10 N·m` on `top`, `h = 1.0` (31 600 cells) — twist `φ = TL/(GJ)` | `7.882e-4 rad` | `8.054e-4 rad` | +2.19 % |
| Shaft torsion — `τ` at `r = 5 mm` (120 cells) | `3.183 MPa` | `3.255 MPa` | +2.25 % |
| Shaft torsion — applied moment / net force | `(0,0,10) N·m` / `0` | `(≈0, ≈0, 10.000) N·m` / `≈1e-14 N` | exact |
| **Thick tube, internal pressure** (Lamé, plane stress, open end) `pipe(ro=20, ri=10, L=120)`, fix `bottom`, `10 MPa` on `r<15`, `h = 1.0` (111 840 cells, 382k DOF, 419 CG it, 7.1 s) — hoop stress at `r = 15` (band `13.5…16.5`, mid-height) | `9.259 MPa` | `9.837 MPa` | +6.24 % |
| Thick tube, `h = 1.0` — outer-wall `u_r(ro)` | `6.349e-4 mm` | `6.686e-4 mm` | +5.30 % |
| Thick tube, **`h = 1.25`** (57 984 cells, 3.0 s) — hoop at `r = 15` / `u_r(ro)` | `9.259 MPa` / `6.349e-4 mm` | `10.024 MPa` / `6.908e-4 mm` | **+8.26 % / +8.80 %** — misses the 8 % target |
| Thick tube, `h = 2.5` / `h = 0.8` (probe) — `u_r(ro)` | `6.349e-4 mm` | `6.728e-4` / `6.559e-4 mm` | +5.97 % / +3.30 % |
| **Self-weight cantilever** `200×20×10 mm`, gravity `(0,0,-9.81)`, `ρ = 7850`, `h = 2.5` — tip `\|u_z\|` vs `qL⁴/(8EI)` | `0.008801 mm` | `0.008734 mm` | −0.76 % |
| Self-weight — applied `Fz` (clamped column's share excluded) | `−3.0803 N` (full weight) | `−3.0611 N` | −0.6 % |
| **Kirsch plate** `200×100×5`, hole `d = 10` (`d/W = 0.1`), uniaxial `σ = 10 MPa` gross, `h = 1.25` (50 992 cells, 5.3 s) — cell-centre peak `σxx` | `30.2 MPa` (Peterson `Kt_net = 2.72`, `σnet = 11.11 MPa`) | `24.30 MPa` (`Kt_net = 2.19`) | −19.5 % |
| Kirsch plate, `h = 1.25` — surface-recovered peak, before free-surface correction (`σxx` / `vm`) | `30.2 MPa` | `28.48` / `26.22 MPa` (`Kt_net = 2.56` / `2.36`) | −5.8 % / −13.2 % |
| Kirsch plate, `h = 1.25` — **surface vm with free-surface correction** (§2.1) | `30.2 MPa` (`Kt_net = 2.72`) | `28.14 MPa` (`Kt_net = 2.53`) | **−6.9 %** |
| Kirsch plate, `h = 1.0` (99 600 cells, 12.8 s) — cell-centre peak `σxx` | `30.2 MPa` | `25.39 MPa` (`Kt_net = 2.29`) | −16.0 % |
| Kirsch plate, `h = 1.0` — surface-recovered peak, before free-surface correction (`σxx` / `vm`) | `30.2 MPa` | `29.43` / `27.19 MPa` (`Kt_net = 2.65` / `2.45`) | −2.6 % / −10.0 % |
| Kirsch plate, `h = 1.0` — **surface vm with free-surface correction** | `30.2 MPa` (`Kt_net = 2.72`) | `28.71 MPa` (`Kt_net = 2.58`) | **−5.0 %** |
| Cantilever — **surface** `σxx` at the top fibre `c = 5 mm` (`M·c/I`) | `30.00 MPa` | `29.63 MPa` | −1.25 % |
| Equilibrium `\|R + F\| / \|F\|` (all cases) | `0` | `≤ 2.5e-8` | |
| Floating body / empty selector / zero force | clear `Model` / `Input` errors | fail in `< 1 ms` | |

**Notch accuracy vs `h/r` (rule of thumb from the Kirsch rows; two data points, hole radius `r = 5 mm`).** With the surface recovery the hole-edge `σxx` is within about 6 % of Peterson at `r/h = 4` and within about 3 % at `r/h = 5`; the von Mises surface value is 5–7 % low after the free-surface correction (10–13 % without it), so quote `vm_surf` as a mild under-estimate at notches. Without recovery the error is 16–20 %. So: use at least 4–5 cells across a notch or hole radius, and if a fillet radius is below `3h` the peak is not resolved at all — add a `Kt` margin of about 1.2 (`r/h = 4–5`) or refine. `Kt` still rises monotonically with refinement.

**Kirsch note (cell-centre values, before surface recovery).** The test asserts `2.0 ≤ Kt_net ≤ 3.6` for both the cell-centre and the surface value: the cell-centre value sits `h/2` inside the hole edge, where even the infinite-plate Kirsch field is 0.81× (`h = 1.0`) / 0.78× (`h = 1.25`) of the edge peak — the measured 0.84× / 0.80× of Peterson's `Kt_net` is that sampling effect (plus a small finite-width one), and `Kt` rises with refinement (2.19 → 2.29). Read hole-edge stress as a lower bound.

**Tube note.** The load is exact (selected bore faces project to `2·ri·L = 2400 mm²` in each direction, net force `0.000 N`) and the solver is converged (tightening the CG tolerance from `1e-7` to `1e-11`, or going from 32 to 128 polygon segments, leaves `u_r` unchanged to the digits printed (checked at `h = 2.5` and `h = 1.25` respectively); a solid-cylinder control with uniform pressure on all faces reproduces the exact hydrostatic `u_r` to four digits). The remaining 3–9 % is voxel-staircase discretisation error of a curved wall, which does not decrease monotonically with `h`. The asserted tolerance is 8 % at `h = 1.0` and 10 % at `h = 1.25`.

CG converges in 77 (bar, 3 075 DOF), 199 (coarse cantilever, 1 845 DOF) and 389 (cantilever, 10 935 DOF) iterations to a relative residual of `1e-7`; the 2 560-cell cantilever solves in about 0.17 s (release build).

The analytic references are Euler–Bernoulli; shear deformation adds about 0.2 % to the cantilever tip deflection, which is below the measured error.

## 4. Usage

### 4.1 CLI

```bash
sculta-fem run <script.sculta|-> --fix SEL (--load SEL --force fx,fy,fz | --pressure SEL:MPA | --torque SEL:Tx,Ty,Tz[@x,y,z] | --gravity gx,gy,gz)
    [--density RHO] [--part NAME[:MAT] ...] [--mat ID]
    [--e-gpa X] [--nu X] [--yield-mpa X] [--voxel H] [--max-cells N] [--tol T] [--precond mg|jacobi]
    [--case NAME ...load flags of that case...]   (repeatable, see 4.5)
    [--modes N] [--mode-png K out.png]                 (vibration modes, see 4.7; loads and --fix optional with --modes)
    [--heatmap out.png] [--deformed out.png] [--view iso|quad|front|...] [--size PX] [--scale-mpa X] [--json]
sculta-fem materials
sculta-fem mcp [--root DIR]...
```

`--fix-axes SEL:AXES` (repeatable) clamps only some displacement axes: `x`, `y`, `z`, and `r` = radial about the Z axis (`u·r̂ = 0`, e.g. bearing seats; free to turn and slide). `--fix` may be omitted when `--fix-axes` is given. `--pressure`, `--torque` and `--gravity` may be repeated and combined with each other and with `--load/--force`.

```bash
sculta-fem run shaft.sculta --fix bottom --torque top:0,0,10 --voxel 1.5          # M=(0,0,10.000)N*m, net F≈0
sculta-fem run tube.sculta  --fix bottom --pressure 'r<15:10' --gravity 0,0,-9.81  # pressure on the bore + self-weight
```

Exit codes: `0` ok, `1` runtime error, `2` usage error, `3` safety factor `< 1`.
Materials: `steel` (S235), `s355`, `c45`, `stainless`, `aluminium` (6061-T6), `al7075`, `titanium`, `pla`, `petg`, `abs`, `pa12`, or `custom` with `--e-gpa --nu --yield-mpa`.

### 4.2 MCP (`sculta-fem mcp`)

```json
{ "mcpServers": { "sculta-fem": { "command": "sculta-fem", "args": ["mcp", "--root", "/path/to/project"] } } }
```

Four tools (`tools/list` is about 1400 tokens, 5.6 kB, guarded by a test (< 5600 chars); `fem_frame` is about 350 and `fem_shell` about 320 of them). Thermal loads: `fem_check` `delta_t` (K or `"DT:gx,gy,gz[,gr]@x,y,z"`) + `alpha`; `fem_frame` `delta_t`, `thermal`, `alpha`; `fem_shell` `delta_t`, `delta_t_gradient`, `alpha`. The material table carries alpha (nominal datasheet values):

| Tool | Arguments | Result |
|---|---|---|
| `fem_check` | `code` or `path`, `fix` and/or `fix_axes: ["SEL:xyz|r"]`, then any of `load` + `force: [fx,fy,fz]`, `pressure: ["SEL:MPA"]`, `torque: ["SEL:Tx,Ty,Tz[@x,y,z]"]`, `gravity: [gx,gy,gz]` (at least one load, unless `modes` is given; `load` and `force` go together); optional `density`, `part` or `parts: [{name, mat}]` (bonded assembly, see 4.8), `modes` (≤ 40) with `mode_png` + `mode` (PNG path and 1-based mode number), `material` (alias `mat`), `e_gpa`, `nu`, `yield_mpa`, `voxel`, `max_cells`, `precond` (`mg`/`jacobi`), `elem` (`voxel` default / `tet10`, see 4.9), `required_sf`, `criterion` (4.11), `converge`, `vtk` (see 4.10), `cases: [{name, load, force, pressure, torque, gravity}]` (≤ 16; top-level loads are common to all), `heatmap` / `deformed` (PNG paths, worst case), `view` | the compact summary text (one block per case + `worst:` line); `isError: true` + `ERR: …` on failure (a panic inside a tool also becomes `isError` text) |
| `fem_materials` | — | material table |
| `fem_frame` | `section` (`tube`/`rod`/`rect`/`rect_tube`/`i`/`u`, or a standard-profile name such as `"IPE200"`), `points` (3-D polyline), `supports`, `loads` (`{at, force, moment, z_a}`), optional `unit`, `material` (or `custom` + `e_gpa`, `nu`, `yield_mpa`), `probes`, `max_element`, `line_loads`, `self_weight`, `shear` (default true), `required_sf`, `criterion`, `k_eff`, `buckling` (N lowest linear buckling factors), `max_deflection` | compact beam/frame summary, see 4.9 and 4.10 |
| `fem_shell` | `mesh` (generated: plate / cylinder / profile) or `nodes`, `supports` (`{node|set|near, fixed:[6 bools]}`), `quads` / `tris` (`{n, t, pressure}`), `loads`, `gravity`, `unit`, `material` (+ `e_gpa`, `nu`, `yield_mpa`, `density`), `required_sf`, `criterion`, `max_deflection` | compact shell summary, see 4.12 |

`--root DIR` (or `SCULTA_MCP_ROOT`) restricts every file read, file write and script import to those folders, like `sculta-print`.

### 4.3 Library

```rust
let opts = FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [0.0, 0.0, -100.0], ..Default::default() };
// or: loads: vec![Load::parse_pressure("r<15:10")?, Load::parse_gravity("0,0,-9.81")?], ..Default::default()
let (mesh, sol) = sculta_fem::analyze_script(src, None, &opts)?;
println!("{}", sol.report.summary());
let png = sculta_fem::render_stress_png(&mesh, &sol, 768, "iso", None)?;

// vibration modes (and/or static cases): analyze_full; assemblies: analyze_assembly / analyze_script_full_with_roots
let opts = FemOptions { fix: "min_x".into(), modes: 4, ..Default::default() };
let (mesh, a) = sculta_fem::analyze_script_full_with_roots(src, None, &opts, &[])?;
println!("{}", a.modal.as_ref().unwrap().report.summary());   // Hz, effective mass, n = 60 f1
let (png, _) = sculta_fem::render_mode_png(&mesh, a.modal.as_ref().unwrap(), 0, 768, "iso")?;
let opts = FemOptions { parts: vec![PartSpec::parse("bracket:pla")?, PartSpec::parse("pin:steel")?], ..opts };
```

### 4.4 Worked example: stepped shaft ("Wellenberechnung")

`crates/sculta-fem/examples/shaft.sculta` is a revolved C45 shaft along Z (mm): bearing seats Ø24 (z 0–20 and 140–160), middle Ø32 (z 20–140) with a gear band at z 60–80, Ø24→Ø32 shoulders with `r = 3` fillets, a 2×2 chamfer into the Ø20 drive journal (z 162–190). Loads and supports (one command, 125 260 cells, 411k DOF, 91 multigrid-CG iterations (1 385 with Jacobi), 1.9 s on 8 threads (7.8 s with Jacobi)):

```bash
sculta-fem run examples/shaft.sculta --mat c45 --voxel 1.0 \
  --fix-axes 'r>11&z>7&z<10:r' --fix-axes 'r>11&z>150&z<153:r' --fix-axes 'r<3&z<1:z' \
  --torque 'r<11&z>185:0,0,100' --torque 'r>14&z>59&z<81:0,0,-100' \
  --load 'r>14&z>59&z<81&x>1' --force -2000,0,0 --heatmap examples/shaft_heatmap.png
```

- **Bearings** are 2 mm wide support rings at the seat centres (`z = 8.5` and `151.5`) that hold the shaft **radially only** (`:r`, `u·r̂ = 0` about the Z axis, enforced by a penalty of `100·E·h`, ≈ 1 % leak), plus one axial stop point at the A end face (`:z`). Fully fixing both seats would clamp–clamp the shaft (bending moment `FL/8` instead of `FL/4`, locked axial/thermal expansion), and radial *x/y* patches still leak torque into the support (measured: only 71 % of the torque reached the Ø32 section); the radial constraint is free to turn and slide, so the torque path is statically determinate. Consequence: rotation about Z is a rigid-body mode (the load is torque-balanced, so the solve is consistent); `u_max` can contain an arbitrary rigid rotation and the report warns — read stresses and relative deflections.
- **Loads:** `T = 100 N·m` into the journal end face, the same torque taken out tangentially on the gear band, radial gear force `2000 N` (−x) on the `x > 0` half of the band. The tangential tooth-force bending is not modelled (add it vectorially to the radial force for a real gear).

Hand calculation (simply supported at the ring centres, `L = 143 mm`, gear at `z = 70`, `a = 61.5`, `b = 81.5`):

| Quantity | Hand | FEM | Error |
|---|---|---|---|
| Reactions `R_A = F·b/L`, `R_B = F·a/L` | `1139.9 N`, `860.1 N` | total `R = (2000.0, 0, 0) N` (supports are not split) | equilibrium |
| Bending moment at the gear `R_A·a` | `70.1 N·m` | (enters via the stress rows below) | |
| Torsion shear `τ = T·r/J`, Ø32 (z 120–135) / Ø32 (z 95–105) | `15.54 MPa` | `14.49` / `14.81 MPa` (cell values, outer layer) | −6.8 % / −4.7 % |
| Torsion shear, Ø20 journal (z 170–185), `τ = 63.66 MPa` | `63.66 MPa` | `61.06 MPa` | −4.1 % |
| Torsion shear, A side (z 30–50), no torque | `0` | `0.00 MPa` | |
| Nominal von Mises `σv = √(σb² + 3τ²)`, Ø32 at z 95–105 (`σb = 13.8 MPa`, `τ = 15.5 MPa`), circumferential mean | `28.61 MPa` | `26.01 MPa` (surface vm) | −9.1 % (asserted ≤ 10 %) |
| Same section, maximum around the circumference | `30.86 MPa` | `39.89 MPa` | +29 % (staircase noise of the cell maximum; not asserted) |
| Deflection under the gear, unit-load method with the stepped `EI(z)` (Ø24 ends) | `0.01094 mm` | `0.01059 mm` (axis node) | −3.2 % (asserted ≤ 15 %) |
| Shoulder B (z 140, fillet `r = 3`): peak surface vm vs nominal Ø24 at z 143 (`σb = 4.3`, `τ = 36.9` → `64.0 MPa`) | `Kt ≈ 1.3–1.5` (Peterson, `D/d = 1.33`, `r/d = 0.125`) | `94.8 MPa` → `Kt = 1.48` | above nominal as expected |
| Headline | | cell p99 `99.8`, surface p99 `101.3`, surface max `150.1 MPa` (journal end-face load edge, a loading singularity), `SF = 340/101.3 = 3.36` | |

The torsion shear is a few percent low because the cell-centre values sit `h/2` inside the surface (`τ ∝ r`, and the table rescales by `r_surface/r_cell`); the test is `tests/shaft.rs` (`cargo test -p sculta-fem --release --test shaft -- --nocapture`). With `h = 1.0` the `r = 3` fillet has only three cells, so the shoulder `Kt` is a rough indication (rule of thumb in §3).

### 4.5 Load cases, deformed shape, thin walls, robustness

**Load cases.** `--case NAME` (repeatable) starts a case; the `--load/--force/--pressure/--torque/--gravity` flags after it belong to that case, flags before the first `--case` are common to every case (e.g. self-weight). MCP: `cases: [{name, load, force, pressure, torque, gravity}]`; library: `FemOptions.cases` with `analyze_cases` / `analyze_script_cases_with_roots` (the single-case `analyze` / `analyze_script` refuse `cases` instead of dropping them). Grid, operator and multigrid hierarchy are built once; only the right-hand side changes, so a case costs one CG solve (cantilever `h = 1.25`, 3 cases: 0.45 s total, 35–40 iterations each, each case equal to its separate single solve to 1e-5). Output is one compact line per case and a final `worst:` line, e.g.

```text
FEM 3 cases steel (E=210.0GPa nu=0.30 Re=235.0MPa) h=1.250mm cells=20480 dofs=73899 mass=0.3140kg [451ms]
  fix=min_x (1 faces, 153 nodes)
case down: OK SF=4.215 | u_max=0.7586mm | vm cell p99=48.765 | surf p99=55.753 max=62.114 MPa @(-99.4,9.4,4.4)mm | R=(…,100.0)N | force F=(0,0,-100.0)N | cg 37 it (mg:4) eq_err=1e-8
case side: OK SF=14.262 | …
case grav: OK SF=285.3 | …
worst: down SF=4.215
```

`--heatmap` / `--deformed` (MCP `heatmap` / `deformed`) render the **worst** case (lowest SF, unconverged first); the exit status follows it too.

**Deformed shape.** `--deformed out.png` (MCP `deformed`) displaces the surface by the trilinearly interpolated nodal displacement times an automatic magnification so that the largest displacement is about 5 % of the bounding-box diagonal (the factor is printed, e.g. `x13.3`), coloured like the heatmap. With free-rotation supports (`:r`) `u_max` can contain a rigid rotation and the picture shows it.

**Thin walls.** The automatic voxel is `max(h_cap, min(bbox_min/6, wall/3))`, with `wall` the 1st percentile of Sculta's own opposite-wall thickness screen (`sculta_core::features`, no core change) and `h_cap` from `max_cells` (default 60k solid cells; the voxel grid itself is also capped at 30M cells). The warning itself measures the thickness along the normal at about 6000 area-weighted surface points (`wall.rs`, rays to the opposite wall through a `sculta_core::bvh4::Bvh4`): when at least 1 % of the surface has ≤ 2.5 cells through it, it gives that share, the thickness, the bounding box of the thin walls, the cell count and the voxel for 3 cells; `--converge` notes when only its coarse level is below the limit. Beveled enclosure `box(60,40,25) | bevel | shell(1.5, open_top=true)`: before `h = 4.2 mm`, 252 cells, voxel volume +79 %, a meaningless `SF = 1406`; now `h = 0.55 mm`, 66 643 cells, +11 %, `SF = 95` (2.7 cells through the wall at the 60k budget; `--max-cells 150000` reaches 3).

**Selector pitfalls found by the sweep** (each now has a clearer message or warning): `top` / `bottom` / `left`… are face *tags by normal direction*, so `--fix bottom` also clamps every downward-facing flank (thread undersides, a mug handle); a warning appears when such a fix spans > 40 % of the part in every axis, use `z<0.1`-style coordinate selectors for an end support. Coordinate selectors used to test the face centroid, so a large planar face split into triangles leaked into `x>28&x<42` (found by the flange case); since Phase 8 they require every vertex inside, like the radial ones, so hole walls are picked by `x>28&x<42` alone. Radial selectors need all vertices inside the bound and long faces must be split by profile points. A selector that finds no mesh faces now says exactly that; one that finds faces thinner than a cell says to refine the voxel.

**Multigrid on thin and helical parts.** First version (fixed `ω = 0.6`) needed the Jacobi fallback on gear, bolt and mug: 254 / 1015 / 189 iterations without it (the bolt took 10 s). The suspected cause, 2×2×2 coarsening merging material across thin gaps, was **not** the problem: the smoother was. On those parts `λmax(D⁻¹A)` exceeds the `~3.3` that `ω = 0.6` tolerates, so the smoother amplifies the highest modes. Scaling `ω` by a measured `λmax` per level (`ω = 1.7/λmax`) gives 50 / 33 / 70 iterations on the same parts, wins on every case (table below) and left connectivity-aware prolongation and a second smoothing sweep unnecessary (two sweeps cut iterations by only 10–20 % at the same time). The safety nets stay: if the residual is still above `1e-2` after 100 multigrid-CG iterations the solver restarts with Jacobi from the current iterate (warning `multigrid converged poorly … continued with Jacobi`, report `precond` = `jacobi (mg dropped)`), and a failed multigrid solve is re-solved with Jacobi.

**Robustness sweep** (`tests/robustness.rs`, release, 8 threads, automatic voxel, steel; every part must solve with `converged`, finite numbers and `eq_err < 1e-4`; none exceeds 15 s):

| Part | Supports / loads | Cells | CG it | Time | SF |
|---|---|---|---|---|---|
| `gear(20, module=2, h=10, bore=5)` | bore `r<6` fixed, 5 N·m tangential on `r>18` | 18 336 | 50 | 0.65 s | 54.6 |
| Hex bolt + `thread(3.2, 4.2, 1.6, 6)` | head underside `z<0.1`, 2 kN tension on the shank end | 61 815 | 33 | 0.71 s | 3.38 (thread crest ≈ 0.5 mm: thin-wall warning) |
| Enclosure `box|bevel|shell(1.5)` | floor fixed, 0.02 MPa on a side wall | 66 643 | 87 | 1.3–1.9 s | 95.0 |
| Mug `cyl|shell(3)` + `arc_tube` handle | base `z<0.1`, 20 N on the handle | 28 569 | 70 | 0.75 s | 220.8 |
| Flange `box|cut(cyl)` + 4 batch-cut holes | hole walls fixed, 5 MPa in the bore | 9 528 | 23 | 0.18 s | 21.9 |
| `revolve` pulley | bottom fixed, 20 N·m on the rim | 3 374 | 45 | 0.16 s | 132.4 |
| `loft` square taper | base fixed, 100 N sideways | 224 | 14 | 0.007 s | 55.4 |
| L-bracket `box | add(box | move)` | wall leg `min_x` fixed, 200 N on the tip | 2 052 | 22 | 0.04 s | 1.95 |
| `revolve` bar, `fix_axes` bearings | 2 radial rings + axial stop, torque pair + 300 N | 480 | 97 | 0.06 s | 25.6 |

Bugs found and fixed by the sweep: (1) automatic voxel ignored wall thickness (252-cell enclosure, mug handle invisible, `SF = 1406`); (2) multigrid was *slower* than Jacobi on thin helical geometry (9.96 s vs 2.2 s) → residual-based fallback; (3) `bottom`/`top` tags silently clamped thread flanks and handles → warning; (4) selector errors did not say what to change; (5) the shaft/MG coarse-level breakdown found in Phase 4b is guarded by a Jacobi re-solve. The MCP server wraps every tool call in `catch_unwind`, so a panic becomes an `isError` result with the message `ERR: internal panic in tool '…'` instead of killing the stdio loop (`src/mcp.rs` unit test).

### 4.6 Phase 8: selector semantics, multigrid smoother, review

**Multigrid before / after** (iterations / wall time on 8 threads, same machine, tolerance `1e-7`; "before" = fixed `ω = 0.6` with the iteration-100 Jacobi fallback; Jacobi = `--precond jacobi`; times of the second column group were taken while the machine was shared, hence the iteration counts are the reliable column):

| Case | Cells | Jacobi | MG before | MG after |
|---|---|---|---|---|
| Gear z20 m2 | 18 336 | 342 it / 1.06 s | 519 it / 2.4 s (dropped to Jacobi) | **50 it / 0.65 s** |
| Threaded bolt | 61 815 | 759 it / 2.2 s | 619 it / 2.7 s (dropped; 1015 it / 10.1 s without the drop) | **33 it / 0.70 s** |
| Mug (shell + handle) | 28 569 | 1416 it / 2.1 s | 1661 it / 2.9 s (dropped; 189 it / 1.1 s without) | **70 it / 0.76 s** |
| Enclosure shell 1.5 | 66 643 | 2790 it / 9.0 s | 98 it / 1.3 s | **87 it / 1.9 s\*** |
| Stepped shaft, `h = 1` | 125 260 | 1386 it / 8.0 s | 91 it / 1.9 s | 103 it / 2.2 s |
| Kirsch plate, `h = 1` | 99 600 | 849 it / 4.1 s | 42 it / 0.95 s | **29 it / 0.76 s** |
| Lamé tube, `h = 1` | 111 840 | 419 it / 2.2 s | 29 it / 0.65 s | **21 it / 0.60 s** |
| Cantilever, `h = 1.25` | 20 480 | 826 it / 0.86 s | 37 it / 0.16 s | **21 it / 0.12 s** |

\* machine under load; 1.3 s when idle. Tried and not kept: `ω` fixed at 0.3–0.5 (similar iterations but no stability guarantee), 2 sweeps on the coarse levels (iterations −10…20 %, time unchanged), connectivity-aware prolongation and stopping coarsening early (not needed once the smoother was fixed: the thin-gap hypothesis was refuted by the 33-iteration bolt).

**Coordinate selectors.** `x<V … z>V` now use the all-vertices rule (above, §2.0); consequences found while migrating: the shaft load `x>0` became `x>1` (vertices exactly on the symmetry plane no longer qualify, and a half-selection must be symmetric or it adds a spurious moment); `z>60` for a band whose quads start at 60 became `z>59`; the flange case lost its `z` band workaround. The bolt SF moved 2.52 → 3.38 and the mug 225.8 → 220.8 only because `z<0.1` / `z>13.2` now pick the end-face triangles rather than every triangle whose centroid is inside (MG and Jacobi agree to 1e-9 on both).

**New checks from the review:** a net moment about Z with radial-only supports (no equilibrium; CG would run to `max_iter`) now warns up front; `tol` must be in (0, 1), `max_iter` and `max_cells` ≥ 1, `density` finite and ≥ 0 (a `--tol 0` run used to spin 30 s and report `UNCONVERGED`, a negative density gave negative mass).

### 4.7 Phase 9: modal analysis (natural frequencies, critical speed)

`--modes N` (library `FemOptions.modes`, MCP `modes`, at most 40) computes the lowest N vibration modes `K φ = ω² M φ` on the same voxel model: lumped mass `ρ h³/8` per element corner (SI), the supports of `--fix` / `--fix-axes` as in the static check (radial seats via the same penalty), and **block LOBPCG** (pure Rust, no dependencies) preconditioned by the multigrid V-cycle. `--mode-png K out.png` renders mode shape K like `--deformed` (largest motion drawn at 5 % of the part diagonal, colour = motion size). Without loads (`--modes` only) no `--load`/`--fix` is needed: a body without supports is free-free and its rigid-body modes (relative `λ <= 1e-6 λ_top`, so a numerical zero, not a fixed Hz threshold) are listed as `rigid-body motion` and not counted in N. With loads the static cases are solved as usual in the same run.

```text
sculta-fem run beam.sculta --fix min_x --modes 4        # steel box 200x20x10, h=2
MODAL steel (E=210.0GPa nu=0.30 rho=7850.0kg/m3) h=2.000mm cells=5000 dofs=19998 mass=0.3140kg [515ms]
  mode 1: 209.5 Hz | bending along z | eff mass x/y/z = 0.00/0.00/0.61
  mode 2: 415.9 Hz | bending along y | eff mass x/y/z = 0.00/0.61/0.00
  mode 3: 1297.8 Hz | bending along z | eff mass x/y/z = 0.00/0.00/0.19
  mode 4: 2494.5 Hz | bending along y | eff mass x/y/z = 0.00/0.19/0.00
  lowest critical speed n=60*f1=12569.0 rpm (...)
  eigensolver: 21 it (mg:4) residual=4.5e-6
```

Each mode reports its frequency, the dominant displacement direction, the effective modal mass per axis as a fraction of the total mass (`Γ²/M`, the share of the body that moves with the mode when the support shakes along that axis), and a heuristic kind (`bending`, `axial`, `twist about X/Y/Z`, `motion` for compact bodies). The convergence target is a relative residual `1e-5` of the leading modes (the Rayleigh-quotient frequency error is quadratic in it, far below the discretisation error); a run that hits the iteration cap says so in a `warn:` line.

**Validation (release build, steel E = 210 GPa, ρ = 7850 kg/m³)**

| Case | FEM | Reference | Δ |
|---|---|---|---|
| Cantilever 200×20×10 mm, `h = 1` (40 000 cells, 139 k DOF, 20 it, 2.2 s): f₁ bending about the thin axis | 209.4 Hz | 208.9 Hz Euler–Bernoulli `(1.8751²/2π)√(EI/ρAL⁴)` | +0.2 % |
| same, f₂ (other axis) | 415.8 Hz | 417.8 Hz | −0.5 % |
| same, 2nd bending, thin axis | 1297.3 Hz | 1309.0 Hz (`4.6941²` mode) | −0.9 % |
| same, first torsion | 2995.9 Hz | 2970.5 Hz (Saint-Venant `β = 0.2287`, `√(GJ/ρI_p)/4L`) | +0.9 % |
| Free-free 200×20×10, `h = 2`: 6 rigid modes, first bending | 1317.0 Hz | 1329.0 Hz (`4.7300²`) | −0.9 % |
| Stepped shaft (`examples/shaft.sculta`, `h = 1`, 125 260 cells, 411 k DOF, 101 it, 24 s on a loaded machine), radial bearing seats at z = 8.5 / 151.5 | f₁ = 3035.3 Hz (x/y pair degenerate, 1 rigid rotation about Z; cut cells, 51 s) | 3063.9 Hz stepped Euler–Bernoulli beam, pinned at the bearings, consistent mass, 1 mm elements | −0.9 % |

The shaft reference is a 1-D Euler–Bernoulli model of the same revolve profile (circular sections read from the script, fillets included, no shear deformation, rotary inertia or gear mass; see `tests/shaft_modal.rs`). The quick hand estimate with one equivalent diameter `d = 32 mm` over the 143 mm bearing span, `f = (π/2)(d/4)√(E/ρ)/L²`, gives 3178 Hz (+3.7 % vs the beam model). **Critical speed:** the first bending frequency is the lowest lateral critical speed of a non-rotating-gyroscopic model, `n_crit = 60·f₁`: 60 × 3035.3 = **182 100 rpm** for this short, thick shaft (about 30× a typical gear-box shaft speed, so resonance is not the design driver here); the report prints that line for every modal run. It is a rough bound: gyroscopic stiffening, bearing compliance and attached masses (gears, couplings) are not in the model, so add their masses to the part or treat the number as an upper bound.

Limits: free rigid modes are only recognised when the Rayleigh quotient is a numerical zero relative to the highest converged one; an unsupported *thin* shell can have very low but non-zero flexible modes that look rigid-ish. Frequencies barely move with the voxel size on the cantilever (`h = 2.5 → 209.5 Hz`, `h = 2 → 209.5 Hz`, `h = 1 → 209.4 Hz`); on thin or curved parts refine until they stop moving.

### 4.8 Phase 10: bonded multi-part assemblies

Several scene parts are voxelised onto **one shared grid** and bonded at shared nodes (no contact, no sliding, no gaps): `--part NAME[:MAT]` (repeatable; a single plain `--part NAME` still just picks the part to analyse), MCP `parts: [{name, mat}]`, library `analyze_assembly(parts, unit, &FemOptions{parts: …})`. Every part has its own material (`NAME:pla`, `{"name":"pin","mat":"steel"}`; parts without one use `--mat` and its overrides). Cell ownership: a cell belongs to the part whose mesh contains its centre; where two parts overlap, the **later one wins** and a `warn:` reports the count. Selectors stay global (model coordinates, `min_x` is the global min), and `part:NAME:SEL` (or `part:NAME&SEL`) restricts one to the faces of that part: `--fix 'part:bracket:x<-24.9' --load 'part:pin:z>12.9'`. Densities are per part (gravity and modal mass), the report gives one line per part (cells, mass, p50/p99/max, SF) and the top-level numbers and `SF` are those of the part with the **lowest** SF. `--heatmap` colours the whole assembly on one scale, by default the p99 of the worst part (the stiffer part can saturate red; pass `--scale-mpa` to set the scale).

Implementation: the element operator keeps one unit 24×24 stiffness per distinct Poisson ratio plus an `E·h` scale per element (the uniform fast path is unchanged for one part: bit-identical results and iteration counts, `single_part_assembly_equals_plain_analysis`); the multigrid builds its first coarse operator from the per-element octant matrices with the element scale, deeper levels are Galerkin products, so the hierarchy follows the stiffness contrast automatically. The radial-seat penalty uses the largest `E`.

```text
sculta-fem run pin.sculta --part bracket:pla --part pin:steel --fix 'part:bracket:x<-24.9' \
   --load 'part:pin:z>12.9' --force 0,-300,0 --voxel 1
FEM OK assembly of 2 parts h=1.000mm cells=15480 dofs=53991 vox=100.1% mass=0.0274kg [380ms]
  ...
  part bracket (WORST) [pla E=3.500GPa Re=50.000MPa, 14200 cells, 0.0176kg]: vm p99=7.541 max=15.538 MPa SF=6.630
  part pin [steel E=210.0GPa Re=235.0MPa, 1280 cells, 0.0100kg]: vm p99=12.867 max=14.384 MPa SF=18.263
  cg: 35 it (mg:4) res=9.7e-8 eq_err=3.0e-9
```

**Validation (release, `tests/assembly.rs`)**

| Case | FEM | Reference | Δ |
|---|---|---|---|
| Steel 50 mm + aluminium 50 mm bar in series, 10×10 mm, F = 1000 N, `h = 2.5`: tip displacement | 9.589e-3 mm | `F(L₁/E₁A + L₂/E₂A)` = 9.627e-3 mm | −0.40 % |
| same, interface displacement | 2.348e-3 mm | `F L₁/E₁A` = 2.381e-3 mm | −1.4 % |
| Steel \| aluminium \| steel bars bonded side by side (symmetric, stiff cap loaded), steel share of the force at mid-length | 0.8588 (858.8 N of 1000 N) | `2E₁/(2E₁+E₂)` = 0.8589 | −0.01 % |
| Steel core in a PA12 block (E ratio 124:1), 64 000 cells: multigrid vs Jacobi iterations | **29 it** (0.51 s) | 561 it (1.6 s) | same `u_max` to 1e-4 |
| PLA bracket + steel pin (15 480 cells), runs, per-part SF, reaction = 300 N | 35 it, 0.4 s | – | – |
| Beam split into two steel halves vs one part (modal) | identical frequencies | – | < 1e-4 |

Note on the parallel-bars case: an unsymmetric steel/aluminium pair loaded on its geometric centre bends (the load line is 2.6 mm off the axial stiffness centre) and shows a 23 % shifted force split at mid-length — real physics, not a defect, which is why the validation uses the symmetric arrangement with a stiff end cap.

Limits: bonded only (a pin in a bore is glued to it, so bearing and friction slip, pre-load and contact opening are not modelled and the bore stress is optimistic where a real pin would separate); coincident-surface parts voxelise gap-free, but clearance fits thinner than the voxel disappear; per-part materials are isotropic; the interface faces of a `part:` selector may pick up a voxel ring of the neighbouring part within `0.9 h` of the selected triangles.

### 4.9 Phase 11: element forms (`--elem voxel|tet10`) and 1-D frames

The addon now has three ways to model a part. Pick by geometry:

| Form | Use it for | Do not use it for |
|---|---|---|
| `voxel` (default) | prismatic or blocky parts, fast checks, modal analysis, bonded assemblies, anything with sharp edges | curved surfaces where the peak stress matters (bores, fillets, notches): the staircase costs 5-9 % |
| `tet10` (`--elem tet10`, MCP `elem`) | curved parts (pipes, bores, holes, shafts), notch peaks, surface stress at curved faces | shells thinner than ~1.2 lattice cells (volume loss), sharp rims, modes, assemblies (clear error), quick iteration (about 10x slower) |
| `fem_shell` / `sculta-fem shell` | thin plates, sheet-metal brackets, tanks (t << span), given as a mid-surface mesh | thick or compact parts (use solids), local stress concentrations at holes unless meshed, plastic collapse |
| `fem_frame` / `sculta-fem frame` | tubes, rods, bars and frames given as a centre-line polyline: stay, boom, roll bar, rack | 3-D details (joints, holes), thin-wall local buckling, anything where shear deformation matters (members shorter than ~3 section depths) |

**`tet10`.** Body-fitted quadratic tetrahedra from isosurface stuffing on a BCC lattice (Labelle and Shewchuk 2007; the lattice origin is `bbox.min - h`, so aligned boxes mesh exactly), mid-edge nodes projected onto the surface; 4-point Gauss TET10 elements, block-sparse stiffness, threaded matvec, block-Jacobi PCG (1000-7000 iterations; multigrid is not available). Selectors, `--fix`, `--fix-axes`, all load kinds (consistent 6-node face tractions), load cases, report fields, heat map and deformed PNG work as for voxels (the heat map is IDW-interpolated from boundary nodes). `h` is `--voxel` (the lattice spacing); without it the mesher picks `min(min_dim/5, wall/2.5)` raised to fit a 150k-node budget (hard cap 200k nodes, then a clear error). `modes` and `parts` return an error that names the voxel path.

Measured (release, same cases and settings as section 3; voxel numbers are the rows above):

| Case | Reference | voxel | tet10 | tet10 detail |
|---|---|---|---|---|
| Cantilever tip deflection | 0.7619 mm | -0.59 % | **-0.48 %** | h = 2.5, 55k nodes, 1778 it, 5.2 s |
| Cantilever top-fibre stress | 30.00 MPa | -1.25 % | **0.00 %** (30.000) | |
| Shaft torsion, twist / surface tau | 7.882e-4 rad / 3.183 MPa | +2.19 % / +2.25 % | **+0.06 % / +0.33 %** | h = 2.5, 1197 it, 2.6 s |
| Self-weight tip | 0.008801 mm | -0.76 % | **-0.62 %** | h = 2.5, 1755 it |
| Kirsch plate, surface vm `Kt_net` | 2.72 | -5.0 % (h = 1.0) / -6.9 % (h = 1.25) | **-0.1 %** (2.717) | eighth model, h = 1.25, 150k nodes, 1872 it, 13.9 s; h = 2.5: -4.1 % |
| Lame pipe hoop at `r_i` (mid bands) | analytic | +8.3 % at `r = 15` (h = 1.25) | **-0.27 / +0.09 %** | quarter pipe, z symmetry plane, h = 2.5 and 2.0 |
| Lame `u_r(r_i)` / `u_r(r_o)` | analytic | +5.3 % (`r_o`, h = 1.0) | **+0.26..+0.66 % / +0.72..+1.22 %** | h = 2.5 and 2.0 |

Time on the 200x20x10 beam at `h = 2.5`: voxel 0.06 s (2.6k cells), tet10 5.5 s (165k DOF). Robustness pass over 9 varied parts (gear, threaded bolt, enclosure shell, mug, flange, pulley, loft, L-bracket, revolved bar): no panic, every part gives a result or a clear error; 0.6-16 s for tet10 vs 0.05-1.2 s for voxel.

Known limits of the tet10 mesher (isosurface stuffing without feature preservation):

- Sharp edges and free rims are chamfered/rounded: about -5 % hoop stress within one wall thickness of a free pipe rim (`u_r` -1.5 %). Gate the mid-length, not the rim.
- Thin shells lose volume (a 1.5 mm enclosure: -21 % volume at 0.8 lattice cells through the wall; the report warns, use voxels or a smaller `--voxel`).
- Results depend on the lattice spacing when the geometry is not aligned to it: near symmetry planes some mid-edge nodes stay straight where the Jacobian check would fail, giving Lame errors up to about -4 % at unaligned spacings (h = 1.5, 1.7). Prefer spacings that divide the part's main dimensions; use two spacings and compare.
- The pressure resultant on a coarse lattice is about 1 % low (5942 vs 6000 N in the Lame test).
- Block-Jacobi needs 1000-7000 iterations; SGS/IC(0) were rejected (a sequential sweep is slower per iteration than the threaded matvec).
- Linear tets (the stuffing result before upgrading) are not exposed; static single part only.

**`fem_frame` / `sculta-fem frame`.** `sculta-fem frame spec.json` (also `-` for stdin or an inline `{...}`; `--json` for the full report). 3-D Euler-Bernoulli beams, 6 DOF per node, banded Cholesky, automatic subdivision (`max_element`, default length/24; support and load points become nodes; they are snapped to the polyline within 0.2 % of its length with a `warn:`). Euler-Bernoulli by default (Timoshenko shear with `shear: true`, 4.10; it would add about 0.8 % to the 200 mm cantilever deflection). Local axes: `x` along the member, `z` = "up" for a horizontal member (global +Z; a vertical member uses `y = Y`), `rect(b, h)` has `b` along local `y`, `h` along local `z`. Sections: `tube(da, di)`, `rod(d)`, `rect(b, h)`, `rect_tube(b, h, t)`; `rect` torsion uses the standard `J` approximation, `rect_tube` the closed thin-wall formula. Supports: `{"at":[x,y,z],"type":"fixed|pinned"}` or `{"at":..,"dofs":"xyz rx"}`; loads `{"at":..,"force":[N],"moment":[N*m]}`; `probes` report `N, Vy, Vz, T, My, Mz`, `sigma_top/bottom`, `sigma max/min` (outer fibre), `tau`, `vm` at any station; the report also gives reactions, `u_max`, worst `sigma`/`vm`, `SF = Re/vm` and an equilibrium error.

```json
{"unit":"mm","material":"steel","section":{"type":"tube","da":30,"di":24},
 "points":[[0,0,0],[154,0,0],[283.9,0,-75]],
 "supports":[{"at":[0,0,0],"type":"fixed"}],
 "loads":[{"at":[225.95,0,-41.52],"force":[-875,0,-1515.54]}],"probes":[[80,0,0]]}
```

Validation (`tests/frame.rs`, all analytic, release or debug):

| Case | Reference | Measured |
|---|---|---|
| Cantilever 200 mm, rect 10(y)x20(z), `F = 100 N`, E = 210 GPa: tip / top-fibre stress | 0.19048 mm / 30.000 MPa | exact to 1e-6 |
| Same, rect 20x10 (weak axis) | 0.7619 mm / 60.00 MPa | exact to 1e-6 |
| Cantilever rod d12, root moment and tip deflection | `F L`, `F L^3/(3EI)` | rel. error < 1e-6 |
| Simply supported rod, central load: midspan deflection, `M = F L/4` | `F L^3/(48EI)` | rel. error < 1e-6 |
| L-frame (column 400 + beam 300, fixed base, vertical tip load): tip displacement, base moment | unit-load hand solution (bending + column rotation + axial) | rel. error < 1e-6 |
| Round shaft torsion: `T`, `tau = 16T/(pi d^3)` | 120 N*m, 39.114 MPa | exact to 1e-9 |
| **Bent tube** da 30 / di 24, E 200 GPa, hand calculation at x = 80 mm: `sigma_top` / `sigma_bottom` | +161.11 / -167.99 MPa | +161.115 / -167.992 MPa (+0.003 % / +0.001 %); the load point 0.0176 mm off the leg is snapped with a warning |

Limits: linear and small-displacement; point loads and uniform line loads (4.10); stresses are outer-fibre beam stresses (no stress concentration at joints or supports); combined shear is the conservative sum `tau_torsion + k V/A` in the von Mises value; `rect` torsion is an approximation; no joint flexibility; linear buckling only via `buckling: N` (4.12).

### 4.10 Phase 12: convergence check, patch selectors, frame line loads, VTK export

**`--converge` (MCP `converge: true`, `FemOptions.converge`; voxel and tet10, single part).** After the main solve the model is solved again at about 1.5 x `h` (if that grid does not fit the geometry and its modelled volume differs by more than 2 %, 1.25 / 1.75 / 1.4 / 1.6 / 2.0 are tried and the best one is kept; a remaining mismatch is a `warn:`). The report line `converge: h=2 vs 2.5mm: u_max +0.0% vm_max +2.0% p99 -0.3% -> stable` (JSON `convergence`) gives the change fine vs coarse of the displacement, the peak von Mises (max of cell and surface) and the p99 headline, plus a verdict: `stable` (all < 5 %), `check` (5..15 %), `singular?` (> 15 %, or a peak that rises > 5 % while the displacement is stable to 2 %: a sharp re-entrant corner or point load, where the peak never converges). Cost: one extra, cheaper solve.

| Case | u_max | vm_max | p99 | Verdict |
|---|---|---|---|---|
| Cantilever 200x20x10, voxel h = 2.0 vs 2.5 | +0.0 % | +2.0 % | -0.3 % | stable |
| L-bracket with sharp inner corner, voxel h = 1.0 vs 1.25 | +0.3 % | +7.0 % | -0.7 % | singular? |
| Same cantilever, tet10 h = 2.5 vs 3.125 | -2.1 % | -10.9 % | -1.8 % | check (the peak is the clamp edge) |

**Patch selectors `near(x,y,z,r)` and `box(x0,y0,z0,x1,y1,z1)`** (model units; every selector context: `--fix`, `--load`, `--pressure`, `--torque`, `--fix-axes`, MCP, combinable with `&`, `|`, `!`). Like the bound selectors a face matches when **every vertex** is inside (sphere / box, inclusive). So a patch on a long face needs profile points: a tube from `pipe(...)` has 60 mm tall side faces that no patch can select; build it with `revolve([...])` and split the wall every few mm (see `tests/selectors.rs`). Test: 100 N on `near(20,0,0,5)`, `box(15,-4,-3,25,4,3)` and two patches on a tube fixed by `near(0,0,-30,25)`: applied force = requested resultant exactly, reaction 100.000 N, equilibrium error < 2e-8.

**Frame (`fem_frame`) additions.** `line_loads: [{"member": i?, "q": [qx,qy,qz], "frame": "global|local"}]` is a uniform load in **N/m** on member `i` (polyline segment, 0-based; omitted = all members), `self_weight: true` adds `rho A g` per member (`gravity`, default `[0,0,-9.81]`), `shear: false` switches to Euler-Bernoulli (Timoshenko is the default since 4.11). Shear areas: Cowper's coefficient for `tube`/`rod` (`6(1+nu)(1+m^2)^2 / ((7+6nu)(1+m^2)^2 + (20+12nu)m^2)`, `m = di/da`), `5/6 A` for `rect`, the two webs `2t(h-t)` / `2t(b-t)` for `rect_tube`. Peak stresses are scanned at both ends and the middle of every element; section forces inside an element include the line load. Gates (`tests/frame.rs`, relative error < 1e-6):

| Case | Reference | Measured |
|---|---|---|
| Simply supported rod d12, L = 300 mm, q = 800 N/m (global and local frame): midspan deflection | `5 q L^4 / (384 E I)` = 0.39473 mm | exact |
| Same: `M` at L/2 and L/4, end reaction | `q L^2/8`, `q x (L-x)/2`, `q L/2` | exact |
| Self-weight cantilever rod d20, L = 400 mm: tip, root moment, root force | `rho A g L^4/(8EI)` = 0.046939 mm, `q L^2/2`, `q L` | exact |
| Timoshenko cantilever rect 10x20, L = 100 mm, P = 1000 N | `P L^3/(3EI) + P L/(kappa G A)` = 0.245524 mm (Euler-Bernoulli 0.238095 mm, +3.12 %) | exact |

**VTK export (`--vtk out.vtk`, MCP `vtk`, `sculta_fem::vtk::vtk_string`).** Legacy ASCII `DATASET UNSTRUCTURED_GRID` for ParaView/VisIt: voxel models as `VTK_HEXAHEDRON` on the used grid nodes, tet10 as `VTK_QUADRATIC_TETRA` (the worst case is written). Points are in model units; point data `displacement_mm` (vector, plus `von_mises_mpa` per node for tet10); cell data `von_mises_cell_mpa` and `von_mises_surface_mpa`. `tests/vtk.rs` checks header, point/cell counts, connectivity ranges, cell types and data lengths for both element forms.

### 4.11 Phase 13: engineering checks ("Nachweise")

All checks are reported in the text summary and in the JSON (`design` for solids; `verdict`, `buckling`, `deflection`, `required_sf`, `criterion` for frames). Options: `--required-sf X` / `required_sf` (default 1.5), `--criterion vm|tresca` / `criterion`.

| Check | Formula | Where |
|---|---|---|
| Yield safety | `S = Re / sigma_eq`, `sigma_vM = sqrt(sigma^2 + 3 tau^2)` (frames) or the 3-D von Mises; Tresca: `sigma_T = sigma_1 - sigma_3` (solids), `sqrt(sigma^2 + 4 tau^2)` (frames); verdict `FAILED: SF` when `S < required_sf` | solids and frames |
| Buckling of compression members (frames) | slenderness `lambda = k_eff L / i`, `i = sqrt(I_min / A)`, transition `lambda_c = pi sqrt(E / Re)`; Euler (`lambda >= lambda_c`) `sigma_cr = pi^2 E / lambda^2`; Johnson parabola (`lambda < lambda_c`) `sigma_cr = Re - Re^2 lambda^2 / (4 pi^2 E)`; `S_b = sigma_cr A / |N|` with the largest compression `N` of each member; `k_eff` default 1 (pinned-pinned; 0.5 clamped both ends, 2 cantilever) | frames |
| Deflection limit | `u_max <= limit`, `max_deflection` absolute (mm) or `"L/300"` (`L` = longest member); verdict `FAILED: DEFLECTION` | frames |
| Short members | warning for every member with `L/h < 10` (`h` = section depth): Timoshenko is on by default but a 3-D solid model (tet10) is recommended | frames |
| St.-Venant design value | peak von Mises (cell and surface values) over all elements and over the elements farther than `zone = max(2h, sqrt(area of the largest load/support patch))` from every load and support face (distance to the face triangles); the **outside value is the design value** (`sf_design = Re / design`), the overall peak is reported next to it. Singular peaks at point loads and fixes are not real. | solids |
| Mesh rule | cells (voxel; run length of solid cells through the design peak along x, y, z, the smallest) or lattice layers (tet10; ray cast to the surface along x, y, z) through the wall at the design peak: `< 3` voxels or `< 2` layers adds `MESH` to the verdict; the convergence verdict is folded in (`singular?` adds `SINGULAR`, `check` adds a note) | solids |

Timoshenko (default `shear: true`, `shear: false` = Euler-Bernoulli): `phi = 12 E I / (G A_s L^2)`, `A_s = kappa A` with `kappa = 5/6` (rectangle), Cowper `6(1+nu)(1+m^2)^2 / ((7+6 nu)(1+m^2)^2 + (20+12 nu) m^2)`, `m = di/da` (solid rod 0.886 at nu = 0.3 reducing the thick tube towards ~0.5 for thin walls), the two webs for `rect_tube`.

**Fatigue is not implemented.** A Goodman estimate without surface and size factors would suggest a verification the addon cannot give (no FKM); use the stresses from the heat map / VTK and an external fatigue check.

Gates (`tests/frame.rs`, `tests/design.rs`):

| Case | Reference | Measured |
|---|---|---|
| Timoshenko cantilever rect 10x20, L = 100 mm: tip | `P L^3/(3EI) + P L/(kappa G A)` | exact to 1e-6 (+3.12 % vs Euler-Bernoulli) |
| Euler column rod d20, L = 1000 mm, 10 kN (pinned-pinned): slenderness, `S_b` | `lambda = 200`, `sigma_cr = 51.8 MPa`, `S = 1.628` | exact to 1e-9 |
| Johnson column L = 300 mm, 20 kN: `S_b` | Johnson formula | exact to 1e-9 |
| `k_eff = 0.5` | `lambda = 100` | exact |
| Tresca vs von Mises frame (bending + torsion + shear) | `sqrt(s^2 + 4 t^2)` vs `sqrt(s^2 + 3 t^2)` | exact to 1e-9 |
| Tresca closed form (uniaxial, pure shear, hydrostatic, biaxial) | 100, 100, 0, 140 | exact |
| Cantilever (voxel, h = 2): vm overall 58.5 MPa, design value outside the 14.1 mm zone | `M c / I` at the zone edge 55.8 MPa | 55.4 MPa |
| 2 mm plate at h = 1 | 2 voxels through the wall | `FAILED: MESH` |
| L-bracket with `--converge` | `singular?` | `FAILED: SINGULAR` |

### 4.12 Shells (`fem_shell`) and frame buckling

**`sculta-fem shell <spec.json|-|'{json}'> [--json]`** (MCP `fem_shell`; library `sculta_fem::shell`). Linear-static thin shells on a generated mesh (`mesh`: plate / cylinder / profile box, L, U, hat with node sets `x0 x1 y0 y1 z0 z1 a0 a1 face`; `src/shellgen.rs`; a set load is a total force spread by edge length, `near:[x,y,z]` picks a node) or on a user mesh: `nodes` (3-D), `quads` and `tris` as `{n:[...], t, pressure}` (pressure in Pa along `+n`, `n = x,r x x,s`, i.e. counter-clockwise node order seen from +n), `supports` `{node, fixed:[ux,uy,uz,rx,ry,rz]}` (default all fixed), nodal `loads` `{node, force [N], moment [N*m]}`, `gravity`, `unit` m|cm|mm, `material` (+ overrides). Elements: MITC4 Reissner-Mindlin quad (kappa 5/6, tied shear) with a Q4 membrane plus condensed incompatible modes; DSG3 + CST triangle; warped quads are projected onto the mean plane with rigid offset links so rigid-body motion stays stress-free. In-plane rotation (drilling) is stabilised with a penalty `G t A t^2/(t^2+100 A)` (about `G t^3/100` for thin elements; see `drill_stiffness` and VALIDATION.md finding 1); solver is RCM-ordered skyline Cholesky with iterative refinement.

Report: `u_max`, reactions, von Mises and Tresca (top / mid / bottom, MPa), mass, equilibrium error. Checks as for frames: `required_sf` (default 1.5), `criterion` `von_mises|tresca`, `max_deflection` (mm or `"L/300"`, L = largest bbox extent); status `SHELL OK`, `SHELL FAIL` (verdict `SF`, `DEFLECTION` or `SF+DEFLECTION`) or `SHELL YIELD` (SF < 1). Validation (`tests/shell.rs`, `tests/nafems.rs`, `VALIDATION.md`): Navier simply supported and clamped plates +0.07 % / -0.09 %, cantilever strip -0.06 %, Scordelis-Lo -0.19 %, pinched cylinder -2.6 %, NAFEMS hemisphere +0.6 %, MacNeal-Harder twisted beam +0.8 % / +0.6 %, folded box tube -0.3 %; thin plates are locking-free (t/L = 1e-3). Known limit: coarse skewed meshes are a few % soft (12x2 twisted beam +3.5 %), triangles are stiffer than quads (-7.7 % on the box tube); stresses are from the shell mid-surface (no joint or weld stress concentration). CLI test: `tests/cli_shell.rs`, MCP test: `tests/mcp.rs`.

**Frame buckling.** `"buckling": N` in a frame spec (MCP `fem_frame`) adds the lowest N linear buckling factors lambda (critical load = lambda x applied loads) from `buckling.rs`; the text summary prints `linear buckling: load factors lambda = [...]`. The geometric stiffness holds the axial force and the bending-moment coupling `My v'' theta + Mz w'' theta` (lateral-torsional buckling, verdict `BUCKLING_LTB`); open sections `i` / `u` carry a warping DOF (Vlasov, `Iw`), a load can sit above / below the shear centre (`z_a`), and a channel has its shear-centre offset for axial force. Gates and limits: `VALIDATION.md`, "Lateral-torsional buckling".

## 5. Roadmap (Help Wanted)

1. **More load cases:** load cases exist for `fem_check` (4.5); open: cases for frames and shells, centrifugal loads, bearing loads with a cosine distribution.
2. **Partial constraints:** `--fix-axes` (4.4) covers roller faces and radial bearing seats; open: symmetry-plane shortcuts.
3. **Contact between assembly parts** (frictionless / bearing, clearance fits, bolt pre-load); bonded assemblies with per-part materials exist since §4.8.
4. **Better surface accuracy:** cut cells are done (2.2); open: adaptive (octree / tet) refinement near peaks, unfinished and awaiting a decision (`SCULTA_ADAPT_*`, `tetrefine.rs`); (body-fitted `tet10` exists since §4.9: feature-preserving meshing, a multigrid or IC preconditioner, modal and assembly support for tets, graded/adaptive meshes and distributed loads on frames are the open parts).
5. **Buckling of solids and shells** (frames incl. lateral-torsional: done, 4.12); modal analysis exists since §4.7 (add rotor-dynamics: gyroscopic terms, bearing stiffness and lumped attached masses for real critical speeds).
6. **Orthotropic print model** (layer-direction weakness for FDM) and per-material allowables.
7. Multithreaded V-cycle (smoothing and transfers are serial today; at 1–2 s solves the fine matvec still dominates), SIMD element kernel, parallel vector updates, Chebyshev smoother or W-cycle if hierarchies get deeper.
8. **In-script annotation of loads and fixtures** so the check travels with the model.

### Standard profiles (`src/profiles.rs`)

`"section": "IPE200"` (also `{"profile": ...}`) accepts IPE 80-400, HEA/HEB 100-400, `RHS<h>x<b>x<t>` (h along local z = strong axis), `SHS<a>x<t>` and `CHS<d>x<t>`; unknown names get an error listing the families. Only nominal dimensions are tabulated (EN 10365 for I/H with root radius `r`; hollow sections after EN 10210-2 with outer radius 1.5 t, inner t; dimensions are converted from mm to the frame `unit`). All properties are computed: root fillets as spandrels (`I`, `r` key), corner radii of rectangular tubes (`ro`, `ri` keys; sharp corners if omitted), `It` of rolled I sections with the ArcelorMittal fillet formula, of rectangular tubes by Bredt plus open-wall term, `Iw` of I sections from the flanges. Gates (`tests/profiles.rs`, computed vs published, release; tolerances A, Iy, Iz <= 1 %, It <= 5 %, Iw <= 3 %, not loosened): worst deviations A 0.09 %, Iy 0.21 %, Iz 0.95 % (IPE200: printed 142 cm4, exact 142.4; the model overshoots because the flange toe radius is not modelled), It 3.1 % (HEB200/HEB300: the fillet formula gives 57.9/183 vs printed 59.7/189 cm4), Iw 0.1 %. RHS100x50x5, RHS90x50x5 and CHS48.3x3.2 match to 0.1-0.3 % including It. Sources (read 2026-12-15, publisher values rounded to 3 digits): ArcelorMittal Orange Book "Beams - Parallel flange I sections - IPE - S355 - 1. Section properties" (https://orangebook.arcelormittal.com/index.php/node/6; IPE200/300/400, Iw printed in dm6) and "Beams - Wide flange beams - HE - S355 - 1. Section properties" (https://orangebook.arcelormittal.com/index.php/node/16; HE 200 A, HE 200 B, HE 300 B); eurocodeapplied.com "Design properties of hot finished Rectangular Hollow Section (RHS) for S235 steel class" (https://eurocodeapplied.com/design/en1993/rhs-design-properties; ro = 7.5, ri = 5 mm at t = 5, columns A, Iy, Iz, IT) and the CHS table (https://eurocodeapplied.com/design/en1993/chs-design-properties). Tata's own Blue Book pages could not be read (certificate error on tatasteeluk.com), so the hollow-section references are a secondary design table built on EN 10210-2, not the printed standard. **Unbelegt:** the Iw gate of HEA200 (108000 cm6) and the IPE/HEB torsion values rely on the same ArcelorMittal tables only; no independent second source was found; the EN 10210-2 Annex B / EN 10365 printed tables were not consulted. **It of rolled I/H sections, open point (checked, left unchanged):** the formula in use is `2/3 (b - 0.63 tf) tf^3 + 1/3 (h - 2 tf) tw^3 + 2 a D^4 - 0.420 tf^4` with `a = tw/tf (0.10 + 0.15 r/tf)` and `D = ((tf + r)^2 + (r + 0.25 tw) tw) / (2 r + tf)` (Roark-type fillet correction; written from memory, the Orange Book notes page https://orangebook.arcelormittal.com/node/162 section 3.2.6 only shows its formula as images and cites SCI P385 "Design of steel beams in torsion", which was not available). Against the published ArcelorMittal values it gives IPE200/300/400 +0.3/+0.6/0.0 %, HEA200 +2.2 %, HEB200/300 -3.1/-3.0 %. Variants tried and rejected: exact rectangle factor for the flange (no change), web `h - tf` (IPE +1 %, HEB -2.5 %), `D` with `tw/2` (all +2 %...-1.7 %); a least-squares refit of the two coefficients of `a` only reaches about 1.7 % worst case on the six sections, i.e. it would be curve fitting to six three-digit values, so it was not adopted. The residual pattern (HEA high, HEB low at equal r) shows the Roark fillet term does not capture the dependence on flange thickness; the proper fix needs the P385 formula itself. Gate tolerance stays 5 %. The deviation is conservative for HEB (less torsional stiffness) and non-conservative for HEA (+2 %).

**Angles `L` (equal and unequal; `L50x5`, `L100x50x8`, `{"type":"l","b","h","t","r1","r2"}`).** Area, centroid, `Iy`, `Iz`, product `Iyz` and the principal moments `Iu >= Iv` are computed from the two legs plus the root fillet (spandrel, `r1`) minus the two toe radii (`r2`, rounded at the inner leg ends as in EN 10056-1); by name the radii are approximated as `r1 = 1.25 t`, `r2 = r1/2` (the table radii vary slightly, e.g. 7/3.5 at L50x5, 16/8 at L150x12); `{"type":"l"}` takes `r1`, `r2` (default 0). In the frame model local `y` is the major axis `u` (`Iy = Iu`) and local `z` the minor axis `v` (`Iz = Iv`), so the member orientation has to put the legs accordingly; stresses are evaluated at the six leg corners in principal axes (`sigma = N/A + My z/Iu - Mz y/Iv`). The torsion constant is thin-walled, `(b + h - t) t^3 / 3` (6-12 % below the printed values: conservative, no fillet term); warping is neglected and the shear centre is not modelled. **Not covered, warning in every result:** flexural-torsional and lateral-torsional buckling of angles (the linear buckling of a column gives the flexural modes about `u` and `v` only). Gates (`tests/profiles.rs`, release): A, Iy, Iz, Iu, Iv of L50x5, L80x8, L100x10, L150x12, L150x90x10 and L100x65x8 against the ArcelorMittal Orange Book (https://orangebook.arcelormittal.com/node/220 equal leg, https://orangebook.arcelormittal.com/node/225 unequal leg, S355 tables, values rounded to 3 digits, read 2026-12-15; eurocodeapplied.com has no angle table) within 0.6 % (tolerance 1 %), centroid within 0.5 %, `tan alpha` 0.360 / 0.413 reproduced, thin-walled `It` -9...-12 % (gate 15 %); cantilever columns L100x100x10 and L150x90x10: Pcr within 0.05 % of Euler with `Iv`. The requested sizes L100x50x8 and L100x75x8 do not appear in the table (nearest L100x65x8 was used).

IPE200 simply supported beam: LTB `Mcr` within 0.5 % of `C1 Mcr0` (C1 = 1.365), HEA200 cantilever column within 0.1 % of Euler.
