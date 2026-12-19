# sculta-fem

Opt-in, pure-Rust linear-elastic strength pre-check for [Sculta](../../README.md) parts: model a part, then ask "does it hold?" in milliseconds. Voxel hexahedra (default), body-fitted quadratic tetrahedra (`--elem tet10`) a 1-D beam/frame solver (`frame`) or a thin-plate/sheet-metal shell solver (`shell`); no new dependencies. Not in `default-members`, so core `sculta` and `sculta.wasm` stay unchanged.

Design, validation numbers, limits and roadmap: [`contribute/sculta-fem.md`](../../contribute/sculta-fem.md).

## Agent quick-start

```bash
cargo build --release -p sculta-fem          # -> target/release/sculta-fem
```

1. Model the part with Sculta (`units("mm")` first, so `--voxel` and positions are in mm).
2. Pick faces with selectors: `min_x max_x min_y max_y min_z max_z top bottom tag:NAME`, combined with `a&b`, `a|b`, `!a`. Radial tests address bores and shafts: `r<V`, `r>V` (distance from the Z axis), `rx<V`, `ry>V` (X / Y axis). A face matches when all its vertices satisfy the bound; `x<V`, `x>V`, `y<V`, `y>V`, `z<V`, `z>V` work the same way (strict, every vertex inside; a bound exactly on a face edge matches nothing).
3. Run the check. `--force` is the **total** force in newtons over the load faces. Other loads superpose in the same solve: `--pressure SEL:MPA` (into the part), `--torque SEL:Tx,Ty,Tz[@x,y,z]` (N·m), `--gravity gx,gy,gz` (m/s², needs material density). All three are repeatable and need no `--load/--force`. `--delta-t DT[:gx,gy,gz[,gr]][@x,y,z]` adds a thermal load (K, linear field in K per model unit, radial `gr*r`; the part expands by `alpha*dT`, stress only where it is restrained); `--alpha` overrides the preset coefficient (`sculta-fem materials` lists it).

```bash
printf 'units("mm")\nbeam = box(200, 20, 10)\n' | sculta-fem run - \
  --fix min_x --load max_x --force 0,0,-100 --mat steel --voxel 2.5 --heatmap beam.png
```

```text
FEM OK | SF=4.230 (req 1.500) | surface vm max=57.285 MPa | u_max=0.7580mm | steel (E=210.0GPa nu=0.30 Re=235.0MPa) h=2.500mm cells=2560 ...
  u_max=0.7580mm @(100.0,0,5.000)mm
  vm cell p50=11.205 p99=42.295 max=43.527 | surf p99=56.299 max=57.285 MPa (surf max @(...)mm) | SF=Re/max(p99)=4.174
  cg: 20 it (mg:3) res=5.8e-8 eq_err=2.6e-9
  design (St.-Venant: zone 14.142mm around load/support patches ignored ...): vm outside=55.550 MPa -> SF_design=Re/vm=4.230 (required 1.500) OK
heatmap: beam.png (0..56.3 MPa blue->red)
```

Read it as: the first line is the verdict (`FEM OK|CHECK|FAILED|YIELD`, `SF` of the design block). **`SF_design = yield / peak von Mises outside the load/support zone`** is the number to judge by (`surf` = stress read at the true wall, where parts fail); the plain `max` is usually a stress singularity at a clamp or load edge (the report says so in a `warn:` line). Exit code `3` means `SF < 1`.

Tips:

- Refine with `--voxel H` (model units) when the report warns about few cells across the thinnest dimension or a voxel-volume deviation.
- The checks fail fast with a clear `ERR`: selector matched nothing, floating (unfixed) body, zero force, unknown material.
- `sculta-fem materials` lists presets; use `--mat custom --e-gpa … --nu … --yield-mpa …` for others.

## Element forms and frames

`--elem voxel` (default; fast, modal, assemblies, blocky parts; cut cells weight edge cells by their filled volume and the surface stress is read at the true wall: LE1 +0.7 %, torsion -0.04 %, sizes off the grid no longer distort the part; walls that are not a whole number of cells thick keep their bending stiffness: cut cells shaped as boxes or inner corners are integrated over the material only, a 5 mm plate at h = 2 went from −24 % to −0.04 %; forces are spread from the CAD surface like pressure; a warning names walls with ≤ 2.5 cells through them, measured along the normal; `SCULTA_FC=off` restores the old occupancy, `SCULTA_SLAB=off` the scaled cut cells) or `--elem tet10` (MCP `elem`): body-fitted quadratic tetrahedra for curved parts and fine notches. About 10x slower (0.6-16 s instead of 0.05-1.2 s), static single part only, thin shells < ~1.2 lattice cells lose volume. Measured against analytic references (voxel -> tet10): cantilever tip -0.59 % -> -0.48 %, top-fibre stress -1.25 % -> 0.00 %, shaft torsion +2.2 % -> +0.06 %, Kirsch plate `Kt_net` (h = 1.25) -6.6 % -> -0.1 % (voxel at h <= 0.8 now +0.1 %), Lamé hoop -0.01 / +0.22 % (voxel, pressure on the CAD surface) -> within 0.3 %. Coarse voxel meshes (bore < 10 cells across) stay 3-7 % low on notches: use `--converge` or tet10.

`sculta-fem frame spec.json [--json]` (MCP `fem_frame`) checks tubes, rods, I and U profiles, standard profiles by name (`"section": "IPE200"`, also HEA/HEB 100-400, `RHS100x50x5`, `SHS60x4`, `CHS48.3x3.2`, angles `L50x5` / `L100x50x8` or `{"type":"l","b":..,"h":..,"t":..}`: local y/z are the principal axes, flexural buckling about the weak axis v is covered, flexural-torsional / lateral-torsional buckling of angles is **not** (warning); properties incl. root fillets are computed from nominal dimensions, see `examples/frame_ipe200_beam.json`) and frames given as a 3-D polyline (Timoshenko beams by default, `shear: false` for Euler-Bernoulli); examples in `examples/frame_*.json`: section `tube`/`rod`/`rect`/`rect_tube`/`i` (`h,b,tw,tf`)/`u` (channel, same keys), supports, point forces and moments, `probes` for N, V, T, M and outer-fibre stress. Cantilever, simply supported beam, L-frame and shaft torsion are exact to 1e-6; the bent-tube hand calculation matches to 0.003 %. See `contribute/sculta-fem.md` §4.9. `"buckling": N` adds the lowest N linear buckling load factors (λ × applied loads; also printed in the text summary): column buckling from the axial force and **lateral-torsional buckling (Kippen)** from the bending moments; open sections `i`/`u` carry a warping DOF (Vlasov, `Iw`), compact ones use St. Venant torsion only. A failing Kipp mode reports `BUCKLING_LTB`. Loads act at the shear centre unless a load carries `"z_a": "top"|"bottom"|distance above the shear centre` (top-flange loading buckles earlier, a warning asks for `z_a` on every force load of an I/U beam); the channel `u` includes its shear-centre offset for axial force (flexural-torsional), not the Wagner term of weak-axis bending (warns). Thermal: `"delta_t": K` (all members) or `"thermal": [{member?, dt, dt_z, dt_y}]` (`dt_z`/`dt_y` = temperature difference across the section height, which bends the beam), `"alpha"` override.

`sculta-fem shell spec.json|-|'{json}' [--json]` (MCP `fem_shell`) checks thin plates and sheet metal given as a generated `mesh` (`{type:"plate",a,b,n,m,t,pressure}`, `{type:"cylinder",r,l,n,m,t,angle?}`, `{type:"profile",shape:"box"|"L"|"U"|"hat",b,h,c?,l,m,n,t}`; supports and loads name edge sets: `{"set":"x0"}`, `{"set":"x1","force":[0,0,-100]}`, `{"near":[x,y,z]}`) or as a node list plus `quads`/`tris` (`{n, t, pressure}`, Pa along +normal): MITC4 Reissner-Mindlin quads (locking-free) and DSG3 triangles, `supports`, nodal `loads`, `gravity`, `delta_t` (mean K), `delta_t_gradient` (K, `T(+n)-T(-n)`), `alpha`. Output: displacements, reactions, von Mises and Tresca at top/mid/bottom, mass, equilibrium error, and the same checks as frames: `required_sf`, `criterion` (`von_mises`|`tresca`) and `max_deflection` (mm or `"L/300"`) with a verdict. Validated against Navier plates, Scordelis-Lo, pinched cylinder and NAFEMS shells (`VALIDATION.md`); twisted beam within 1 % (24x4), folded box tube -0.3 %; coarse skewed meshes can still be a few % soft.

## Convergence, patches, VTK

`--adapt N` (MCP `adapt`, tet10 only) refines the mesh locally where the stress error is largest (Kirsch from a coarse h = 2.5: +1.0 % with a third of the DOF of uniform h = 1.25; thin plates such as LE1 are a known limitation, see VALIDATION.md). `--converge` (MCP `converge`) re-solves at ~1.5 x h and prints the change of displacement, peak and p99 stress with a verdict: `stable` (< 5 %), `check` (5-15 %), `singular?` (> 15 % or a rising peak at stable displacement: sharp inner corner / point load; do not trust the peak, add a fillet). Selectors `near(x,y,z,r)` and `box(x0,y0,z0,x1,y1,z1)` pick local load/support patches (every face vertex inside; long faces need profile points). `--vtk out.vtk` (MCP `vtk`) writes mesh, displacement and von Mises as legacy VTK for ParaView (voxel hexahedra or tet10 quadratic tets). Frames take `line_loads` (N/m, global or local), `self_weight` and `shear: true` (Timoshenko). See `contribute/sculta-fem.md` §4.10.

## Checks (Nachweise)

Every static report ends with a design block: peak von Mises **outside** the zone around load and support patches (St.-Venant: the peak at a point load or fix is not real, the outside value is the design value), `SF_design = Re/σ` against `--required-sf` (default 1.5, `--criterion tresca` optional), the wall thickness at the peak in voxels / lattice layers (rule: ≥ 3 / ≥ 2) and the convergence verdict. Frames add buckling (Euler / Johnson with `k_eff`; linear and lateral-torsional with `"buckling": N`), a deflection limit (`max_deflection` mm or `"L/300"`) and an `L/h < 10` short-beam warning. No fatigue check. Formulas: `contribute/sculta-fem.md` §4.11.

## Load cases and deformed shape

`--case NAME` starts a load case (later load flags belong to it; flags before the first case are common): one compact line per case and `worst: <case> SF=…`; grid and multigrid hierarchy are reused. `--deformed out.png` renders the displaced shape (auto-scaled to ~5 % of the bbox diagonal) of the worst case. MCP: `cases`, `deformed`. See `contribute/sculta-fem.md` §4.5.

## Natural frequencies and critical speed

`--modes N` (MCP `modes`; free rigid-body motions, e.g. the rotation of a shaft about Z, are detected and listed first as `rigid-body motion`, they do not count towards N) reports the lowest N vibration modes in Hz with effective mass per axis and direction, plus `n = 60·f1` rpm for the first one; no loads or supports are needed (no `--fix` = free-free, rigid-body modes are listed). `--mode-png K out.png` (MCP `mode_png` + `mode`) renders mode K. Cantilever 200×20×10 steel: f₁ 209.4 Hz vs 208.9 Hz beam theory, f₂ −0.5 %, first torsion +0.9 %; the stepped shaft example 3035.3 Hz vs 3063.9 Hz (1-D beam, -0.9 %). See `contribute/sculta-fem.md` §4.7.

## Assemblies with several materials

`--part bracket:pla --part pin:steel` (MCP `parts: [{name, mat}]`) analyses several scene parts bonded on one voxel grid with their own materials; per-part p99/max/SF in the report, the worst part drives the exit status. Restrict a selector to one part with `part:NAME:SEL`, e.g. `--load 'part:pin:z>12.9'`. Series bar −0.4 %, parallel force split −0.01 %, multigrid 29 vs Jacobi 561 iterations at a 1:124 stiffness jump. See §4.8.

## Runtime

Wall time of the installed release binary (`cargo install --path crates/sculta-fem`), including the evaluation of the Sculta script, median of 3 runs on an Apple M2 (8 cores, 8 GB), 2026-12-15:

| Case | Command (abridged) | DOF | Time |
|---|---|---|---|
| Cantilever 20×20×200 mm, voxel (automatic size) | `run --fix min_x --load max_x --force 0,0,-1000` | 9 k | 0.05 s |
| Same, fine voxel h = 1 mm | `… --voxel 1` | 266 k | 0.50 s |
| Same, TET10 | `… --elem tet10` | 82 k | 0.67 s |
| Angle bracket with bore, voxel + convergence check | `… --converge` | 13 k | 0.12 s |
| Plate with hole 200×100×5 mm, voxel h = 1 mm | `… --voxel 1` | 361 k | 0.96 s |
| Same, TET10 | `… --elem tet10` | 166 k | 1.4 s |
| Same, TET10 with 3 adaptive cycles | `… --elem tet10 --adapt 3` | 219 k | 6.8 s |
| Stepped shaft, torque + gear load, voxel h = 1 mm | `examples/shaft.sculta` | 428 k | 5.1 s |
| Stepped shaft, 2 natural frequencies, voxel h = 2 mm | `… --modes 2` | 60 k | 1.4 s |
| Bent tube Ø30×3 (pull-up bar), voxel h = 0.5 mm | `… --voxel 0.5` | 2.6 M | 11.7 s |
| Simply supported IPE200 beam with lateral-torsional buckling | `frame examples/frame_ipe200_beam.json` | – | 0.01 s |
| Sheet-metal plate, 200 shell elements | `shell examples/shell_plate.json` | 1.3 k | 0.01 s |
| Sheet-metal box beam | `shell examples/shell_box_beam.json` | 1.9 k | 0.02 s |

Rule of thumb: a static voxel check takes about 2–5 s per million DOF (default automatic size: well under 1 s), TET10 takes several times longer for the same part, and frames and shells answer in milliseconds. The TET10 path stops at 200 000 nodes; choose a coarser `--voxel` spacing (or the voxel path) for large parts.

## Solver

Matrix-free CG with a geometric multigrid V-cycle (default, 30–90 iterations independent of the mesh size); `--precond jacobi` (MCP `precond`) selects plain Jacobi. 3–5× faster than Jacobi on 100–220k-cell models, see `contribute/sculta-fem.md` §2.3.

## Shafts and bearings

`--fix-axes SEL:AXES` clamps only some axes (`x`, `y`, `z`, or `r` = radial about Z, free to turn and slide), so a bearing seat does not clamp the shaft or leak torque. See `examples/shaft.sculta` (stepped shaft, torque + gear load, hand calculation, heatmap `examples/shaft_heatmap.png`) and `contribute/sculta-fem.md` §4.4.

## MCP

```json
{ "mcpServers": { "sculta-fem": { "command": "sculta-fem", "args": ["mcp", "--root", "."] } } }
```

Tools: `fem_check` (`code` or `path`, `fix` and/or `fix_axes`, loads via `load`+`force`, `pressure`, `torque`, `gravity`; optional `part` or `parts`, `modes`, `mode_png`, `material` (alias `mat`), `voxel`, `precond`, `heatmap`, `deformed`, `cases`, `elem`, `converge`, `vtk`, …), `fem_materials`, `fem_frame` (beam/frame, optional `buckling`) and `fem_shell` (plates/sheet metal, see above). `--root` limits every file the server reads or writes.

## Tests

```bash
cargo test -p sculta-fem --release -- --nocapture   # analytic validation (bar, cantilever, torsion, Lamé tube, self-weight, Kirsch, NAFEMS, frames, shells, buckling, thermal) + MCP round trip; 142 tests
```
