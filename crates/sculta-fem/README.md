# sculta-fem

Opt-in, pure-Rust linear-elastic strength pre-check for [Sculta](../../README.md) parts: model a part, then ask "does it hold?" in milliseconds. Voxel hexahedra, matrix-free CG, no new dependencies. Not in `default-members`, so core `sculta` and `sculta.wasm` stay unchanged.

Design, validation numbers, limits and roadmap: [`contribute/sculta-fem.md`](../../contribute/sculta-fem.md).

## Agent quick-start

```bash
cargo build --release -p sculta-fem          # -> target/release/sculta-fem
```

1. Model the part with Sculta (`units("mm")` first, so `--voxel` and positions are in mm).
2. Pick faces with selectors: `min_x max_x min_y max_y min_z max_z top bottom tag:NAME`, combined with `a&b`, `a|b`, `!a`. Radial tests address bores and shafts: `r<V`, `r>V` (distance from the Z axis), `rx<V`, `ry>V` (X / Y axis). A face matches when all its vertices satisfy the bound; `x<V`, `x>V`, `y<V`, `y>V`, `z<V`, `z>V` work the same way (strict, every vertex inside; a bound exactly on a face edge matches nothing).
3. Run the check. `--force` is the **total** force in newtons over the load faces. Other loads superpose in the same solve: `--pressure SEL:MPA` (into the part), `--torque SEL:Tx,Ty,Tz[@x,y,z]` (N·m), `--gravity gx,gy,gz` (m/s², needs material density). All three are repeatable and need no `--load/--force`.

```bash
printf 'units("mm")\nbeam = box(200, 20, 10)\n' | sculta-fem run - \
  --fix min_x --load max_x --force 0,0,-100 --mat steel --voxel 2.5 --heatmap beam.png
```

```text
FEM OK steel (E=210.0GPa nu=0.30 Re=235.0MPa) h=2.500mm cells=2560 ...
  u_max=0.7584mm @(100.0,0,5.000)mm
  vm cell p50=11.205 p99=42.295 max=43.527 | surf p99=56.299 max=57.399 MPa (surf max @(...)mm) | SF=Re/max(p99)=4.174
  cg: 20 it (mg:3) res=5.8e-8 eq_err=2.6e-9
heatmap: beam.png (0..56.3 MPa blue->red)
```

Read it as: **`SF = yield / max(p99 cell, p99 surface)`** is the number to judge by (`surf` = stress extrapolated to the exposed surface, where parts fail); `max` is usually a stress singularity at a clamp or load edge (the report says so in a `warn:` line). Exit code `3` means `SF < 1`.

Tips:

- Refine with `--voxel H` (model units) when the report warns about few cells across the thinnest dimension or a voxel-volume deviation.
- The checks fail fast with a clear `ERR`: selector matched nothing, floating (unfixed) body, zero force, unknown material.
- `sculta-fem materials` lists presets; use `--mat custom --e-gpa … --nu … --yield-mpa …` for others.

## Load cases and deformed shape

`--case NAME` starts a load case (later load flags belong to it; flags before the first case are common): one compact line per case and `worst: <case> SF=…`; grid and multigrid hierarchy are reused. `--deformed out.png` renders the displaced shape (auto-scaled to ~5 % of the bbox diagonal) of the worst case. MCP: `cases`, `deformed`. See `contribute/sculta-fem.md` §4.5.

## Natural frequencies and critical speed

`--modes N` (MCP `modes`) reports the lowest N vibration modes in Hz with effective mass per axis and direction, plus `n = 60·f1` rpm for the first one; no loads or supports are needed (no `--fix` = free-free, rigid-body modes are listed). `--mode-png K out.png` (MCP `mode_png` + `mode`) renders mode K. Cantilever 200×20×10 steel: f₁ 209.4 Hz vs 208.9 Hz beam theory, f₂ −0.5 %, first torsion +0.9 %; the stepped shaft example 3082.8 Hz vs 3063.9 Hz (1-D beam). See `contribute/sculta-fem.md` §4.7.

## Assemblies with several materials

`--part bracket:pla --part pin:steel` (MCP `parts: [{name, mat}]`) analyses several scene parts bonded on one voxel grid with their own materials; per-part p99/max/SF in the report, the worst part drives the exit status. Restrict a selector to one part with `part:NAME:SEL`, e.g. `--load 'part:pin:z>12.9'`. Series bar −0.4 %, parallel force split −0.01 %, multigrid 29 vs Jacobi 561 iterations at a 1:124 stiffness jump. See §4.8.

## Solver

Matrix-free CG with a geometric multigrid V-cycle (default, 30–90 iterations independent of the mesh size); `--precond jacobi` (MCP `precond`) selects plain Jacobi. 3–5× faster than Jacobi on 100–220k-cell models, see `contribute/sculta-fem.md` §2.3.

## Shafts and bearings

`--fix-axes SEL:AXES` clamps only some axes (`x`, `y`, `z`, or `r` = radial about Z, free to turn and slide), so a bearing seat does not clamp the shaft or leak torque. See `examples/shaft.sculta` (stepped shaft, torque + gear load, hand calculation, heatmap `examples/shaft_heatmap.png`) and `contribute/sculta-fem.md` §4.4.

## MCP

```json
{ "mcpServers": { "sculta-fem": { "command": "sculta-fem", "args": ["mcp", "--root", "."] } } }
```

Tools: `fem_check` (`code` or `path`, `fix` and/or `fix_axes`, loads via `load`+`force`, `pressure`, `torque`, `gravity`; optional `part` or `parts`, `modes`, `mode_png`, `mat`, `voxel`, `precond`, `heatmap`, `deformed`, `cases`, …) and `fem_materials`. `--root` limits every file the server reads or writes.

## Tests

```bash
cargo test -p sculta-fem --release -- --nocapture   # analytic validation (bar, cantilever, torsion, Lamé tube, self-weight, Kirsch) + MCP round trip
```
