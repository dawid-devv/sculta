//! Body-fitted quadratic tetrahedra (`--elem tet10`): isosurface-stuffed BCC mesh, TET10 stiffness in a block
//! sparse matrix, block-Jacobi PCG, nodal stress recovery. Same loads, selectors, supports and report as
//! the voxel path. Modal analysis and assemblies stay voxel-only.

use crate::bc::{no_faces_message, parse_selector, Selector};
use crate::element::von_mises;
use crate::loads::{Load, LoadSummary};
use crate::tet10::{self, TetOp};
use crate::tetmesh::{self, TetMesh, TriGrid, TET_EDGES};
use crate::tetrefine;
use crate::voxel::VoxelGrid;
use crate::{fmt_g, percentile, AxisFix, FemError, FemMaterial, FemOptions, FemReport, FemSolution, Result};
use sculta_core::math::Vec3;
use sculta_core::{PolyMesh, Unit};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

/// Tet-specific part of a solution (node positions in model units; stresses in Pa).
pub struct TetSolution {
    pub mesh: Arc<TetMesh>,
    /// Displacement is `FemSolution::disp` (m, 3 per node). Node-averaged stress (Voigt, Pa) for every node.
    pub node_stress: Vec<[f64; 6]>,
    pub node_vm: Vec<f64>,
    /// Nodes on a boundary triangle (corner or mid-edge node).
    pub on_boundary: Vec<bool>,
    /// Zienkiewicz-Zhu stress-error density per tet (squared, Pa^2): element stress minus the node-averaged one.
    pub elem_err: Vec<f64>,
    bucket: HashMap<(i32, i32, i32), Vec<u32>>,
    cell: f64,
}

impl TetSolution {
    fn key(&self, p: Vec3) -> (i32, i32, i32) {
        ((p.x / self.cell).floor() as i32, (p.y / self.cell).floor() as i32, (p.z / self.cell).floor() as i32)
    }

    /// Nearest node (optionally boundary nodes only) within `max_r` (model units).
    pub fn nearest_node(&self, p: Vec3, boundary_only: bool, max_r: f64) -> Option<usize> {
        let k = self.key(p);
        let rings = (max_r / self.cell).ceil().max(1.0) as i32;
        let mut best: Option<(f64, usize)> = None;
        for r in 0..=rings {
            for dk in -r..=r {
                for dj in -r..=r {
                    for di in -r..=r {
                        if di.abs().max(dj.abs()).max(dk.abs()) != r {
                            continue;
                        }
                        if let Some(v) = self.bucket.get(&(k.0 + di, k.1 + dj, k.2 + dk)) {
                            for &n in v {
                                if boundary_only && !self.on_boundary[n as usize] {
                                    continue;
                                }
                                let d = (self.mesh.nodes[n as usize] - p).len_sq();
                                if best.is_none_or(|b| d < b.0) {
                                    best = Some((d, n as usize));
                                }
                            }
                        }
                    }
                }
            }
            if let Some((d, _)) = best {
                // Anything in the next ring is at least r * cell away.
                if d.sqrt() <= r as f64 * self.cell {
                    break;
                }
            }
        }
        best.filter(|b| b.0.sqrt() <= max_r).map(|b| b.1)
    }
}

impl TetSolution {
    /// Inverse-distance weights `(node, w)` (sum 1) of the (boundary) nodes within `1.6 h` of `p` (model units);
    /// empty when none is that close.
    pub fn idw(&self, p: Vec3, boundary_only: bool) -> Vec<(usize, f64)> {
        let k = self.key(p);
        let r2 = (1.6 * self.mesh.h).powi(2);
        let mut out: Vec<(usize, f64)> = Vec::new();
        for dk in -2..=2 {
            for dj in -2..=2 {
                for di in -2..=2 {
                    if let Some(v) = self.bucket.get(&(k.0 + di, k.1 + dj, k.2 + dk)) {
                        for &n in v {
                            if boundary_only && !self.on_boundary[n as usize] {
                                continue;
                            }
                            let d2 = (self.mesh.nodes[n as usize] - p).len_sq();
                            if d2 <= r2 {
                                out.push((n as usize, 1.0 / (d2 + 1e-6 * self.mesh.h * self.mesh.h)));
                            }
                        }
                    }
                }
            }
        }
        let sum: f64 = out.iter().map(|o| o.1).sum();
        for o in &mut out {
            o.1 /= sum;
        }
        out
    }
}

fn build_index(mesh: &Arc<TetMesh>, on_boundary: Vec<bool>, node_stress: Vec<[f64; 6]>, node_vm: Vec<f64>, elem_err: Vec<f64>) -> TetSolution {
    let cell = mesh.h.max(1e-12);
    let mut ts = TetSolution { mesh: Arc::clone(mesh), node_stress, node_vm, on_boundary, elem_err, bucket: HashMap::new(), cell };
    for (i, p) in mesh.nodes.iter().enumerate() {
        let k = ts.key(*p);
        ts.bucket.entry(k).or_default().push(i as u32);
    }
    ts
}

/// Tet solution for modal/other dummies: nothing.
pub(crate) fn empty_grid(h: f64) -> VoxelGrid {
    VoxelGrid { origin: Vec3::new(0.0, 0.0, 0.0), h, nx: 0, ny: 0, nz: 0, solid: Vec::new() }
}

/// 6-node boundary face: corner ids, mid ids, owner element.
struct Face6 {
    n: [u32; 6],
}

fn edge_local(p: usize, q: usize) -> usize {
    TET_EDGES.iter().position(|e| (e[0] == p && e[1] == q) || (e[0] == q && e[1] == p)).expect("edge of a tet")
}

fn faces6(tm: &TetMesh) -> Vec<Face6> {
    tm.bfaces
        .iter()
        .zip(tm.bface_tet.iter())
        .map(|(f, &t)| {
            let corners = tm.tets[t as usize];
            let loc: [usize; 3] = std::array::from_fn(|i| corners.iter().position(|&c| c == f[i]).expect("face node in owner tet"));
            let el = &tm.tet10[t as usize];
            let mid = |i: usize, j: usize| el[4 + edge_local(loc[i], loc[j])];
            Face6 { n: [f[0], f[1], f[2], mid(0, 1), mid(1, 2), mid(2, 0)] }
        })
        .collect()
}

/// 3-point rule on the reference triangle.
const TRI_GP: [([f64; 2], f64); 3] = [([1.0 / 6.0, 1.0 / 6.0], 1.0 / 6.0), ([2.0 / 3.0, 1.0 / 6.0], 1.0 / 6.0), ([1.0 / 6.0, 2.0 / 3.0], 1.0 / 6.0)];

/// Shape functions of the 6-node triangle and their `(s, t)` derivatives.
fn tri6_shape(s: f64, t: f64) -> ([f64; 6], [[f64; 2]; 6]) {
    let l = [1.0 - s - t, s, t];
    let dl = [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]];
    let mut n = [0.0; 6];
    let mut d = [[0.0; 2]; 6];
    for i in 0..3 {
        n[i] = l[i] * (2.0 * l[i] - 1.0);
        for c in 0..2 {
            d[i][c] = (4.0 * l[i] - 1.0) * dl[i][c];
        }
    }
    for (k, (a, b)) in [(0usize, 1usize), (1, 2), (2, 0)].into_iter().enumerate() {
        n[3 + k] = 4.0 * l[a] * l[b];
        for c in 0..2 {
            d[3 + k][c] = 4.0 * (dl[a][c] * l[b] + l[a] * dl[b][c]);
        }
    }
    (n, d)
}

/// Integration points of a face: `(N, area vector n dA (outward), position)`.
fn face_points(xs: &[[f64; 3]], f: &Face6) -> Vec<([f64; 6], Vec3, Vec3)> {
    TRI_GP
        .iter()
        .map(|(st, w)| {
            let (n, d) = tri6_shape(st[0], st[1]);
            let (mut xs_, mut xt, mut pos) = ([0.0; 3], [0.0; 3], [0.0; 3]);
            for i in 0..6 {
                let p = xs[f.n[i] as usize];
                for c in 0..3 {
                    xs_[c] += p[c] * d[i][0];
                    xt[c] += p[c] * d[i][1];
                    pos[c] += p[c] * n[i];
                }
            }
            let nv = Vec3::from_array(xs_).cross(Vec3::from_array(xt)) * *w;
            (n, nv, Vec3::from_array(pos))
        })
        .collect()
}

fn percentile_or0(v: &[f64], p: f64) -> f64 {
    if v.is_empty() {
        0.0
    } else {
        percentile(v, p)
    }
}

/// Everything `run_analysis` knows before it branches on the element form.
pub(crate) struct TetInput<'a> {
    pub mesh: &'a PolyMesh,
    pub unit: Unit,
    pub opts: &'a FemOptions,
    pub mat: &'a FemMaterial,
    pub case_defs: &'a [(String, Vec<Load>)],
    pub fix_sel: Option<Selector>,
    pub wall_ref: Option<f64>,
    pub mesh_vol: f64,
    pub size: Vec3,
    pub t0: f64,
}

/// Hard cap on tet nodes (block-sparse stiffness ~3 KB per node) and the largest automatic node budget.
const NODE_CAP: usize = 200_000;
const NODE_BUDGET_MAX: usize = 150_000;

/// Lattice spacing for tets: the explicit `voxel` option, else from thin-wall and budget rules.
fn auto_spacing(inp: &TetInput<'_>) -> f64 {
    let min_dim = inp.size.x.min(inp.size.y).min(inp.size.z);
    let h_bulk = min_dim / 5.0;
    let h_ideal = match inp.wall_ref {
        Some(w) => h_bulk.min(w / 2.5),
        None => h_bulk,
    };
    // About 16 TET10 nodes per lattice cube; node budget 0.8 * max_cells.
    let nodes_budget = (0.8 * inp.opts.max_cells.max(100) as f64).min(NODE_BUDGET_MAX as f64);
    let h_cap = (inp.mesh_vol * 16.0 / nodes_budget).cbrt();
    h_ideal.max(h_cap)
}

fn run_tet_once(inp: &TetInput<'_>, pre: Option<(TetMesh, f64)>) -> Result<Vec<FemSolution>> {
    let (mesh, opts, mat) = (inp.mesh, inp.opts, inp.mat);
    let s = inp.unit.meters_per_unit();
    let nthreads = crate::solver::default_threads();
    let user_h = opts.voxel;
    let mut h = match user_h {
        Some(v) => {
            if !(v.is_finite() && v > 0.0) {
                return Err(FemError::Input(format!("voxel (tet lattice spacing) must be > 0 (got {v})")));
            }
            v
        }
        None => auto_spacing(inp),
    };
    let node_cap = NODE_CAP;
    let node_budget = (0.8 * opts.max_cells.max(100) as f64).min(NODE_BUDGET_MAX as f64) as usize;
    let mut tm;
    let mut tries = 0;
    if let Some((m, h0)) = pre {
        // Adaptive pass: the (refined) mesh is given; keep its base spacing.
        h = h0;
        tm = m;
        tm.upgrade_tet10(&TriGrid::new(mesh, 2.0 * h));
        if tm.nodes.len() > node_cap {
            return Err(FemError::Input(format!("tet10 model has {} nodes (> {node_cap}); adaptive refinement stopped", tm.nodes.len())));
        }
    } else {
    loop {
        tm = tetmesh::generate(mesh, h).map_err(FemError::Mesh)?;
        tm.upgrade_tet10(&TriGrid::new(mesh, 2.0 * h));
        let n = tm.nodes.len();
        if n > node_cap {
            return Err(FemError::Input(format!(
                "tet10 model has {n} nodes (> {node_cap}); increase the lattice spacing (voxel option) or use elem voxel"
            )));
        }
        if user_h.is_none() && n as f64 > 1.5 * node_budget as f64 && tries < 4 {
            h *= ((n as f64 / node_budget as f64).cbrt()).clamp(1.1, 2.0);
            tries += 1;
            continue;
        }
        break;
    }
    }
    let grid = TriGrid::new(mesh, 2.0 * h);
    let tm = Arc::new(tm);
    let n_nodes = tm.nodes.len();
    let n_dofs = 3 * n_nodes;
    let mut warnings: Vec<String> = Vec::new();
    let vol_ratio = tm.stats.total_vol / inp.mesh_vol;
    if (vol_ratio - 1.0).abs() > 0.03 {
        warnings.push(format!("tet volume deviates {:+.1}% from the mesh; refine voxel (lattice spacing) for thin or sharp features", 100.0 * (vol_ratio - 1.0)));
    }
    let min_dim = inp.size.x.min(inp.size.y).min(inp.size.z);
    if min_dim / h < 2.5 {
        warnings.push(format!("only {:.1} lattice cells across the thinnest bbox dimension; results unreliable (pass voxel <= {})", min_dim / h, fmt_g(min_dim / 3.0)));
    }
    if let Some(w) = inp.wall_ref {
        if w / h < 1.2 {
            warnings.push(format!("thin walls (~{} thick) have only {:.1} lattice cells through them; stresses there are unreliable (pass a smaller voxel, or raise max_cells)", fmt_g(w), w / h));
        }
    }
    if tm.reverted_mid > 0 {
        warnings.push(format!("{} curved mid-edge nodes were kept straight to avoid inverted elements", tm.reverted_mid));
    }
    let (min_dih, _) = tm.quality();
    if min_dih < 5.0 {
        warnings.push(format!("worst tet dihedral angle is {min_dih:.1} deg; local accuracy may suffer"));
    }

    // Boundary faces and their mesh faces.
    let f6 = faces6(&tm);
    let xs: Vec<[f64; 3]> = tm.nodes.iter().map(|p| [p.x * s, p.y * s, p.z * s]).collect();
    let bface_mface: Vec<Option<u32>> = tm
        .bfaces
        .iter()
        .map(|f| {
            let (a, b, c) = (tm.nodes[f[0] as usize], tm.nodes[f[1] as usize], tm.nodes[f[2] as usize]);
            let n = (b - a).cross(c - a);
            let nl = n.len();
            if nl < 1e-300 {
                return None;
            }
            grid.closest((a + b + c) / 3.0, 1.0 * h, Some(n / nl)).map(|r| r.3 as u32)
        })
        .collect();
    let select_faces = |sel: &Selector| -> (Vec<usize>, usize) {
        let mf = sel.select(mesh);
        let set: HashSet<u32> = mf.iter().map(|&i| i as u32).collect();
        let tris = (0..tm.bfaces.len()).filter(|&i| bface_mface[i].is_some_and(|m| set.contains(&m))).collect();
        (tris, mf.len())
    };

    // Supports.
    let mut fixed_node = vec![false; n_nodes];
    let mut fix_faces = 0usize;
    let mut fix_tris: Vec<usize> = Vec::new();
    if let Some(sel) = &inp.fix_sel {
        let (tris, nm) = select_faces(sel);
        if tris.is_empty() {
            return Err(FemError::Model(no_faces_message("fix", &opts.fix, nm, h)));
        }
        fix_faces += nm;
        for &t in &tris {
            for &n in &f6[t].n {
                fixed_node[n as usize] = true;
            }
        }
        fix_tris = tris;
    }
    let mut axis_fixed = vec![[false; 3]; n_nodes];
    let mut radial_node = vec![false; n_nodes];
    let mut axis_tris = 0usize;
    for af in &opts.fix_axes {
        let sel = parse_selector(&af.sel).map_err(|e| FemError::Input(format!("fix_axes: {e}")))?;
        let (tris, nm) = select_faces(&sel);
        if tris.is_empty() {
            return Err(FemError::Model(no_faces_message("fix_axes", &af.sel, nm, h)));
        }
        axis_tris += tris.len();
        for &t in &tris {
            for &n in &f6[t].n {
                for (fx, on) in axis_fixed[n as usize].iter_mut().zip(af.axes.iter()) {
                    *fx |= *on;
                }
                if af.radial {
                    radial_node[n as usize] = true;
                }
            }
        }
    }
    let any_fix: Vec<bool> = (0..n_nodes).map(|n| fixed_node[n] || radial_node[n] || axis_fixed[n].iter().any(|&b| b)).collect();
    let n_fixed = any_fix.iter().filter(|&&f| f).count();
    let _ = fix_tris;

    // Rigid-body checks: every connected body must touch a support; the support set must not be collinear.
    {
        let mut parent: Vec<u32> = (0..tm.n_corner as u32).collect();
        fn find(p: &mut [u32], mut x: u32) -> u32 {
            while p[x as usize] != x {
                p[x as usize] = p[p[x as usize] as usize];
                x = p[x as usize];
            }
            x
        }
        for t in &tm.tets {
            let r0 = find(&mut parent, t[0]);
            for &c in &t[1..] {
                let rc = find(&mut parent, c);
                if rc != r0 {
                    parent[rc as usize] = r0;
                }
            }
        }
        let mut has_fix: HashMap<u32, bool> = HashMap::new();
        for (n, &fixed_n) in any_fix.iter().enumerate().take(tm.n_corner) {
            let r = find(&mut parent, n as u32);
            let e = has_fix.entry(r).or_insert(false);
            *e |= fixed_n;
        }
        let floating = has_fix.values().filter(|&&f| !f).count();
        if floating > 0 {
            return Err(FemError::Model(format!(
                "{floating} of {} tet bodies are not connected to the fixed faces (floating part or thin bridge below the lattice spacing; refine voxel or fix them)",
                has_fix.len()
            )));
        }
        let pts: Vec<Vec3> = (0..tm.n_corner).filter(|&n| any_fix[n]).map(|n| tm.nodes[n]).collect();
        if !crate::fixed_set_is_stable(&pts, h) {
            return Err(FemError::Model("fixed nodes are collinear; the part could rotate (fix a face, not an edge)".into()));
        }
    }
    let dir_tag = opts.fix.split(|c: char| !c.is_ascii_alphanumeric() && c != '_').any(|t| matches!(t, "top" | "bottom" | "left" | "right" | "front" | "back" | "side"));
    if dir_tag {
        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
        for n in (0..n_nodes).filter(|&n| fixed_node[n]) {
            let p = tm.nodes[n].to_array();
            for a in 0..3 {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
        }
        let sz = inp.size.to_array();
        if (0..3).all(|a| sz[a] > 0.0 && (hi[a] - lo[a]) / sz[a] > 0.4) {
            warnings.push(format!("the fix selection '{}' spans {:.0}% x {:.0}% x {:.0}% of the part: tags like bottom/top select every face by normal direction, not just the end face; use min_z/max_z or a coordinate selector (z<0.1) for an end support", opts.fix, 100.0 * (hi[0] - lo[0]) / sz[0], 100.0 * (hi[1] - lo[1]) / sz[1], 100.0 * (hi[2] - lo[2]) / sz[2]));
        }
    }

    // Stiffness.
    let d_mat = tet10::d_elastic(mat.e_gpa * 1e9, mat.poisson);
    let t_asm = crate::now_ms();
    let kmat = tet10::assemble(&xs, &tm.tet10, &d_mat, nthreads);
    let asm_ms = crate::now_ms() - t_asm;
    let radial: Vec<(u32, [f64; 3])> = (0..n_nodes)
        .filter(|&n| radial_node[n] && !fixed_node[n])
        .filter_map(|n| {
            let p = tm.nodes[n];
            let r = p.x.hypot(p.y);
            (r > 1e-9 * h.max(1.0)).then(|| (n as u32, [p.x / r, p.y / r, 0.0]))
        })
        .collect();
    // Penalty: 100 x the typical diagonal stiffness (E * h).
    let radial_k = 1e2 * mat.e_gpa * 1e9 * h * s;
    let op = TetOp { k: &kmat, radial, radial_k, threads: nthreads };
    let mut fixed_dof = vec![false; n_dofs];
    for n in 0..n_nodes {
        for a in 0..3 {
            if fixed_node[n] || axis_fixed[n][a] {
                fixed_dof[3 * n + a] = true;
            }
        }
    }
    if !op.radial.is_empty() {
        warnings.push("radial supports leave rotation about Z free: u_max may include an arbitrary rigid rotation; judge stresses and relative deflections".into());
    }
    let mut on_boundary = vec![false; n_nodes];
    for f in &f6 {
        for &n in &f.n {
            on_boundary[n as usize] = true;
        }
    }
    let base_warnings = warnings;
    let mut outs: Vec<FemSolution> = Vec::new();
    for (ci, (case_name, case_loads)) in inp.case_defs.iter().enumerate() {
        let t_case = if ci == 0 { inp.t0 } else { crate::now_ms() };
        let mut warnings = base_warnings.clone();
        // ---- loads
        let mut f = vec![0.0; n_dofs];
        let mut summaries: Vec<LoadSummary> = Vec::new();
        for load in case_loads {
            let mut fl = vec![0.0; n_dofs];
            let mut nfaces = 0usize;
            match load {
                Load::Force { sel, force } => {
                    let (tris, nm) = load_faces(sel, &select_faces, "load", h)?;
                    nfaces = nm;
                    let area: f64 = tris.iter().map(|&t| face_points(&xs, &f6[t]).iter().map(|p| p.1.len()).sum::<f64>()).sum();
                    for &t in &tris {
                        for (n, nv, _) in face_points(&xs, &f6[t]) {
                            let w = nv.len() / area;
                            for (i, &nd) in f6[t].n.iter().enumerate() {
                                for c in 0..3 {
                                    fl[3 * nd as usize + c] += force[c] * w * n[i];
                                }
                            }
                        }
                    }
                    // The line of action must pass through the CAD area centroid of the selection.
                    if let Some(cc) = crate::loads::cad_area_centroid(mesh, s, sel) {
                        let ft = Vec3::new(force[0], force[1], force[2]);
                        let pos: Vec<Vec3> = xs.iter().map(|&x| Vec3::from_array(x)).collect();
                        let zero = Vec3::new(0.0, 0.0, 0.0);
                        if let Some(dev) = crate::loads::restore_resultant(&pos, &mut fl, (zero, zero), (ft, cc.cross(ft)), ft.len()) {
                            if dev > 0.02 {
                                warnings.push(format!("force '{sel}': the mesh face centroid was {:.1}% (of the lever arm) off the CAD face centroid; line of action restored", 100.0 * dev));
                            }
                        }
                    }
                }
                Load::Pressure { sel, mpa } => {
                    let (tris, nm) = load_faces(sel, &select_faces, "load", h)?;
                    nfaces = nm;
                    let p = mpa * 1e6;
                    for &t in &tris {
                        for (n, nv, _) in face_points(&xs, &f6[t]) {
                            for (i, &nd) in f6[t].n.iter().enumerate() {
                                // Pressure pushes into the part: against the outward normal.
                                fl[3 * nd as usize] -= p * nv.x * n[i];
                                fl[3 * nd as usize + 1] -= p * nv.y * n[i];
                                fl[3 * nd as usize + 2] -= p * nv.z * n[i];
                            }
                        }
                    }
                    // Boundary facets next to sharp edges can be matched to the neighbouring CAD face and drop
                    // out of the selection (the lost share grows with h / wall thickness). Restore the exact
                    // force and moment resultant of the selected CAD faces (see loads::restore_resultant).
                    if let Some((cf, cm, scale)) = crate::loads::cad_pressure_resultant(mesh, s, sel, p) {
                        let pos: Vec<Vec3> = xs.iter().map(|&x| Vec3::from_array(x)).collect();
                        let zero = Vec3::new(0.0, 0.0, 0.0);
                        if let Some(dev) = crate::loads::restore_resultant(&pos, &mut fl, (zero, zero), (cf, cm), scale) {
                            if dev > 0.02 {
                                warnings.push(format!("pressure '{sel}': the mesh facets missed {:.1}% of the CAD resultant (edge facets matched to a neighbouring face); resultant restored", 100.0 * dev));
                            }
                        }
                    }
                }
                Load::Torque { sel, t_nm, at } => {
                    let (tris, nm) = load_faces(sel, &select_faces, "torque", h)?;
                    nfaces = nm;
                    let t = Vec3::new(t_nm[0], t_nm[1], t_nm[2]);
                    let t_hat = t.normalized();
                    let centre = match at {
                        Some(a) => Vec3::new(a[0], a[1], a[2]) * s,
                        None => {
                            let (mut c, mut w) = (Vec3::new(0.0, 0.0, 0.0), 0.0);
                            for &ti in &tris {
                                for (_, nv, pos) in face_points(&xs, &f6[ti]) {
                                    c += pos * nv.len();
                                    w += nv.len();
                                }
                            }
                            c / w
                        }
                    };
                    let mut sden = 0.0;
                    for &ti in &tris {
                        for (_, nv, pos) in face_points(&xs, &f6[ti]) {
                            let r = pos - centre;
                            let rp = r - t_hat * r.dot(t_hat);
                            sden += nv.len() * rp.len_sq();
                        }
                    }
                    if sden < 1e-24 {
                        return Err(FemError::Model("torque selector lies on the torque axis; no lever arm".into()));
                    }
                    let tmag = t.len();
                    for &ti in &tris {
                        for (n, nv, pos) in face_points(&xs, &f6[ti]) {
                            let r = pos - centre;
                            let rp = r - t_hat * r.dot(t_hat);
                            let tau = t_hat.cross(rp) * (tmag * nv.len() / sden);
                            for (i, &nd) in f6[ti].n.iter().enumerate() {
                                fl[3 * nd as usize] += tau.x * n[i];
                                fl[3 * nd as usize + 1] += tau.y * n[i];
                                fl[3 * nd as usize + 2] += tau.z * n[i];
                            }
                        }
                    }
                }
                Load::Thermal { .. } => {
                    if !(mat.alpha.is_finite() && mat.alpha > 0.0) {
                        return Err(FemError::Input("thermal load needs a thermal expansion coefficient alpha > 0 (set alpha for custom materials)".into()));
                    }
                    let coef = mat.e_gpa * 1e9 * mat.alpha / (1.0 - 2.0 * mat.poisson);
                    let tf = crate::loads::thermal_field(std::slice::from_ref(load)).expect("thermal load");
                    for el in &tm.tet10 {
                        let xe: [[f64; 3]; 10] = std::array::from_fn(|i| xs[el[i] as usize]);
                        for l in tet10::gauss4() {
                            let (gn, det) = tet10::grad_n(&xe, l);
                            let n = tet10::shape(l);
                            let mut p = [0.0; 3];
                            for i in 0..10 {
                                for c in 0..3 {
                                    p[c] += n[i] * xe[i][c] / s;
                                }
                            }
                            let w = coef * tf.at(p) * det / 24.0;
                            for i in 0..10 {
                                for c in 0..3 {
                                    fl[3 * el[i] as usize + c] += w * gn[i][c];
                                }
                            }
                        }
                    }
                }
                Load::Gravity { g } => {
                    if !(mat.density.is_finite() && mat.density > 0.0) {
                        return Err(FemError::Input("gravity needs a material density > 0 (set density for custom materials)".into()));
                    }
                    // Weight follows the CAD volume, not the (slightly smaller) tet-mesh volume.
                    let mut v_tet = 0.0;
                    for el in &tm.tet10 {
                        let xe: [[f64; 3]; 10] = std::array::from_fn(|i| xs[el[i] as usize]);
                        for l in tet10::gauss4() {
                            v_tet += tet10::grad_n(&xe, l).1 / 24.0;
                        }
                    }
                    let v_cad = mesh.signed_volume().abs() * s * s * s;
                    let vscale = if v_tet > 0.0 && v_cad.is_finite() && v_cad > 0.0 { v_cad / v_tet } else { 1.0 };
                    if (vscale - 1.0).abs() > 0.02 {
                        warnings.push(format!("gravity: the tet mesh volume is {:+.1}% off the CAD volume; self-weight scaled to the CAD mass", 100.0 * (1.0 / vscale - 1.0)));
                    }
                    for el in &tm.tet10 {
                        let xe: [[f64; 3]; 10] = std::array::from_fn(|i| xs[el[i] as usize]);
                        for l in tet10::gauss4() {
                            let (_, det) = tet10::grad_n(&xe, l);
                            let n = tet10::shape(l);
                            let w = vscale * mat.density * det / 24.0;
                            for i in 0..10 {
                                for c in 0..3 {
                                    fl[3 * el[i] as usize + c] += w * n[i] * g[c];
                                }
                            }
                        }
                    }
                }
            }
            // Load that would land on a clamped node goes straight into the support.
            // (thermal loads keep their clamped-node part: it is a real reaction contribution)
            for n in 0..n_nodes {
                if fixed_node[n] && !matches!(load, Load::Thermal { .. }) {
                    fl[3 * n] = 0.0;
                    fl[3 * n + 1] = 0.0;
                    fl[3 * n + 2] = 0.0;
                }
            }
            let (mut force, mut moment) = ([0.0; 3], Vec3::new(0.0, 0.0, 0.0));
            for n in 0..n_nodes {
                let fv = Vec3::new(fl[3 * n], fl[3 * n + 1], fl[3 * n + 2]);
                if fv.len_sq() == 0.0 {
                    continue;
                }
                force[0] += fv.x;
                force[1] += fv.y;
                force[2] += fv.z;
                moment += Vec3::from_array(xs[n]).cross(fv);
            }
            summaries.push(LoadSummary {
                kind: load.kind().to_string(),
                selector: load.selector().map(str::to_string),
                faces: nfaces,
                force_n: force,
                moment_nm: moment.to_array(),
            });
            for (a, b) in f.iter_mut().zip(&fl) {
                *a += b;
            }
        }
        let (mut force_n, mut moment, mut abs_sum, mut n_loaded) = ([0.0; 3], Vec3::new(0.0, 0.0, 0.0), 0.0, 0usize);
        for n in 0..n_nodes {
            let fv = Vec3::new(f[3 * n], f[3 * n + 1], f[3 * n + 2]);
            let mag = fv.len();
            if mag == 0.0 {
                continue;
            }
            n_loaded += 1;
            abs_sum += mag;
            force_n[0] += fv.x;
            force_n[1] += fv.y;
            force_n[2] += fv.z;
            moment += Vec3::from_array(xs[n]).cross(fv);
        }
        if abs_sum == 0.0 {
            return Err(FemError::Model("the loads vanish: every loaded node is clamped".into()));
        }
        if !op.radial.is_empty() {
            let mz = moment.z;
            if mz.abs() > 1e-4 * abs_sum * inp.size.x.max(inp.size.y).max(inp.size.z) * s + 1e-9 {
                warnings.push(format!("net moment about Z is {} N*m but radial supports let the part rotate freely about Z: no equilibrium, the solve will not converge. Balance the torque (e.g. an equal and opposite torque) or pin the rotation with a point support", fmt_g(mz)));
            }
        }
        // ---- solve
        let mut u = vec![0.0; n_dofs];
        let cg = tet10::solve_pcg(&op, &f, &fixed_dof, opts.tol, opts.max_iter, &mut u);
        if !cg.converged {
            warnings.push(format!("CG stopped after {} iterations at residual {:.1e}; results approximate", cg.iterations, cg.rel_residual));
        }
        // ---- reactions
        let mut ku = vec![0.0; n_dofs];
        op.apply_elastic(&u, &mut ku);
        let mut reaction = [0.0f64; 3];
        for n in 0..n_nodes {
            for c in 0..3 {
                if fixed_dof[3 * n + c] {
                    // Reaction = (K u - f) on the constrained DOFs (a load acting on a partly fixed node goes in).
                    reaction[c] += ku[3 * n + c] - f[3 * n + c];
                }
            }
        }
        for (r, p) in reaction.iter_mut().zip(op.radial_reaction(&u)) {
            *r -= p;
        }
        let eq_err = ((reaction[0] + force_n[0]).powi(2) + (reaction[1] + force_n[1]).powi(2) + (reaction[2] + force_n[2]).powi(2)).sqrt() / abs_sum;

        // ---- stress
        let mut rec = tet10::recover(&xs, &tm.tet10, &u, &d_mat, nthreads);
        if let Some(tf) = crate::loads::thermal_field(case_loads) {
            // sigma = D (eps - alpha dT I): remove the free-expansion stress E alpha dT / (1 - 2 nu)
            let k = mat.e_gpa * 1e9 * mat.alpha / (1.0 - 2.0 * mat.poisson);
            for (sv, x) in rec.node.iter_mut().zip(&xs) {
                let th = k * tf.at([x[0] / s, x[1] / s, x[2] / s]);
                sv.iter_mut().take(3).for_each(|v| *v -= th);
            }
            for (sv, el) in rec.elem.iter_mut().zip(&tm.tet10) {
                let mut p = [0.0; 3];
                for &nd in el.iter().take(4) {
                    for c in 0..3 {
                        p[c] += 0.25 * xs[nd as usize][c] / s;
                    }
                }
                let th = k * tf.at(p);
                sv.iter_mut().take(3).for_each(|v| *v -= th);
            }
        }
        let vm_el: Vec<f64> = rec.elem.iter().map(von_mises).collect();
        let node_vm: Vec<f64> = rec.node.iter().map(von_mises).collect();
        // Per-element surface values: the worst boundary node of the element (interior: the centre value).
        let mut vm_surf = vm_el.clone();
        let mut stress_surf = rec.elem.clone();
        for (ei, el) in tm.tet10.iter().enumerate() {
            let mut best: Option<(f64, usize)> = None;
            for &n in el {
                if on_boundary[n as usize] && best.is_none_or(|b| node_vm[n as usize] > b.0) {
                    best = Some((node_vm[n as usize], n as usize));
                }
            }
            if let Some((v, n)) = best {
                vm_surf[ei] = v;
                stress_surf[ei] = rec.node[n];
            }
        }
        let bn: Vec<usize> = (0..n_nodes).filter(|&n| on_boundary[n]).collect();
        let vs: Vec<f64> = bn.iter().map(|&n| node_vm[n]).collect();
        let argmax = |a: &[f64]| a.iter().enumerate().fold((0usize, 0.0f64), |acc, (i, &x)| if x > acc.1 { (i, x) } else { acc });
        let (i1, vmax_cell) = argmax(&vm_el);
        let (i2, vmax) = argmax(&vs);
        let (p99_cell, p99_surf) = (percentile_or0(&vm_el, 0.99), percentile_or0(&vs, 0.99));
        let p99 = p99_cell.max(p99_surf);
        let yield_pa = mat.yield_mpa * 1e6;
        let sf = if p99 > 0.0 { yield_pa / p99 } else { f64::INFINITY };
        let centroid = |ei: usize| -> [f64; 3] {
            let c = &tm.tets[ei];
            let p = (tm.nodes[c[0] as usize] + tm.nodes[c[1] as usize] + tm.nodes[c[2] as usize] + tm.nodes[c[3] as usize]) / 4.0;
            p.to_array()
        };
        let vm_max_at = centroid(i1);
        let vm_surf_max_at = if bn.is_empty() { [0.0; 3] } else { tm.nodes[bn[i2]].to_array() };
        let (mut umax, mut umax_node) = (0.0f64, 0usize);
        for n in 0..n_nodes {
            let m = (u[3 * n].powi(2) + u[3 * n + 1].powi(2) + u[3 * n + 2].powi(2)).sqrt();
            if m > umax {
                umax = m;
                umax_node = n;
            }
        }
        if vmax > 1.5 * p99 && p99 > 0.0 {
            warnings.push(format!("surface peak {} MPa is {:.1}x p99: likely a stress singularity (sharp re-entrant corner, clamp edge, load edge); judge by p99 or add a fillet", fmt_g(vmax / 1e6), vmax / p99));
        }
        if vmax > yield_pa && sf >= 1.0 {
            warnings.push("local peak exceeds yield (p99 does not): check that spot".into());
        }
        if sf < 1.0 {
            warnings.push(format!("p99 von Mises exceeds yield (SF={:.2}): part yields", sf));
        }
        let max_dim = inp.size.x.max(inp.size.y).max(inp.size.z);
        if umax > 0.01 * max_dim * s {
            warnings.push("displacement > 1% of the largest dimension: rotations matter, linear result is approximate".into());
        }
        let mut fix_label: Vec<String> = Vec::new();
        if !opts.fix.trim().is_empty() {
            fix_label.push(opts.fix.clone());
        }
        fix_label.extend(opts.fix_axes.iter().map(AxisFix::label));
        let report = FemReport {
            case: case_name.clone(),
            part: None,
            material: mat.id.clone(),
            e_gpa: mat.e_gpa,
            poisson: mat.poisson,
            yield_mpa: mat.yield_mpa,
            unit: inp.unit.symbol().to_string(),
            elem: "tet10".into(),
            h,
            cells: tm.tets.len(),
            nodes: n_nodes,
            dofs: n_dofs,
            voxel_volume_ratio: vol_ratio,
            mass_kg: inp.mesh_vol * s * s * s * mat.density,
            fix: fix_label.join(" + "),
            fix_faces: fix_faces + axis_tris,
            fixed_nodes: n_fixed,
            loaded_nodes: n_loaded,
            loads: summaries,
            force_n,
            moment_nm: moment.to_array(),
            reaction_n: reaction,
            equilibrium_error: eq_err,
            umax_mm: umax * 1e3,
            umax_at: tm.nodes[umax_node].to_array(),
            vm_p50_mpa: percentile_or0(&vm_el, 0.5) / 1e6,
            vm_p99_mpa: p99_cell / 1e6,
            vm_max_mpa: vmax_cell / 1e6,
            vm_max_at,
            vm_surf_p99_mpa: p99_surf / 1e6,
            vm_surf_max_mpa: vmax / 1e6,
            vm_surf_max_at,
            vm_headline_mpa: p99 / 1e6,
            parts: Vec::new(),
            safety_factor: sf,
            iterations: cg.iterations,
            precond: "bjacobi".into(),
            rel_residual: cg.rel_residual,
            converged: cg.converged,
            solve_ms: crate::now_ms() - t_case,
            warnings,
            convergence: None,
            design: None,
        };
        let _ = asm_ms;
        let elem_err = if opts.adapt > 0 { zz_indicator(&xs, &tm.tet10, &u, &d_mat, &rec.node) } else { Vec::new() };
        let tet = build_index(&tm, on_boundary.clone(), rec.node.clone(), node_vm, elem_err);
        outs.push(FemSolution {
            grid: empty_grid(h),
            unit: inp.unit,
            cell_elem: Vec::new(),
            elem_cell: Vec::new(),
            node_map: Vec::new(),
            node_grid: Vec::new(),
            disp: u,
            stress: rec.elem,
            vm: vm_el,
            stress_surf,
            vm_surf,
            tet: Some(tet),
            report,
        });
    }
    Ok(outs)
}

/// Zienkiewicz-Zhu indicator: per element, the squared difference between the element's own stress field and the
/// continuous node-averaged one, integrated (10-node nodal quadrature) over the element volume.
fn zz_indicator(xs: &[[f64; 3]], el: &[[u32; 10]], u: &[f64], d: &[[f64; 6]; 6], node: &[[f64; 6]]) -> Vec<f64> {
    let mut pts: Vec<[f64; 4]> = Vec::with_capacity(10);
    for i in 0..4 {
        let mut l = [0.0; 4];
        l[i] = 1.0;
        pts.push(l);
    }
    for e in TET_EDGES {
        let mut l = [0.0; 4];
        l[e[0]] = 0.5;
        l[e[1]] = 0.5;
        pts.push(l);
    }
    el.iter()
        .map(|e| {
            let xe: [[f64; 3]; 10] = std::array::from_fn(|i| xs[e[i] as usize]);
            let mut ue = [0.0; 30];
            for (i, &nd) in e.iter().enumerate() {
                ue[3 * i..3 * i + 3].copy_from_slice(&u[3 * nd as usize..3 * nd as usize + 3]);
            }
            let vol = ((Vec3::from_array(xe[1]) - Vec3::from_array(xe[0])).cross(Vec3::from_array(xe[2]) - Vec3::from_array(xe[0])).dot(Vec3::from_array(xe[3]) - Vec3::from_array(xe[0])) / 6.0).abs();
            let mut acc = 0.0;
            for (i, l) in pts.iter().enumerate() {
                let sh = tet10::stress_at(&xe, &ue, d, *l);
                let sn = &node[e[i] as usize];
                let df: [f64; 6] = std::array::from_fn(|c| sh[c] - sn[c]);
                acc += df[0] * df[0] + df[1] * df[1] + df[2] * df[2] + 2.0 * (df[3] * df[3] + df[4] * df[4] + df[5] * df[5]);
            }
            let _ = vol;
            acc / 10.0
        })
        .collect()
}

/// An element is marked when its stress-jump density exceeds this fraction of the p99 von Mises stress.
const ADAPT_FRAC: f64 = 0.1;
/// Elements with a longest edge below h / ADAPT_DEPTH are never refined further.
const ADAPT_DEPTH: f64 = 4.0;
/// Stop when the surface peak stress moves by less than this between two cycles.
const ADAPT_TOL: f64 = 0.02;

pub(crate) fn run_tet(inp: &TetInput<'_>) -> Result<Vec<FemSolution>> {
    let mut sols = run_tet_once(inp, None)?;
    let max_cycles = inp.opts.adapt;
    if max_cycles == 0 {
        return Ok(sols);
    }
    let peak = |s: &[FemSolution]| s.iter().map(|x| x.report.vm_surf_max_mpa).fold(0.0f64, f64::max);
    let size = |s: &[FemSolution]| s.first().map_or((0, 0), |x| (x.report.cells, x.report.nodes));
    let (cells0, nodes0) = size(&sols);
    let mut history = vec![peak(&sols)];
    let mut note = String::new();
    for cycle in 1..=max_cycles {
        let Some(tet) = sols[0].tet.as_ref() else { break };
        let tm = Arc::clone(&tet.mesh);
        let mut eta2 = vec![0.0; tm.tets.len()];
        for sol in &sols {
            if let Some(t) = &sol.tet {
                for (a, b) in eta2.iter_mut().zip(&t.elem_err) {
                    *a += b;
                }
            }
        }
        // Mark the elements whose stress-jump density exceeds a fraction of the typical (p99) stress, unless they
        // are already smaller than h / ADAPT_DEPTH (stress singularities never converge, so they must not eat
        // the whole refinement budget).
        let sref = sols.iter().map(|x| x.report.vm_p99_mpa * 1e6).fold(0.0f64, f64::max).max(1.0);
        let frac = ADAPT_FRAC;
        let depth = ADAPT_DEPTH;
        let min_edge = tm.h / depth;
        let marked: Vec<bool> = (0..tm.tets.len())
            .map(|i| {
                let t = tm.tets[i];
                let mut lmax = 0.0f64;
                for e in TET_EDGES {
                    lmax = lmax.max((tm.nodes[t[e[0]] as usize] - tm.nodes[t[e[1]] as usize]).len());
                }
                eta2[i].sqrt() > frac * sref && lmax > min_edge
            })
            .collect();
        let grid = TriGrid::new(inp.mesh, 2.0 * tm.h);
        let (m2, st) = tetrefine::refine(&tm, &marked, &grid).map_err(FemError::Mesh)?;
        if st.tets_after == st.tets_before {
            break;
        }
        // Bisection has no dihedral-angle bound in 3D (thin plates with one cell through the thickness are the
        // bad case): refuse a cycle that would leave slivers, and keep the previous solution.
        let (dih_old, dih_new) = (tm.quality().0, m2.quality().0);
        if dih_new < 8.0f64.min(0.5 * dih_old) {
            note = format!("; cycle {cycle} refused: refinement would drop the minimum dihedral angle from {dih_old:.1} to {dih_new:.1} deg");
            break;
        }
        match run_tet_once(inp, Some((m2, tm.h))) {
            Ok(next) => {
                let (p0, p1) = (*history.last().unwrap_or(&0.0), peak(&next));
                history.push(p1);
                sols = next;
                if p0 > 0.0 && (p1 - p0).abs() < ADAPT_TOL * p0 && cycle >= 2 {
                    break;
                }
            }
            Err(e) => {
                note = format!("; stopped at cycle {cycle}: {e}");
                break;
            }
        }
    }
    let (cells1, nodes1) = size(&sols);
    let min_dih = sols[0].tet.as_ref().map_or(0.0, |t| t.mesh.quality().0);
    let hist: Vec<String> = history.iter().map(|v| format!("{v:.1}")).collect();
    let msg = format!(
        "adaptive refinement: {} cycle(s), {cells0} -> {cells1} tets, {nodes0} -> {nodes1} nodes, surface peak [MPa] {}, min dihedral {min_dih:.1} deg{note}",
        history.len() - 1,
        hist.join(" -> ")
    );
    for s in &mut sols {
        s.report.warnings.push(msg.clone());
    }
    Ok(sols)
}

fn load_faces(
    sel: &str,
    select_faces: &impl Fn(&Selector) -> (Vec<usize>, usize),
    what: &str,
    h: f64,
) -> Result<(Vec<usize>, usize)> {
    let parsed = parse_selector(sel).map_err(|e| FemError::Input(format!("{what}: {e}")))?;
    let (tris, nm) = select_faces(&parsed);
    if tris.is_empty() {
        return Err(FemError::Model(no_faces_message(what, sel, nm, h)));
    }
    Ok((tris, nm))
}
