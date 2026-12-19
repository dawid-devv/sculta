//! Matrix-free, Jacobi-preconditioned conjugate gradients over identical hex elements.
//!
//! No global matrix is assembled: every element shares one 24×24 stiffness, so the
//! operator is a gather → small dense multiply → scatter loop. Pure Rust, zero dependencies,
//! WASM-friendly.
//!
//! Large models use a two-stage multithreaded matvec built on `std::thread::scope`: stage 1 computes
//! every element's 24 nodal forces (embarrassingly parallel, safe chunks); stage 2 gathers them per
//! node through a node → (element, corner) table, each thread owning a disjoint range of nodes. The
//! summation order per node is fixed, so the result is bit-identical for any thread count ≥ 2
//! (and within ~1e-15 relative of the serial scatter loop, which sums in element order). The serial
//! path is used on `wasm32`, for one thread, and for small models where spawning costs more than it saves.

use std::cell::RefCell;

use crate::multigrid::Multigrid;

/// Number of worker threads: `SCULTA_FEM_THREADS` if set, else the available parallelism (1 on wasm32).
pub fn default_threads() -> usize {
    #[cfg(target_arch = "wasm32")]
    {
        1
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        if let Some(n) = std::env::var("SCULTA_FEM_THREADS").ok().and_then(|v| v.trim().parse::<usize>().ok()) {
            return n.max(1);
        }
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)
    }
}

/// Models below this many elements stay single-threaded (thread spawn per matvec would dominate).
pub const PARALLEL_MIN_ELEMS: usize = 20_000;

/// Per-element material data of an assembly: a few unit 24×24 stiffness sets (one per distinct Poisson ratio)
/// plus, for every element, its set index and its `E · h` scale (SI).
#[derive(Debug, Clone)]
pub struct ElemMaterials {
    pub kes: Vec<Vec<f64>>,
    pub set: Vec<u8>,
    pub scale: Vec<f64>,
}

#[inline]
fn pick<'b>(mats: Option<&'b ElemMaterials>, ke: &'b [f64], scale: f64, e: usize) -> (&'b [f64], f64) {
    match mats {
        None => (ke, scale),
        Some(m) => (&m.kes[m.set[e] as usize], m.scale[e]),
    }
}

/// Linear operator `K = scale · Σ_e Pₑᵀ Kₑ Pₑ` with Dirichlet DOFs masked out.
pub struct HexOperator<'a> {
    /// Unit 24×24 element stiffness (row-major).
    pub ke: &'a [f64],
    /// Compact node ids (0..n_nodes) of each element's 8 corners.
    pub elems: &'a [[u32; 8]],
    /// `E · h` in SI units.
    pub scale: f64,
    /// Number of DOFs (`3 · n_nodes`).
    pub n_dofs: usize,
    threads: usize,
    /// CSR node → `element * 8 + corner` table (built only for the parallel path).
    node_start: Vec<u32>,
    node_items: Vec<u32>,
    /// Per-element nodal forces of stage 1.
    scratch: RefCell<Vec<[f64; 24]>>,
    /// Penalty-enforced directional constraints `u_n · d = 0` at `(node, d)` with stiffness `radial_k`
    /// (used for radial bearing seats about the Z axis).
    radial: Vec<(u32, [f64; 3])>,
    radial_k: f64,
    /// Per-element stiffness sets and scales (assemblies); `None` = every element uses `ke` and `scale`.
    mats: Option<ElemMaterials>,
}

impl<'a> HexOperator<'a> {
    /// Single-threaded operator.
    pub fn new(ke: &'a [f64], elems: &'a [[u32; 8]], scale: f64, n_dofs: usize) -> Self {
        HexOperator {
            ke,
            elems,
            scale,
            n_dofs,
            threads: 1,
            node_start: Vec::new(),
            node_items: Vec::new(),
            scratch: RefCell::new(Vec::new()),
            radial: Vec::new(),
            radial_k: 0.0,
            mats: None,
        }
    }

    /// Give every element its own stiffness set and `E · h` scale (bonded multi-material assemblies).
    pub fn with_materials(mut self, m: ElemMaterials) -> Self {
        assert_eq!(m.set.len(), self.elems.len());
        assert_eq!(m.scale.len(), self.elems.len());
        self.mats = Some(m);
        self
    }

    /// Unit stiffness (24×24) and `E · h` scale of element `e`.
    #[inline]
    pub fn elem_ke(&self, e: usize) -> (&[f64], f64) {
        pick(self.mats.as_ref(), self.ke, self.scale, e)
    }

    /// The distinct unit stiffness sets (one entry = the uniform `ke` when there are no per-element materials).
    pub fn ke_sets(&self) -> Vec<&[f64]> {
        match &self.mats {
            None => vec![self.ke],
            Some(m) => m.kes.iter().map(|k| k.as_slice()).collect(),
        }
    }

    /// Set index of element `e` into [`ke_sets`](Self::ke_sets).
    #[inline]
    pub fn elem_set(&self, e: usize) -> usize {
        self.mats.as_ref().map_or(0, |m| m.set[e] as usize)
    }

    /// Enforce `u_n · d = 0` for each `(node, unit direction d)` by a penalty of stiffness `k`.
    pub fn with_radial_constraints(mut self, constraints: Vec<(u32, [f64; 3])>, k: f64) -> Self {
        self.radial = constraints;
        self.radial_k = k;
        self
    }

    /// The directional (radial) constraints and their penalty stiffness.
    pub fn radial_constraints(&self) -> (&[(u32, [f64; 3])], f64) {
        (&self.radial, self.radial_k)
    }

    /// True if any directional (radial) constraint is present.
    pub fn has_radial_constraints(&self) -> bool {
        !self.radial.is_empty()
    }

    /// Penalty reaction force `k (u·d) d` per constrained node, summed (N).
    pub fn radial_reaction(&self, x: &[f64]) -> [f64; 3] {
        let mut r = [0.0; 3];
        for &(n, d) in &self.radial {
            let b = 3 * n as usize;
            let dot = d[0] * x[b] + d[1] * x[b + 1] + d[2] * x[b + 2];
            for c in 0..3 {
                r[c] += self.radial_k * dot * d[c];
            }
        }
        r
    }

    /// Use up to `threads` workers when the model has at least `min_elems` elements.
    pub fn with_threads(mut self, threads: usize, min_elems: usize) -> Self {
        if threads > 1 && self.elems.len() >= min_elems.max(1) {
            self.threads = threads;
            let n_nodes = self.n_dofs / 3;
            let mut start = vec![0u32; n_nodes + 1];
            for el in self.elems {
                for &n in el {
                    start[n as usize + 1] += 1;
                }
            }
            for i in 0..n_nodes {
                start[i + 1] += start[i];
            }
            let mut fill = start.clone();
            let mut items = vec![0u32; self.elems.len() * 8];
            for (e, el) in self.elems.iter().enumerate() {
                for (c, &n) in el.iter().enumerate() {
                    items[fill[n as usize] as usize] = (e * 8 + c) as u32;
                    fill[n as usize] += 1;
                }
            }
            self.node_start = start;
            self.node_items = items;
        }
        self
    }

    /// Worker threads used by [`apply`](Self::apply) (1 = serial path).
    pub fn threads(&self) -> usize {
        self.threads
    }

    /// `y = K · x` without any Dirichlet masking (elements plus penalty constraints).
    pub fn apply(&self, x: &[f64], y: &mut [f64]) {
        self.apply_elastic(x, y);
        for &(n, d) in &self.radial {
            let b = 3 * n as usize;
            let dot = self.radial_k * (d[0] * x[b] + d[1] * x[b + 1] + d[2] * x[b + 2]);
            for c in 0..3 {
                y[b + c] += dot * d[c];
            }
        }
    }

    /// Element contribution only (no penalty terms): the physical internal force `K_e u`.
    pub fn apply_elastic(&self, x: &[f64], y: &mut [f64]) {
        if self.threads > 1 {
            self.apply_parallel(x, y);
        } else {
            self.apply_serial(x, y);
        }
    }

    fn apply_parallel(&self, x: &[f64], y: &mut [f64]) {
        let nt = self.threads;
        let ne = self.elems.len();
        let mut scratch = self.scratch.borrow_mut();
        scratch.resize(ne, [0.0; 24]);
        let chunk = ne.div_ceil(nt);
        let (ke0, scale0, mats) = (self.ke, self.scale, self.mats.as_ref());
        std::thread::scope(|sc| {
            for (ci, (out, els)) in scratch.chunks_mut(chunk).zip(self.elems.chunks(chunk)).enumerate() {
                sc.spawn(move || {
                    let mut ue = [0.0f64; 24];
                    for (li, (q, el)) in out.iter_mut().zip(els).enumerate() {
                        let (ke, scale) = pick(mats, ke0, scale0, ci * chunk + li);
                        for (n, &node) in el.iter().enumerate() {
                            let b = 3 * node as usize;
                            ue[3 * n..3 * n + 3].copy_from_slice(&x[b..b + 3]);
                        }
                        for (r, qv) in q.iter_mut().enumerate() {
                            let row = &ke[r * 24..(r + 1) * 24];
                            let mut sum = 0.0;
                            for (kv, uv) in row.iter().zip(ue.iter()) {
                                sum += kv * uv;
                            }
                            *qv = scale * sum;
                        }
                    }
                });
            }
        });
        let n_nodes = self.n_dofs / 3;
        let nchunk = n_nodes.div_ceil(nt);
        let (start, items, q) = (&self.node_start, &self.node_items, &*scratch);
        std::thread::scope(|sc| {
            for (ci, ys) in y.chunks_mut(3 * nchunk).enumerate() {
                sc.spawn(move || {
                    let first = ci * nchunk;
                    for (ln, yn) in ys.chunks_exact_mut(3).enumerate() {
                        let n = first + ln;
                        let (mut a, mut b, mut c) = (0.0, 0.0, 0.0);
                        for &it in &items[start[n] as usize..start[n + 1] as usize] {
                            let (e, corner) = ((it / 8) as usize, (it % 8) as usize);
                            let v = &q[e][3 * corner..3 * corner + 3];
                            a += v[0];
                            b += v[1];
                            c += v[2];
                        }
                        yn[0] = a;
                        yn[1] = b;
                        yn[2] = c;
                    }
                });
            }
        });
    }

    fn apply_serial(&self, x: &[f64], y: &mut [f64]) {
        y.iter_mut().for_each(|v| *v = 0.0);
        let mut ue = [0.0f64; 24];
        for (e, el) in self.elems.iter().enumerate() {
            let (ke, scale) = self.elem_ke(e);
            for (n, &node) in el.iter().enumerate() {
                let b = 3 * node as usize;
                ue[3 * n] = x[b];
                ue[3 * n + 1] = x[b + 1];
                ue[3 * n + 2] = x[b + 2];
            }
            for (n, &node) in el.iter().enumerate() {
                let b = 3 * node as usize;
                for c in 0..3 {
                    let row = &ke[(3 * n + c) * 24..(3 * n + c + 1) * 24];
                    let mut s = 0.0;
                    for (kv, uv) in row.iter().zip(ue.iter()) {
                        s += kv * uv;
                    }
                    y[b + c] += scale * s;
                }
            }
        }
    }

    /// Assembled diagonal of `K`.
    pub fn diagonal(&self) -> Vec<f64> {
        let mut d = vec![0.0; self.n_dofs];
        for (e, el) in self.elems.iter().enumerate() {
            let (ke, scale) = self.elem_ke(e);
            for (n, &node) in el.iter().enumerate() {
                for c in 0..3 {
                    let l = 3 * n + c;
                    d[3 * node as usize + c] += scale * ke[l * 24 + l];
                }
            }
        }
        for &(n, dir) in &self.radial {
            for c in 0..3 {
                d[3 * n as usize + c] += self.radial_k * dir[c] * dir[c];
            }
        }
        d
    }
}

#[derive(Debug, Clone)]
pub struct CgResult {
    pub iterations: usize,
    /// Final `‖r‖ / ‖f‖`.
    pub rel_residual: f64,
    pub converged: bool,
    /// Multigrid was dropped for Jacobi after a poor start (thin or weakly connected geometry).
    pub mg_dropped: bool,
}

/// Solve `K u = f` on the free DOFs (`fixed[d] == true` ⇒ `u[d] = 0`).
/// Multigrid is abandoned for Jacobi if the residual is still above `MG_CHECK_REL` after `MG_CHECK_IT`
/// iterations (healthy hierarchies are far below by then: gear 254 it total, others 30-90).
pub const MG_CHECK_IT: usize = 100;
pub const MG_CHECK_REL: f64 = 1e-2;

pub fn solve_pcg(
    op: &HexOperator<'_>,
    f: &[f64],
    fixed: &[bool],
    tol: f64,
    max_iter: usize,
    u: &mut [f64],
) -> CgResult {
    solve_pcg_with(op, f, fixed, tol, max_iter, u, None)
}

/// PCG with Jacobi (`mg = None`) or a multigrid V-cycle preconditioner.
pub fn solve_pcg_with(
    op: &HexOperator<'_>,
    f: &[f64],
    fixed: &[bool],
    tol: f64,
    max_iter: usize,
    u: &mut [f64],
    mg: Option<&Multigrid>,
) -> CgResult {
    let n = op.n_dofs;
    let diag = op.diagonal();
    let inv_d: Vec<f64> = (0..n)
        .map(|i| if fixed[i] || diag[i] <= 0.0 { 0.0 } else { 1.0 / diag[i] })
        .collect();
    let mask = |v: &mut [f64]| {
        for (vi, &fx) in v.iter_mut().zip(fixed.iter()) {
            if fx {
                *vi = 0.0;
            }
        }
    };
    u.iter_mut().for_each(|v| *v = 0.0);
    let mut r: Vec<f64> = f.to_vec();
    mask(&mut r);
    let f_norm = r.iter().map(|v| v * v).sum::<f64>().sqrt();
    if f_norm == 0.0 {
        return CgResult { iterations: 0, rel_residual: 0.0, converged: true, mg_dropped: false };
    }
    let mut use_mg = mg.is_some();
    let mut mg_dropped = false;
    let precond = |use_mg: bool, r: &[f64], z: &mut [f64]| match mg.filter(|_| use_mg) {
        Some(m) => {
            m.apply(op, r, z);
            mask(z);
        }
        None => {
            for i in 0..z.len() {
                z[i] = r[i] * inv_d[i];
            }
        }
    };
    let mut z = vec![0.0; n];
    precond(use_mg, &r, &mut z);
    let mut p = z.clone();
    let mut q = vec![0.0; n];
    let mut rz: f64 = r.iter().zip(z.iter()).map(|(a, b)| a * b).sum();
    let mut rel = 1.0;
    for it in 1..=max_iter {
        op.apply(&p, &mut q);
        mask(&mut q);
        let pq: f64 = p.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
        if pq <= 0.0 || !pq.is_finite() {
            return CgResult { iterations: it, rel_residual: rel, converged: false, mg_dropped };
        }
        let alpha = rz / pq;
        let mut rr = 0.0;
        for i in 0..n {
            u[i] += alpha * p[i];
            r[i] -= alpha * q[i];
            rr += r[i] * r[i];
        }
        rel = rr.sqrt() / f_norm;
        if rel <= tol {
            return CgResult { iterations: it, rel_residual: rel, converged: true, mg_dropped };
        }
        if use_mg && it == MG_CHECK_IT && rel > MG_CHECK_REL {
            // Geometric coarsening is not paying off here (thin or weakly connected features):
            // restart CG from the current iterate with the Jacobi preconditioner.
            use_mg = false;
            mg_dropped = true;
            precond(false, &r, &mut z);
            p.copy_from_slice(&z);
            rz = r.iter().zip(z.iter()).map(|(a, b)| a * b).sum();
            continue;
        }
        precond(use_mg, &r, &mut z);
        let rz_new: f64 = r.iter().zip(z.iter()).map(|(a, b)| a * b).sum();
        let beta = rz_new / rz;
        rz = rz_new;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
    }
    CgResult { iterations: max_iter, rel_residual: rel, converged: false, mg_dropped }
}
