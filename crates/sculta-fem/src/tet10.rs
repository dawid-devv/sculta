//! TET10 (10-node quadratic tetrahedron): shape functions, isoparametric stiffness (4-point Gauss),
//! 3x3-block sparse stiffness assembly, a threaded block-Jacobi PCG, and nodal stress recovery.
//!
//! Node order: corners 0..3, then mid-edge nodes of edges (0,1), (1,2), (2,0), (0,3), (1,3), (2,3)
//! (see [`crate::tetmesh::TET_EDGES`]). Barycentric coordinates `l = [L0, L1, L2, L3]`.

use crate::element::d_matrix;
use crate::solver::CgResult;

const EDGES: [[usize; 2]; 6] = crate::tetmesh::TET_EDGES;

/// 4-point Gauss rule (degree 2, weights 1/24 on the reference tet of volume 1/6).
pub fn gauss4() -> [[f64; 4]; 4] {
    let a = 0.138_196_601_125_010_5;
    let b = 0.585_410_196_624_968_5;
    [[b, a, a, a], [a, b, a, a], [a, a, b, a], [a, a, a, b]]
}

/// Sample points for Jacobian checks: Gauss points, the 4 corners, the 6 edge midpoints and the centroid.
pub fn jac_sample_points() -> Vec<[f64; 4]> {
    let mut v: Vec<[f64; 4]> = gauss4().to_vec();
    for i in 0..4 {
        let mut l = [0.0; 4];
        l[i] = 1.0;
        v.push(l);
    }
    for e in EDGES {
        let mut l = [0.0; 4];
        l[e[0]] = 0.5;
        l[e[1]] = 0.5;
        v.push(l);
    }
    v.push([0.25; 4]);
    v
}

/// Quadratic shape functions at barycentric point `l`.
pub fn shape(l: [f64; 4]) -> [f64; 10] {
    let mut n = [0.0; 10];
    for i in 0..4 {
        n[i] = l[i] * (2.0 * l[i] - 1.0);
    }
    for (k, e) in EDGES.iter().enumerate() {
        n[4 + k] = 4.0 * l[e[0]] * l[e[1]];
    }
    n
}

/// Derivatives of the shape functions with respect to the reference coordinates `(L1, L2, L3)`.
fn dn_dxi(l: [f64; 4]) -> [[f64; 3]; 10] {
    let mut dl = [[0.0; 4]; 10];
    for i in 0..4 {
        dl[i][i] = 4.0 * l[i] - 1.0;
    }
    for (k, e) in EDGES.iter().enumerate() {
        dl[4 + k][e[0]] = 4.0 * l[e[1]];
        dl[4 + k][e[1]] = 4.0 * l[e[0]];
    }
    let mut d = [[0.0; 3]; 10];
    for i in 0..10 {
        for c in 0..3 {
            d[i][c] = dl[i][c + 1] - dl[i][0];
        }
    }
    d
}

/// Jacobian `J[r][c] = dx_r / dxi_c` at `l`.
fn jac(x: &[[f64; 3]; 10], d: &[[f64; 3]; 10]) -> [[f64; 3]; 3] {
    let mut j = [[0.0; 3]; 3];
    for i in 0..10 {
        for r in 0..3 {
            for c in 0..3 {
                j[r][c] += x[i][r] * d[i][c];
            }
        }
    }
    j
}

fn det3(j: &[[f64; 3]; 3]) -> f64 {
    j[0][0] * (j[1][1] * j[2][2] - j[1][2] * j[2][1]) - j[0][1] * (j[1][0] * j[2][2] - j[1][2] * j[2][0])
        + j[0][2] * (j[1][0] * j[2][1] - j[1][1] * j[2][0])
}

fn inv3(j: &[[f64; 3]; 3], det: f64) -> [[f64; 3]; 3] {
    let id = 1.0 / det;
    [
        [
            (j[1][1] * j[2][2] - j[1][2] * j[2][1]) * id,
            (j[0][2] * j[2][1] - j[0][1] * j[2][2]) * id,
            (j[0][1] * j[1][2] - j[0][2] * j[1][1]) * id,
        ],
        [
            (j[1][2] * j[2][0] - j[1][0] * j[2][2]) * id,
            (j[0][0] * j[2][2] - j[0][2] * j[2][0]) * id,
            (j[0][2] * j[1][0] - j[0][0] * j[1][2]) * id,
        ],
        [
            (j[1][0] * j[2][1] - j[1][1] * j[2][0]) * id,
            (j[0][1] * j[2][0] - j[0][0] * j[2][1]) * id,
            (j[0][0] * j[1][1] - j[0][1] * j[1][0]) * id,
        ],
    ]
}

/// Jacobian determinant (6 x volume for a straight tet) at `l`.
pub fn det_j(x: &[[f64; 3]; 10], l: [f64; 4]) -> f64 {
    det3(&jac(x, &dn_dxi(l)))
}

/// Physical shape-function gradients and Jacobian determinant at `l`.
pub fn grad_n(x: &[[f64; 3]; 10], l: [f64; 4]) -> ([[f64; 3]; 10], f64) {
    let d = dn_dxi(l);
    let j = jac(x, &d);
    let det = det3(&j);
    let ji = inv3(&j, det);
    let mut g = [[0.0; 3]; 10];
    for i in 0..10 {
        for r in 0..3 {
            g[i][r] = d[i][0] * ji[0][r] + d[i][1] * ji[1][r] + d[i][2] * ji[2][r];
        }
    }
    (g, det)
}

/// Elasticity matrix for Young's modulus `e` (Pa) and Poisson ratio `nu` (Voigt xx yy zz xy yz zx).
pub fn d_elastic(e: f64, nu: f64) -> [[f64; 6]; 6] {
    let mut d = d_matrix(nu);
    for row in d.iter_mut() {
        for v in row.iter_mut() {
            *v *= e;
        }
    }
    d
}

/// 30x30 element stiffness (row-major) for nodal coordinates `x` (m).
pub fn element_ke(x: &[[f64; 3]; 10], d: &[[f64; 6]; 6]) -> [f64; 900] {
    let mut ke = [0.0; 900];
    for l in gauss4() {
        let (g, det) = grad_n(x, l);
        let w = det / 24.0;
        // DB (6 x 30)
        let mut db = [[0.0; 30]; 6];
        for (i, &[a, b, c]) in g.iter().enumerate().take(10) {
            // Columns of B for node i: x, y, z.
            let bcol = [[a, 0.0, 0.0, b, 0.0, c], [0.0, b, 0.0, a, c, 0.0], [0.0, 0.0, c, 0.0, b, a]];
            for (q, bc) in bcol.iter().enumerate() {
                for r in 0..6 {
                    let mut s = 0.0;
                    for k in 0..6 {
                        s += d[r][k] * bc[k];
                    }
                    db[r][3 * i + q] = s;
                }
            }
        }
        for (i, &[a, b, c]) in g.iter().enumerate().take(10) {
            let bcol = [[a, 0.0, 0.0, b, 0.0, c], [0.0, b, 0.0, a, c, 0.0], [0.0, 0.0, c, 0.0, b, a]];
            for (q, bc) in bcol.iter().enumerate() {
                let row = 3 * i + q;
                for col in 0..30 {
                    let mut s = 0.0;
                    for k in 0..6 {
                        s += bc[k] * db[k][col];
                    }
                    ke[row * 30 + col] += w * s;
                }
            }
        }
    }
    ke
}

/// Stress (Voigt, Pa) at barycentric point `l` for element displacements `ue` (30, m).
pub fn stress_at(x: &[[f64; 3]; 10], ue: &[f64; 30], d: &[[f64; 6]; 6], l: [f64; 4]) -> [f64; 6] {
    let (g, _) = grad_n(x, l);
    let mut eps = [0.0; 6];
    for i in 0..10 {
        let (ux, uy, uz) = (ue[3 * i], ue[3 * i + 1], ue[3 * i + 2]);
        eps[0] += g[i][0] * ux;
        eps[1] += g[i][1] * uy;
        eps[2] += g[i][2] * uz;
        eps[3] += g[i][1] * ux + g[i][0] * uy;
        eps[4] += g[i][2] * uy + g[i][1] * uz;
        eps[5] += g[i][2] * ux + g[i][0] * uz;
    }
    let mut s = [0.0; 6];
    for r in 0..6 {
        for k in 0..6 {
            s[r] += d[r][k] * eps[k];
        }
    }
    s
}

/// Sparse matrix of 3x3 blocks (full, not symmetric storage).
pub struct Bsr {
    pub n: usize,
    pub row_ptr: Vec<u32>,
    pub col: Vec<u32>,
    pub val: Vec<f64>,
    /// Nodal coordinates (empty if unknown); used by the AMG for rigid-body rotation modes.
    pub xyz: Vec<[f64; 3]>,
}

impl Bsr {
    #[inline]
    fn row_range(&self, r: usize) -> std::ops::Range<usize> {
        self.row_ptr[r] as usize..self.row_ptr[r + 1] as usize
    }

    /// `y = A x` over rows `r0..r1` (writes `y[3*r0 .. 3*r1]`, given as the slice `ys`).
    fn mul_rows(&self, x: &[f64], ys: &mut [f64], r0: usize) {
        for (lr, yr) in ys.chunks_exact_mut(3).enumerate() {
            let r = r0 + lr;
            let (mut a, mut b, mut c) = (0.0, 0.0, 0.0);
            for p in self.row_range(r) {
                let cn = self.col[p] as usize;
                let v = &self.val[9 * p..9 * p + 9];
                let (x0, x1, x2) = (x[3 * cn], x[3 * cn + 1], x[3 * cn + 2]);
                a += v[0] * x0 + v[1] * x1 + v[2] * x2;
                b += v[3] * x0 + v[4] * x1 + v[5] * x2;
                c += v[6] * x0 + v[7] * x1 + v[8] * x2;
            }
            yr[0] = a;
            yr[1] = b;
            yr[2] = c;
        }
    }

    /// `y = A x`, threaded over row ranges when `threads > 1`.
    pub fn matvec(&self, x: &[f64], y: &mut [f64], threads: usize) {
        if threads <= 1 || self.n < 4000 {
            self.mul_rows(x, y, 0);
            return;
        }
        let chunk = self.n.div_ceil(threads);
        std::thread::scope(|sc| {
            for (ci, ys) in y.chunks_mut(3 * chunk).enumerate() {
                sc.spawn(move || self.mul_rows(x, ys, ci * chunk));
            }
        });
    }

    /// The 3x3 diagonal blocks.
    pub fn diag_blocks(&self) -> Vec<[f64; 9]> {
        (0..self.n)
            .map(|r| {
                let mut b = [0.0; 9];
                for p in self.row_range(r) {
                    if self.col[p] as usize == r {
                        b.copy_from_slice(&self.val[9 * p..9 * p + 9]);
                    }
                }
                b
            })
            .collect()
    }
}

/// Assemble the global stiffness (SI) for TET10 elements with nodal coordinates `x` (m).
pub fn assemble(x: &[[f64; 3]], el: &[[u32; 10]], d: &[[f64; 6]; 6], threads: usize) -> Bsr {
    let n = x.len();
    // node -> elements
    let mut cnt = vec![0u32; n + 1];
    for e in el {
        for &a in e {
            cnt[a as usize + 1] += 1;
        }
    }
    for i in 0..n {
        cnt[i + 1] += cnt[i];
    }
    let mut fill = cnt.clone();
    let mut inc = vec![0u32; el.len() * 10];
    for (ei, e) in el.iter().enumerate() {
        for &a in e {
            inc[fill[a as usize] as usize] = ei as u32;
            fill[a as usize] += 1;
        }
    }
    // Pattern.
    let mut row_ptr = vec![0u32; n + 1];
    let mut col: Vec<u32> = Vec::new();
    let mut mark = vec![u32::MAX; n];
    let mut tmp: Vec<u32> = Vec::new();
    for r in 0..n {
        tmp.clear();
        for &ei in &inc[cnt[r] as usize..cnt[r + 1] as usize] {
            for &c in &el[ei as usize] {
                if mark[c as usize] != r as u32 {
                    mark[c as usize] = r as u32;
                    tmp.push(c);
                }
            }
        }
        tmp.sort_unstable();
        col.extend_from_slice(&tmp);
        row_ptr[r + 1] = col.len() as u32;
    }
    let mut val = vec![0.0f64; 9 * col.len()];
    let emin: Vec<u32> = el.iter().map(|e| *e.iter().min().unwrap_or(&0)).collect();
    let emax: Vec<u32> = el.iter().map(|e| *e.iter().max().unwrap_or(&0)).collect();
    let nt = if threads > 1 && el.len() >= 2000 { threads } else { 1 };
    let chunk = n.div_ceil(nt);
    let (row_ptr_r, col_r) = (&row_ptr, &col);
    // Disjoint value slices per row range.
    let mut slices: Vec<(usize, usize, &mut [f64])> = Vec::new();
    let mut rest: &mut [f64] = &mut val;
    let mut taken = 0usize;
    for ci in 0..nt {
        let (r0, r1) = (ci * chunk, ((ci + 1) * chunk).min(n));
        if r0 >= r1 {
            break;
        }
        let len = 9 * (row_ptr_r[r1] as usize - row_ptr_r[r0] as usize);
        let (head, tail) = rest.split_at_mut(len);
        slices.push((r0, r1, head));
        rest = tail;
        taken += len;
    }
    let _ = taken;
    let work = |r0: usize, r1: usize, vs: &mut [f64]| {
        let base = row_ptr_r[r0] as usize;
        for (ei, e) in el.iter().enumerate() {
            if (emax[ei] as usize) < r0 || (emin[ei] as usize) >= r1 {
                continue;
            }
            let xe: [[f64; 3]; 10] = std::array::from_fn(|i| x[e[i] as usize]);
            let ke = element_ke(&xe, d);
            for (a, &ra) in e.iter().enumerate() {
                let ra = ra as usize;
                if ra < r0 || ra >= r1 {
                    continue;
                }
                let cols = &col_r[row_ptr_r[ra] as usize..row_ptr_r[ra + 1] as usize];
                for (b, &cb) in e.iter().enumerate() {
                    let pos = cols.binary_search(&cb).expect("pattern contains the element coupling");
                    let off = 9 * (row_ptr_r[ra] as usize + pos - base);
                    for i in 0..3 {
                        for j in 0..3 {
                            vs[off + 3 * i + j] += ke[(3 * a + i) * 30 + 3 * b + j];
                        }
                    }
                }
            }
        }
    };
    if nt == 1 {
        work(0, n, &mut val);
    } else {
        std::thread::scope(|sc| {
            for (r0, r1, vs) in slices {
                let w = &work;
                sc.spawn(move || w(r0, r1, vs));
            }
        });
    }
    Bsr { n, row_ptr, col, val, xyz: x.to_vec() }
}

/// Stiffness operator: block matrix plus penalty-enforced directional constraints `u_n . d = 0`.
pub struct TetOp<'a> {
    pub k: &'a Bsr,
    pub radial: Vec<(u32, [f64; 3])>,
    pub radial_k: f64,
    pub threads: usize,
}

impl TetOp<'_> {
    pub fn n_dofs(&self) -> usize {
        3 * self.k.n
    }

    /// Elastic part only: the physical internal force.
    pub fn apply_elastic(&self, x: &[f64], y: &mut [f64]) {
        self.k.matvec(x, y, self.threads);
    }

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

    /// Penalty reaction `k (u.d) d` summed over the constrained nodes.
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

    /// Inverse of the diagonal 3x3 blocks restricted to the free DOFs (fixed DOFs get an identity row/column).
    fn block_jacobi(&self, fixed: &[bool]) -> Vec<[f64; 9]> {
        let mut blocks = self.k.diag_blocks();
        for &(n, d) in &self.radial {
            let b = &mut blocks[n as usize];
            for i in 0..3 {
                for j in 0..3 {
                    b[3 * i + j] += self.radial_k * d[i] * d[j];
                }
            }
        }
        for (n, b) in blocks.iter_mut().enumerate() {
            for i in 0..3 {
                if fixed[3 * n + i] {
                    for j in 0..3 {
                        b[3 * i + j] = 0.0;
                        b[3 * j + i] = 0.0;
                    }
                    b[3 * i + i] = 1.0;
                }
            }
            let det = det3(&[[b[0], b[1], b[2]], [b[3], b[4], b[5]], [b[6], b[7], b[8]]]);
            if det.abs() > 1e-300 {
                let inv = inv3(&[[b[0], b[1], b[2]], [b[3], b[4], b[5]], [b[6], b[7], b[8]]], det);
                for i in 0..3 {
                    for j in 0..3 {
                        b[3 * i + j] = inv[i][j];
                    }
                }
            } else {
                *b = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
            }
        }
        blocks
    }
}

/// PCG on the free DOFs. Preconditioner: smoothed-aggregation AMG (`tetprecond`), falling back to
/// 3x3 block-Jacobi if the hierarchy cannot be built or the AMG run does not converge.
/// `SCULTA_TET_PRECOND=jacobi` forces block-Jacobi (benchmarking / debugging).
pub fn solve_pcg(op: &TetOp<'_>, f: &[f64], fixed: &[bool], tol: f64, max_iter: usize, u: &mut [f64]) -> CgResult {
    let n = op.n_dofs();
    let force_jacobi = std::env::var("SCULTA_TET_PRECOND").map(|v| v == "jacobi").unwrap_or(false);
    if !force_jacobi {
        if let Some(amg) = crate::tetprecond::Amg::build(op, fixed) {
            let mut ws = amg.workspace();
            let res = pcg(op, f, fixed, tol, max_iter, u, &mut |r, z| amg.apply(r, z, &mut ws));
            if res.converged {
                return res;
            }
        }
    }
    let pinv = op.block_jacobi(fixed);
    pcg(op, f, fixed, tol, max_iter, u, &mut |r, z| {
        debug_assert_eq!(z.len(), n);
        for (nd, b) in pinv.iter().enumerate() {
            let (r0, r1, r2) = (r[3 * nd], r[3 * nd + 1], r[3 * nd + 2]);
            z[3 * nd] = b[0] * r0 + b[1] * r1 + b[2] * r2;
            z[3 * nd + 1] = b[3] * r0 + b[4] * r1 + b[5] * r2;
            z[3 * nd + 2] = b[6] * r0 + b[7] * r1 + b[8] * r2;
        }
    })
}

fn pcg(
    op: &TetOp<'_>,
    f: &[f64],
    fixed: &[bool],
    tol: f64,
    max_iter: usize,
    u: &mut [f64],
    precond: &mut dyn FnMut(&[f64], &mut [f64]),
) -> CgResult {
    let n = op.n_dofs();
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
    let mut z = vec![0.0; n];
    precond(&r, &mut z);
    mask(&mut z);
    let mut p = z.clone();
    let mut q = vec![0.0; n];
    let mut rz: f64 = r.iter().zip(z.iter()).map(|(a, b)| a * b).sum();
    let mut rel = 1.0;
    for it in 1..=max_iter {
        op.apply(&p, &mut q);
        mask(&mut q);
        let pq: f64 = p.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
        if pq <= 0.0 || !pq.is_finite() {
            return CgResult { iterations: it, rel_residual: rel, converged: false, mg_dropped: false };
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
            return CgResult { iterations: it, rel_residual: rel, converged: true, mg_dropped: false };
        }
        precond(&r, &mut z);
        mask(&mut z);
        let rz_new: f64 = r.iter().zip(z.iter()).map(|(a, b)| a * b).sum();
        let beta = rz_new / rz;
        rz = rz_new;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
    }
    CgResult { iterations: max_iter, rel_residual: rel, converged: false, mg_dropped: false }
}

/// Stress recovery: element-centre stress and node-averaged stress (all nodes), Voigt, Pa.
pub struct Recovered {
    pub elem: Vec<[f64; 6]>,
    pub node: Vec<[f64; 6]>,
}

pub fn recover(x: &[[f64; 3]], el: &[[u32; 10]], u: &[f64], d: &[[f64; 6]; 6], threads: usize) -> Recovered {
    let n = x.len();
    let mut elem = vec![[0.0; 6]; el.len()];
    let pts: Vec<[f64; 4]> = {
        let mut v = Vec::new();
        for i in 0..4 {
            let mut l = [0.0; 4];
            l[i] = 1.0;
            v.push(l);
        }
        for e in EDGES {
            let mut l = [0.0; 4];
            l[e[0]] = 0.5;
            l[e[1]] = 0.5;
            v.push(l);
        }
        v
    };
    let nt = if threads > 1 && el.len() >= 4000 { threads } else { 1 };
    let chunk = el.len().div_ceil(nt).max(1);
    let run = |els: &[[u32; 10]], outs: &mut [[f64; 6]]| -> Vec<[f64; 7]> {
        let mut acc = vec![[0.0f64; 7]; n];
        for (e, out) in els.iter().zip(outs.iter_mut()) {
            let xe: [[f64; 3]; 10] = std::array::from_fn(|i| x[e[i] as usize]);
            let mut ue = [0.0; 30];
            for (i, &nd) in e.iter().enumerate() {
                ue[3 * i..3 * i + 3].copy_from_slice(&u[3 * nd as usize..3 * nd as usize + 3]);
            }
            *out = stress_at(&xe, &ue, d, [0.25; 4]);
            for (i, l) in pts.iter().enumerate() {
                let s = stress_at(&xe, &ue, d, *l);
                let a = &mut acc[e[i] as usize];
                for c in 0..6 {
                    a[c] += s[c];
                }
                a[6] += 1.0;
            }
        }
        acc
    };
    let partial: Vec<Vec<[f64; 7]>> = if nt == 1 {
        vec![run(el, &mut elem)]
    } else {
        std::thread::scope(|sc| {
            let handles: Vec<_> = el
                .chunks(chunk)
                .zip(elem.chunks_mut(chunk))
                .map(|(els, outs)| {
                    let run = &run;
                    sc.spawn(move || run(els, outs))
                })
                .collect();
            handles.into_iter().map(|h| h.join().expect("recovery worker")).collect()
        })
    };
    let mut node = vec![[0.0; 6]; n];
    let mut count = vec![0.0f64; n];
    for p in &partial {
        for (i, a) in p.iter().enumerate() {
            for c in 0..6 {
                node[i][c] += a[c];
            }
            count[i] += a[6];
        }
    }
    for (s, &c) in node.iter_mut().zip(count.iter()) {
        if c > 0.0 {
            for v in s.iter_mut() {
                *v /= c;
            }
        }
    }
    Recovered { elem, node }
}
