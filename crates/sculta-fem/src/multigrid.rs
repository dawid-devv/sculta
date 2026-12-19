//! Geometric multigrid V-cycle preconditioner on the voxel node lattice.
//!
//! Level 0 is the matrix-free [`HexOperator`]. Coarser levels double the lattice spacing (trilinear
//! prolongation `P`) and store the Galerkin operator `Pᵀ K P` as a 27-slot block stencil. The first coarse
//! operator is assembled directly from the fine elements (all elements are identical cubes, so one 24×24
//! product per child octant is precomputed); deeper levels use a generic sparse triple product. Dirichlet
//! DOFs become identity rows; the radial bearing penalty is carried into the coarse operators. Smoother:
//! damped Jacobi, one sweep before and one after the coarse correction (symmetric, so the V-cycle is a
//! valid SPD preconditioner for CG). The coarsest level is solved by a dense Cholesky factorisation.

use std::collections::HashMap;

use crate::solver::HexOperator;
use crate::voxel::VoxelGrid;

const NONE: u32 = u32::MAX;
const CORNERS: [[usize; 3]; 8] =
    [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
/// Jacobi damping `ω = SMOOTHER_C / λmax(D⁻¹A)`: a fixed ω such as 0.6 is close to unstable on thin or helical
/// parts (threads, gear teeth, shells), where `λmax` is large; measured 1000+ iterations instead of ~35.
const SMOOTHER_C: f64 = 1.7;

/// Largest eigenvalue of `D⁻¹A` (restricted to free DOFs) by a short power iteration, with a margin because the
/// iteration approaches it from below.
fn lambda_max(n: usize, inv_diag: &[f64], mut matvec: impl FnMut(&[f64], &mut [f64])) -> f64 {
    let mut v: Vec<f64> = (0..n)
        .map(|i| if inv_diag[i] == 0.0 { 0.0 } else { 1.0 + ((i.wrapping_mul(2654435761) >> 7) % 1000) as f64 * 1e-3 })
        .collect();
    let mut av = vec![0.0; n];
    let mut lam = 1.0;
    for _ in 0..15 {
        let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nv <= 0.0 {
            return 1.0;
        }
        for x in v.iter_mut() {
            *x /= nv;
        }
        matvec(&v, &mut av);
        for i in 0..n {
            av[i] *= inv_diag[i];
        }
        lam = av.iter().map(|x| x * x).sum::<f64>().sqrt();
        std::mem::swap(&mut v, &mut av);
    }
    (lam * 1.1).max(0.5)
}
/// Models up to this many DOFs are solved directly on the first level (no hierarchy needed).
pub const COARSEST_DOFS: usize = 900;
const MAX_LEVELS: usize = 12;

/// Parents (in the next coarser level) of each node of a level, with trilinear weights.
struct Transfer {
    start: Vec<u32>,
    idx: Vec<u32>,
    w: Vec<f64>,
}

/// A stencil level (`l >= 1`).
struct Level {
    n: usize,
    ijk: Vec<[u32; 3]>,
    nbr: Vec<[u32; 27]>,
    blocks: Vec<f64>,
    fixed: Vec<bool>,
    inv_diag: Vec<f64>,
    omega: f64,
}

pub struct Multigrid {
    fixed0: Vec<bool>,
    inv_diag0: Vec<f64>,
    omega0: f64,
    /// `transfers[l]`: nodes of level `l` (0 = fine) to parents in `levels[l]`.
    transfers: Vec<Transfer>,
    levels: Vec<Level>,
    chol: Vec<f64>,
    chol_n: usize,
}

fn slot(a: [u32; 3], b: [u32; 3]) -> usize {
    let d = |x: u32, y: u32| (y as i64 - x as i64 + 1) as usize;
    d(a[0], b[0]) + 3 * d(a[1], b[1]) + 9 * d(a[2], b[2])
}

fn axis_parents(i: u32) -> ([(u32, f64); 2], usize) {
    if i % 2 == 0 {
        ([(i / 2, 1.0), (0, 0.0)], 1)
    } else {
        ([((i - 1) / 2, 0.5), (i.div_ceil(2), 0.5)], 2)
    }
}

fn parents(p: &[u32; 3]) -> Vec<([u32; 3], f64)> {
    let (a, na) = axis_parents(p[0]);
    let (b, nb) = axis_parents(p[1]);
    let (c, nc) = axis_parents(p[2]);
    let mut out = Vec::with_capacity(8);
    for &(x, wx) in &a[..na] {
        for &(y, wy) in &b[..nb] {
            for &(z, wz) in &c[..nc] {
                out.push(([x, y, z], wx * wy * wz));
            }
        }
    }
    out
}

/// Coarse node set (lattice coordinates), coarse lattice dims and the transfer operator.
fn coarsen(ijk: &[[u32; 3]], dims: [usize; 3]) -> (Vec<[u32; 3]>, [usize; 3], Transfer) {
    let cd = [dims[0] / 2 + 1, dims[1] / 2 + 1, dims[2] / 2 + 1];
    let lat = |p: [u32; 3]| p[0] as usize + cd[0] * (p[1] as usize + cd[1] * p[2] as usize);
    let mut id = vec![NONE; cd[0] * cd[1] * cd[2]];
    for p in ijk {
        for (q, _) in parents(p) {
            id[lat(q)] = 0;
        }
    }
    let mut coarse = Vec::new();
    for k in 0..cd[2] {
        for j in 0..cd[1] {
            for i in 0..cd[0] {
                let l = i + cd[0] * (j + cd[1] * k);
                if id[l] == 0 {
                    id[l] = coarse.len() as u32;
                    coarse.push([i as u32, j as u32, k as u32]);
                }
            }
        }
    }
    let mut t = Transfer { start: vec![0], idx: Vec::new(), w: Vec::new() };
    for p in ijk {
        for (q, w) in parents(p) {
            t.idx.push(id[lat(q)]);
            t.w.push(w);
        }
        t.start.push(t.idx.len() as u32);
    }
    (coarse, cd, t)
}

fn neighbours(ijk: &[[u32; 3]], dims: [usize; 3]) -> Vec<[u32; 27]> {
    let lat = |p: [i64; 3]| p[0] as usize + dims[0] * (p[1] as usize + dims[1] * p[2] as usize);
    let mut id = vec![NONE; dims[0] * dims[1] * dims[2]];
    for (n, p) in ijk.iter().enumerate() {
        id[lat([p[0] as i64, p[1] as i64, p[2] as i64])] = n as u32;
    }
    ijk.iter()
        .map(|p| {
            let mut nb = [NONE; 27];
            for dk in -1i64..=1 {
                for dj in -1i64..=1 {
                    for di in -1i64..=1 {
                        let q = [p[0] as i64 + di, p[1] as i64 + dj, p[2] as i64 + dk];
                        if (0..3).all(|a| q[a] >= 0 && q[a] < dims[a] as i64) {
                            nb[((di + 1) + 3 * (dj + 1) + 9 * (dk + 1)) as usize] = id[lat(q)];
                        }
                    }
                }
            }
            nb
        })
        .collect()
}

impl Level {
    fn new(ijk: Vec<[u32; 3]>, dims: [usize; 3], fixed: Vec<bool>) -> Level {
        let n = ijk.len();
        let nbr = neighbours(&ijk, dims);
        Level { n, ijk, nbr, blocks: vec![0.0; n * 27 * 9], fixed, inv_diag: Vec::new(), omega: 1.0 }
    }

    #[inline]
    fn add(&mut self, a: usize, b: usize, blk: &[f64; 9]) {
        let s = slot(self.ijk[a], self.ijk[b]);
        let o = (a * 27 + s) * 9;
        for (t, v) in blk.iter().enumerate() {
            self.blocks[o + t] += v;
        }
    }

    /// Identity rows/columns for Dirichlet DOFs, then `1/diag`.
    fn finalize(&mut self) {
        for n in 0..self.n {
            for s in 0..27 {
                let g = self.nbr[n][s];
                if g == NONE {
                    continue;
                }
                let o = (n * 27 + s) * 9;
                for r in 0..3 {
                    for c in 0..3 {
                        if self.fixed[3 * n + r] || self.fixed[3 * g as usize + c] {
                            self.blocks[o + 3 * r + c] = 0.0;
                        }
                    }
                }
            }
            let o = (n * 27 + 13) * 9;
            for r in 0..3 {
                if self.fixed[3 * n + r] {
                    self.blocks[o + 3 * r + r] = 1.0;
                }
            }
        }
        self.inv_diag = (0..3 * self.n)
            .map(|d| {
                let v = self.blocks[((d / 3) * 27 + 13) * 9 + 4 * (d % 3)];
                if self.fixed[d] || v <= 0.0 {
                    0.0
                } else {
                    1.0 / v
                }
            })
            .collect();
    }

    fn matvec(&self, x: &[f64], y: &mut [f64]) {
        for n in 0..self.n {
            let mut acc = [0.0f64; 3];
            for s in 0..27 {
                let g = self.nbr[n][s];
                if g == NONE {
                    continue;
                }
                let b = &self.blocks[(n * 27 + s) * 9..(n * 27 + s) * 9 + 9];
                let xg = &x[3 * g as usize..3 * g as usize + 3];
                acc[0] += b[0] * xg[0] + b[1] * xg[1] + b[2] * xg[2];
                acc[1] += b[3] * xg[0] + b[4] * xg[1] + b[5] * xg[2];
                acc[2] += b[6] * xg[0] + b[7] * xg[1] + b[8] * xg[2];
            }
            y[3 * n..3 * n + 3].copy_from_slice(&acc);
        }
    }
}

fn restrict(t: &Transfer, fine: &[f64], coarse: &mut [f64]) {
    coarse.iter_mut().for_each(|v| *v = 0.0);
    for f in 0..t.start.len() - 1 {
        for p in t.start[f] as usize..t.start[f + 1] as usize {
            let c = 3 * t.idx[p] as usize;
            for k in 0..3 {
                coarse[c + k] += t.w[p] * fine[3 * f + k];
            }
        }
    }
}

fn prolong_add(t: &Transfer, coarse: &[f64], fine: &mut [f64]) {
    for f in 0..t.start.len() - 1 {
        for p in t.start[f] as usize..t.start[f + 1] as usize {
            let c = 3 * t.idx[p] as usize;
            for k in 0..3 {
                fine[3 * f + k] += t.w[p] * coarse[c + k];
            }
        }
    }
}

/// Dense Cholesky `A = L Lᵀ` (lower triangle, row-major, in place). False if not positive definite.
fn cholesky(a: &mut [f64], n: usize) -> bool {
    for j in 0..n {
        let mut d = a[j * n + j];
        for k in 0..j {
            d -= a[j * n + k] * a[j * n + k];
        }
        if d <= 0.0 || !d.is_finite() {
            return false;
        }
        let d = d.sqrt();
        a[j * n + j] = d;
        for i in j + 1..n {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = s / d;
        }
    }
    true
}

fn chol_solve(l: &[f64], n: usize, b: &[f64], x: &mut [f64]) {
    x.copy_from_slice(b);
    for i in 0..n {
        let mut s = x[i];
        for k in 0..i {
            s -= l[i * n + k] * x[k];
        }
        x[i] = s / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = x[i];
        for k in i + 1..n {
            s -= l[k * n + i] * x[k];
        }
        x[i] = s / l[i * n + i];
    }
}

/// `Kc_o = (P_o ⊗ I3)ᵀ Ke (P_o ⊗ I3)` for the 8 octants of a coarse cell, 24×24 each.
fn octant_matrices(ke: &[f64]) -> Vec<[f64; 576]> {
    let mut out = vec![[0.0f64; 576]; 8];
    for (o, kc) in out.iter_mut().enumerate() {
        let (ox, oy, oz) = (o & 1, (o >> 1) & 1, (o >> 2) & 1);
        let mut p = [[0.0f64; 8]; 8];
        for (a, ca) in CORNERS.iter().enumerate() {
            let xf = [(ox + ca[0]) as f64 / 2.0, (oy + ca[1]) as f64 / 2.0, (oz + ca[2]) as f64 / 2.0];
            for (b, cb) in CORNERS.iter().enumerate() {
                p[a][b] = (0..3).map(|ax| if cb[ax] == 1 { xf[ax] } else { 1.0 - xf[ax] }).product();
            }
        }
        for b1 in 0..8 {
            for b2 in 0..8 {
                for r in 0..3 {
                    for s in 0..3 {
                        let mut v = 0.0;
                        for a1 in 0..8 {
                            for a2 in 0..8 {
                                v += p[a1][b1] * p[a2][b2] * ke[(3 * a1 + r) * 24 + 3 * a2 + s];
                            }
                        }
                        kc[(3 * b1 + r) * 24 + 3 * b2 + s] = v;
                    }
                }
            }
        }
    }
    out
}

impl Multigrid {
    /// Build the hierarchy for `op` with Dirichlet mask `fixed`. `node_grid[n]` is the grid node of compact
    /// node `n`, `elem_cell[e]` the grid cell of element `e`. `None` when the model is too small to need a
    /// hierarchy or the coarsest operator is not factorisable.
    pub fn build(
        op: &HexOperator<'_>,
        grid: &VoxelGrid,
        node_grid: &[usize],
        elem_cell: &[usize],
        fixed: &[bool],
    ) -> Option<Multigrid> {
        let n0 = node_grid.len();
        if 3 * n0 <= COARSEST_DOFS {
            return None;
        }
        let diag = op.diagonal();
        let inv_diag0: Vec<f64> =
            (0..3 * n0).map(|d| if fixed[d] || diag[d] <= 0.0 { 0.0 } else { 1.0 / diag[d] }).collect();
        let mut ijk: Vec<[u32; 3]> = node_grid
            .iter()
            .map(|&g| {
                let (i, j, k) = grid.node_ijk(g);
                [i as u32, j as u32, k as u32]
            })
            .collect();
        let mut dims = [grid.nx + 1, grid.ny + 1, grid.nz + 1];
        let mut cur_fixed: Vec<bool> = fixed.to_vec();
        let mut transfers: Vec<Transfer> = Vec::new();
        let mut levels: Vec<Level> = Vec::new();
        let kc_oct: Vec<Vec<[f64; 576]>> = op.ke_sets().into_iter().map(octant_matrices).collect();

        loop {
            let (cijk, cd, t) = coarsen(&ijk, dims);
            // A coarse node is Dirichlet where the fine node at the same position is.
            let fine_id: HashMap<[u32; 3], usize> = ijk.iter().enumerate().map(|(n, p)| (*p, n)).collect();
            let mut cfixed = vec![false; 3 * cijk.len()];
            for (c, p) in cijk.iter().enumerate() {
                if let Some(&f) = fine_id.get(&[2 * p[0], 2 * p[1], 2 * p[2]]) {
                    for k in 0..3 {
                        cfixed[3 * c + k] = cur_fixed[3 * f + k];
                    }
                }
            }
            let mut lv = Level::new(cijk, cd, cfixed);
            if levels.is_empty() {
                let cid: HashMap<[u32; 3], usize> = lv.ijk.iter().enumerate().map(|(n, p)| (*p, n)).collect();
                for (e, &cell) in elem_cell.iter().enumerate() {
                    let (_, e_scale) = op.elem_ke(e);
                    let oct = &kc_oct[op.elem_set(e)];
                    let (i, j, k) = grid.cell_ijk(cell);
                    let o = (i & 1) + 2 * (j & 1) + 4 * (k & 1);
                    let base = [(i / 2) as u32, (j / 2) as u32, (k / 2) as u32];
                    let mut nodes = [0usize; 8];
                    for (b, cb) in CORNERS.iter().enumerate() {
                        nodes[b] = cid[&[base[0] + cb[0] as u32, base[1] + cb[1] as u32, base[2] + cb[2] as u32]];
                    }
                    for b1 in 0..8 {
                        for b2 in 0..8 {
                            let mut blk = [0.0; 9];
                            for r in 0..3 {
                                for s in 0..3 {
                                    blk[3 * r + s] = e_scale * oct[o][(3 * b1 + r) * 24 + 3 * b2 + s];
                                }
                            }
                            lv.add(nodes[b1], nodes[b2], &blk);
                        }
                    }
                }
                // Radial bearing penalty of the fine operator.
                let (radial, rk) = op.radial_constraints();
                for &(n, d) in radial {
                    let (a, b) = (t.start[n as usize] as usize, t.start[n as usize + 1] as usize);
                    for p1 in a..b {
                        for p2 in a..b {
                            let w = t.w[p1] * t.w[p2] * rk;
                            let mut blk = [0.0; 9];
                            for r in 0..3 {
                                for s in 0..3 {
                                    blk[3 * r + s] = w * d[r] * d[s];
                                }
                            }
                            lv.add(t.idx[p1] as usize, t.idx[p2] as usize, &blk);
                        }
                    }
                }
            } else {
                // Generic Galerkin product with the previous stencil level.
                let prev = levels.last().expect("the fine level is pushed before coarsening");
                for f in 0..prev.n {
                    let (fa, fb) = (t.start[f] as usize, t.start[f + 1] as usize);
                    for s in 0..27 {
                        let g = prev.nbr[f][s];
                        if g == NONE {
                            continue;
                        }
                        let g = g as usize;
                        let src = &prev.blocks[(f * 27 + s) * 9..(f * 27 + s) * 9 + 9];
                        let mut blk = [0.0; 9];
                        for r in 0..3 {
                            for c in 0..3 {
                                if !prev.fixed[3 * f + r] && !prev.fixed[3 * g + c] {
                                    blk[3 * r + c] = src[3 * r + c];
                                }
                            }
                        }
                        if blk.iter().all(|v| *v == 0.0) {
                            continue;
                        }
                        let (ga, gb) = (t.start[g] as usize, t.start[g + 1] as usize);
                        for p1 in fa..fb {
                            for p2 in ga..gb {
                                let w = t.w[p1] * t.w[p2];
                                let mut sc = [0.0; 9];
                                for q in 0..9 {
                                    sc[q] = w * blk[q];
                                }
                                lv.add(t.idx[p1] as usize, t.idx[p2] as usize, &sc);
                            }
                        }
                    }
                }
            }
            lv.finalize();
            lv.omega = SMOOTHER_C / lambda_max(3 * lv.n, &lv.inv_diag, |x, y| lv.matvec(x, y));
            cur_fixed = lv.fixed.clone();
            ijk = lv.ijk.clone();
            dims = cd;
            transfers.push(t);
            let small = 3 * lv.n <= COARSEST_DOFS;
            levels.push(lv);
            if small || levels.len() >= MAX_LEVELS {
                break;
            }
        }

        // Dense factorisation of the coarsest level (tiny regularisation for free rigid modes).
        let last = levels.last().expect("the fine level is pushed before coarsening");
        let n = 3 * last.n;
        if n > 4 * COARSEST_DOFS {
            return None;
        }
        let mut a = vec![0.0; n * n];
        for i in 0..last.n {
            for s in 0..27 {
                let g = last.nbr[i][s];
                if g == NONE {
                    continue;
                }
                for r in 0..3 {
                    for c in 0..3 {
                        a[(3 * i + r) * n + 3 * g as usize + c] = last.blocks[(i * 27 + s) * 9 + 3 * r + c];
                    }
                }
            }
        }
        let dmax = (0..n).map(|i| a[i * n + i]).fold(0.0, f64::max);
        for i in 0..n {
            a[i * n + i] += 1e-6 * dmax;
        }
        if !cholesky(&mut a, n) {
            return None;
        }
        let omega0 = SMOOTHER_C / lambda_max(3 * n0, &inv_diag0, |x, y| op.apply(x, y));
        Some(Multigrid { fixed0: fixed.to_vec(), inv_diag0, omega0, transfers, levels, chol: a, chol_n: n })
    }

    /// Number of levels including the fine one.
    pub fn n_levels(&self) -> usize {
        self.levels.len() + 1
    }

    /// `z = M⁻¹ r`: one symmetric V(1,1) cycle.
    pub fn apply(&self, op: &HexOperator<'_>, r: &[f64], z: &mut [f64]) {
        let n0 = r.len();
        let nc = 3 * self.levels[0].n;
        let mut rc = vec![0.0; nc];
        let mut xc = vec![0.0; nc];
        let mut az = vec![0.0; n0];
        let mut res = vec![0.0; n0];
        for i in 0..n0 {
            z[i] = self.omega0 * self.inv_diag0[i] * r[i];
        }
        op.apply(z, &mut az);
        for i in 0..n0 {
            res[i] = if self.fixed0[i] { 0.0 } else { r[i] - az[i] };
        }
        restrict(&self.transfers[0], &res, &mut rc);
        for (i, v) in rc.iter_mut().enumerate() {
            if self.levels[0].fixed[i] {
                *v = 0.0;
            }
        }
        self.vcycle(0, &rc, &mut xc);
        prolong_add(&self.transfers[0], &xc, z);
        for (zi, &fx) in z.iter_mut().zip(&self.fixed0).take(n0) {
            if fx {
                *zi = 0.0;
            }
        }
        op.apply(z, &mut az);
        for i in 0..n0 {
            z[i] += self.omega0 * self.inv_diag0[i] * (r[i] - az[i]);
        }
    }

    /// V-cycle on `levels[l]`: approximately solve `A_l x = b`.
    fn vcycle(&self, l: usize, b: &[f64], x: &mut [f64]) {
        let lv = &self.levels[l];
        let n = 3 * lv.n;
        if l + 1 == self.levels.len() {
            chol_solve(&self.chol, self.chol_n, b, x);
            for (xi, &fx) in x.iter_mut().zip(&lv.fixed).take(n) {
                if fx {
                    *xi = 0.0;
                }
            }
            return;
        }
        for i in 0..n {
            x[i] = lv.omega * lv.inv_diag[i] * b[i];
        }
        let mut ax = vec![0.0; n];
        lv.matvec(x, &mut ax);
        let res: Vec<f64> = (0..n).map(|i| if lv.fixed[i] { 0.0 } else { b[i] - ax[i] }).collect();
        let next = &self.levels[l + 1];
        let mut rc = vec![0.0; 3 * next.n];
        restrict(&self.transfers[l + 1], &res, &mut rc);
        for (i, v) in rc.iter_mut().enumerate() {
            if next.fixed[i] {
                *v = 0.0;
            }
        }
        let mut xc = vec![0.0; 3 * next.n];
        self.vcycle(l + 1, &rc, &mut xc);
        prolong_add(&self.transfers[l + 1], &xc, x);
        for (xi, &fx) in x.iter_mut().zip(&lv.fixed).take(n) {
            if fx {
                *xi = 0.0;
            }
        }
        lv.matvec(x, &mut ax);
        for i in 0..n {
            x[i] += lv.omega * lv.inv_diag[i] * (b[i] - ax[i]);
        }
    }
}
