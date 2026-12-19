//! Smoothed-aggregation AMG preconditioner for the TET10 block (3x3) stiffness matrix.
//!
//! Setup: node-level strength graph -> greedy aggregation -> tentative prolongator (identity 3x3
//! per aggregate = translation modes) -> one Jacobi smoothing step of the prolongator -> Galerkin
//! coarse operator `R A P`. Cycle: V(1,1) with block Gauss-Seidel (forward pre, backward post, so
//! the preconditioner stays symmetric for CG), dense Cholesky on the coarsest level.
//! Single-threaded setup/cycle apart from the (optionally threaded) block matvec; works on wasm32.

#![expect(clippy::needless_range_loop, reason = "index-heavy sparse-block kernels read clearer with explicit indices")]

use crate::tet10::{Bsr, TetOp};

const THETA: f64 = 0.08;
const COARSE_DOFS: usize = 600;
const MAX_COARSE_DOFS: usize = 2400;
const MAX_LEVELS: usize = 12;

type B3 = [f64; 9];

struct Level {
    a: Bsr,
    dinv: Vec<B3>,
    /// Prolongator to the next (coarser) level and its transpose.
    p: Bsr,
    r: Bsr,
}

pub struct Amg {
    levels: Vec<Level>,
    coarse_a: Bsr,
    chol: Vec<f64>,
    cn: usize,
    threads: usize,
}

/// Per-level scratch vectors (b, x, residual) so a cycle does not allocate.
pub struct Workspace {
    b: Vec<Vec<f64>>,
    x: Vec<Vec<f64>>,
    r: Vec<Vec<f64>>,
    cb: Vec<f64>,
}

fn mul3(a: &B3, b: &B3) -> B3 {
    let mut c = [0.0; 9];
    for i in 0..3 {
        for j in 0..3 {
            c[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
        }
    }
    c
}

fn inv_block(mut b: B3) -> B3 {
    let mx = b[0].abs().max(b[4].abs()).max(b[8].abs());
    for i in 0..3 {
        if b[4 * i] <= 1e-13 * mx || !b[4 * i].is_finite() {
            // dead (fully constrained / empty) direction: decouple it
            for j in 0..3 {
                b[3 * i + j] = 0.0;
                b[3 * j + i] = 0.0;
            }
            b[4 * i] = 1.0;
        }
    }
    // tiny shift keeps rank-deficient coarse blocks (degenerate aggregates) invertible and SPD
    for i in 0..3 {
        b[4 * i] += 1e-7 * mx;
    }
    let (a, bb, c, d, e, f, g, h, i) = (b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7], b[8]);
    let det = a * (e * i - f * h) - bb * (d * i - f * g) + c * (d * h - e * g);
    if det.abs() <= 1e-300 || !det.is_finite() {
        return [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    }
    let s = 1.0 / det;
    [
        (e * i - f * h) * s,
        (c * h - bb * i) * s,
        (bb * f - c * e) * s,
        (f * g - d * i) * s,
        (a * i - c * g) * s,
        (c * d - a * f) * s,
        (d * h - e * g) * s,
        (bb * g - a * h) * s,
        (a * e - bb * d) * s,
    ]
}

fn spgemm(a: &Bsr, b: &Bsr, ncols: usize) -> Bsr {
    let mut row_ptr = Vec::with_capacity(a.n + 1);
    row_ptr.push(0u32);
    let mut col: Vec<u32> = Vec::new();
    let mut val: Vec<f64> = Vec::new();
    let mut pos = vec![usize::MAX; ncols];
    for i in 0..a.n {
        let start = col.len();
        for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
            let k = a.col[p] as usize;
            let ab: &B3 = a.val[9 * p..9 * p + 9].try_into().expect("9-entry block");
            for q in b.row_ptr[k] as usize..b.row_ptr[k + 1] as usize {
                let j = b.col[q] as usize;
                let bb: &B3 = b.val[9 * q..9 * q + 9].try_into().expect("9-entry block");
                let pj = pos[j];
                let idx = if pj == usize::MAX || pj < start {
                    pos[j] = col.len();
                    col.push(j as u32);
                    val.extend_from_slice(&[0.0; 9]);
                    col.len() - 1
                } else {
                    pj
                };
                let c = mul3(ab, bb);
                for t in 0..9 {
                    val[9 * idx + t] += c[t];
                }
            }
        }
        row_ptr.push(col.len() as u32);
    }
    Bsr { n: a.n, row_ptr, col, val, xyz: Vec::new() }
}

fn transpose(a: &Bsr, ncols: usize) -> Bsr {
    let mut cnt = vec![0u32; ncols + 1];
    for &c in &a.col {
        cnt[c as usize + 1] += 1;
    }
    for i in 0..ncols {
        cnt[i + 1] += cnt[i];
    }
    let mut fill = cnt.clone();
    let mut col = vec![0u32; a.col.len()];
    let mut val = vec![0.0; a.val.len()];
    for i in 0..a.n {
        for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
            let c = a.col[p] as usize;
            let q = fill[c] as usize;
            fill[c] += 1;
            col[q] = i as u32;
            for r in 0..3 {
                for s in 0..3 {
                    val[9 * q + 3 * s + r] = a.val[9 * p + 3 * r + s];
                }
            }
        }
    }
    Bsr { n: ncols, row_ptr: cnt, col, val, xyz: Vec::new() }
}

fn diag_inverse(a: &Bsr) -> Vec<B3> {
    a.diag_blocks().into_iter().map(inv_block).collect()
}

fn frob(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// Greedy aggregation on the strength graph. Returns (aggregate id per node or `u32::MAX`, count).
fn aggregate(a: &Bsr) -> (Vec<u32>, usize) {
    let n = a.n;
    let nrm: Vec<f64> = (0..a.col.len()).map(|p| frob(&a.val[9 * p..9 * p + 9])).collect();
    let mut dn = vec![0.0; n];
    for i in 0..n {
        for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
            if a.col[p] as usize == i {
                dn[i] = nrm[p];
            }
        }
    }
    let theta = THETA;
    let strong = |i: usize, p: usize| -> bool {
        let j = a.col[p] as usize;
        j != i && nrm[p] > 0.0 && nrm[p] >= theta * (dn[i] * dn[j]).sqrt()
    };
    const NONE: u32 = u32::MAX;
    let mut agg = vec![NONE; n];
    let mut na = 0u32;
    // pass 1: seed aggregates from nodes whose strong neighbourhood is entirely unaggregated
    for i in 0..n {
        if agg[i] != NONE {
            continue;
        }
        let rng = a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize;
        let mut any = false;
        let mut ok = true;
        for p in rng.clone() {
            if strong(i, p) {
                any = true;
                if agg[a.col[p] as usize] != NONE {
                    ok = false;
                    break;
                }
            }
        }
        if any && ok {
            agg[i] = na;
            for p in rng {
                if strong(i, p) {
                    agg[a.col[p] as usize] = na;
                }
            }
            na += 1;
        }
    }
    // pass 2: attach to the strongest aggregated neighbour
    let snapshot = agg.clone();
    for i in 0..n {
        if agg[i] != NONE {
            continue;
        }
        let mut best = (0.0, NONE);
        for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
            if strong(i, p) {
                let g = snapshot[a.col[p] as usize];
                if g != NONE && nrm[p] > best.0 {
                    best = (nrm[p], g);
                }
            }
        }
        agg[i] = best.1;
    }
    // pass 3: leftovers with strong neighbours group among themselves
    for i in 0..n {
        if agg[i] != NONE {
            continue;
        }
        let mut seeded = false;
        for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
            if strong(i, p) {
                let j = a.col[p] as usize;
                if agg[j] == NONE {
                    if !seeded {
                        agg[i] = na;
                        seeded = true;
                        na += 1;
                    }
                    agg[j] = agg[i];
                }
            }
        }
    }
    (agg, na as usize)
}

/// Spectral radius estimate of `D^-1 A` by power iteration.
fn rho_dinv_a(a: &Bsr, dinv: &[B3]) -> f64 {
    let n3 = 3 * a.n;
    let mut x: Vec<f64> = (0..n3).map(|i| 1.0 + ((i.wrapping_mul(2654435761)) % 1000) as f64 * 1e-3).collect();
    let nx0 = frob(&x);
    x.iter_mut().for_each(|v| *v /= nx0);
    let mut y = vec![0.0; n3];
    let mut lam = 1.0;
    for _ in 0..15 {
        a.matvec(&x, &mut y, 1);
        for (i, d) in dinv.iter().enumerate() {
            let (v0, v1, v2) = (y[3 * i], y[3 * i + 1], y[3 * i + 2]);
            x[3 * i] = d[0] * v0 + d[1] * v1 + d[2] * v2;
            x[3 * i + 1] = d[3] * v0 + d[4] * v1 + d[5] * v2;
            x[3 * i + 2] = d[6] * v0 + d[7] * v1 + d[8] * v2;
        }
        let nx = frob(&x);
        if nx == 0.0 || !nx.is_finite() {
            return 1.0;
        }
        lam = nx; // |D^-1 A x| for unit x
        let inv = 1.0 / nx;
        x.iter_mut().for_each(|v| *v *= inv);
    }
    lam
}

fn cholesky(a: &Bsr) -> Option<(Vec<f64>, usize)> {
    let n = 3 * a.n;
    let mut m = vec![0.0; n * n];
    for i in 0..a.n {
        for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
            let j = a.col[p] as usize;
            for r in 0..3 {
                for s in 0..3 {
                    m[(3 * i + r) * n + 3 * j + s] += a.val[9 * p + 3 * r + s];
                }
            }
        }
    }
    let mx = (0..n).map(|i| m[i * n + i]).fold(0.0, f64::max);
    if mx <= 0.0 || !mx.is_finite() {
        return None;
    }
    for i in 0..n {
        if m[i * n + i] <= 1e-13 * mx {
            for j in 0..n {
                m[i * n + j] = 0.0;
                m[j * n + i] = 0.0;
            }
            m[i * n + i] = mx;
        }
    }
    for i in 0..n {
        m[i * n + i] += 1e-10 * mx;
    }
    for j in 0..n {
        let mut d = m[j * n + j];
        for k in 0..j {
            d -= m[j * n + k] * m[j * n + k];
        }
        if d <= 1e-14 * mx || !d.is_finite() {
            return None;
        }
        let d = d.sqrt();
        m[j * n + j] = d;
        for i in j + 1..n {
            let mut s = m[i * n + j];
            for k in 0..j {
                s -= m[i * n + k] * m[j * n + k];
            }
            m[i * n + j] = s / d;
        }
    }
    Some((m, n))
}

impl Amg {
    /// Build the hierarchy for the constrained operator. `None` if the setup is not usable.
    pub fn build(op: &TetOp<'_>, fixed: &[bool]) -> Option<Amg> {
        let k = op.k;
        let n = k.n;
        // effective matrix: penalty added, fixed dofs decoupled with a scaled identity
        let mut a = Bsr { n, row_ptr: k.row_ptr.clone(), col: k.col.clone(), val: k.val.clone(), xyz: k.xyz.clone() };
        let mut diag_sum = 0.0;
        let mut diag_cnt = 0usize;
        for i in 0..n {
            for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
                if a.col[p] as usize == i {
                    for c in 0..3 {
                        if !fixed[3 * i + c] {
                            diag_sum += a.val[9 * p + 4 * c];
                            diag_cnt += 1;
                        }
                    }
                }
            }
        }
        if diag_cnt == 0 {
            return None;
        }
        let scale = diag_sum / diag_cnt as f64;
        for &(nd, d) in &op.radial {
            let i = nd as usize;
            for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
                if a.col[p] as usize == i {
                    for r in 0..3 {
                        for s in 0..3 {
                            a.val[9 * p + 3 * r + s] += op.radial_k * d[r] * d[s];
                        }
                    }
                }
            }
        }
        for i in 0..n {
            for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
                let j = a.col[p] as usize;
                for r in 0..3 {
                    for s in 0..3 {
                        if fixed[3 * i + r] || fixed[3 * j + s] {
                            a.val[9 * p + 3 * r + s] = if i == j && r == s { scale } else { 0.0 };
                        }
                    }
                }
            }
        }
        let mut fixed_rows: Vec<bool> = fixed.to_vec();
        let mut levels: Vec<Level> = Vec::new();
        let mut cur = a;
        // Rigid-body (translation + rotation) coarse space when coordinates are known: from the
        // first coarse level on, every aggregate owns a (translation, rotation) pair of 3-dof nodes.
        let use_rot = cur.xyz.len() == cur.n;
        let mut paired = false;
        let mut uxyz: Vec<[f64; 3]> = if use_rot { cur.xyz.clone() } else { Vec::new() };
        let mut uscale: Vec<f64> = Vec::new();
        while 3 * cur.n > COARSE_DOFS && levels.len() < MAX_LEVELS {
            // aggregation graph: the translation nodes only when paired
            let nu = if paired { cur.n / 2 } else { cur.n };
            let (agg_u, na) = if paired {
                let mut rp = vec![0u32; nu + 1];
                let mut col = Vec::new();
                let mut val = Vec::new();
                for u in 0..nu {
                    let i = 2 * u;
                    for q in cur.row_ptr[i] as usize..cur.row_ptr[i + 1] as usize {
                        let c = cur.col[q] as usize;
                        if c % 2 == 0 {
                            col.push((c / 2) as u32);
                            val.extend_from_slice(&cur.val[9 * q..9 * q + 9]);
                        }
                    }
                    rp[u + 1] = col.len() as u32;
                }
                aggregate(&Bsr { n: nu, row_ptr: rp, col, val, xyz: Vec::new() })
            } else {
                aggregate(&cur)
            };
            if na == 0 {
                break;
            }
            let nc = if use_rot { 2 * na } else { na };
            if nc * 10 > cur.n * 9 {
                break;
            }
            // centroids and length scales per aggregate
            let mut cen = vec![[0.0f64; 3]; na];
            let mut rsc = vec![1.0f64; na];
            if use_rot {
                let mut cnt = vec![0usize; na];
                for u in 0..nu {
                    if agg_u[u] != u32::MAX {
                        let g = agg_u[u] as usize;
                        cnt[g] += 1;
                        for c in 0..3 {
                            cen[g][c] += uxyz[u][c];
                        }
                    }
                }
                for g in 0..na {
                    for c in 0..3 {
                        cen[g][c] /= cnt[g].max(1) as f64;
                    }
                    rsc[g] = 0.0;
                }
                for u in 0..nu {
                    if agg_u[u] != u32::MAX {
                        let g = agg_u[u] as usize;
                        rsc[g] += (0..3).map(|c| (uxyz[u][c] - cen[g][c]).powi(2)).sum::<f64>();
                    }
                }
                for g in 0..na {
                    rsc[g] = (rsc[g] / cnt[g].max(1) as f64).sqrt().max(1e-12);
                }
            }
            // tentative prolongator
            let ident = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
            let mut row_ptr = vec![0u32; cur.n + 1];
            let mut col = Vec::new();
            let mut val = Vec::new();
            for i in 0..cur.n {
                let u = if paired { i / 2 } else { i };
                if agg_u[u] != u32::MAX {
                    let g = agg_u[u] as usize;
                    if !use_rot {
                        col.push(g as u32);
                        val.extend_from_slice(&ident);
                    } else if !paired || i % 2 == 0 {
                        col.push(2 * g as u32);
                        val.extend_from_slice(&ident);
                        let r = [
                            (uxyz[u][0] - cen[g][0]) / rsc[g],
                            (uxyz[u][1] - cen[g][1]) / rsc[g],
                            (uxyz[u][2] - cen[g][2]) / rsc[g],
                        ];
                        col.push(2 * g as u32 + 1);
                        val.extend_from_slice(&[0.0, r[2], -r[1], -r[2], 0.0, r[0], r[1], -r[0], 0.0]);
                    } else {
                        let f = uscale[u] / rsc[g];
                        col.push(2 * g as u32 + 1);
                        val.extend_from_slice(&[f, 0.0, 0.0, 0.0, f, 0.0, 0.0, 0.0, f]);
                    }
                }
                row_ptr[i + 1] = col.len() as u32;
            }
            let pt = Bsr { n: cur.n, row_ptr, col, val, xyz: Vec::new() };
            let dinv = diag_inverse(&cur);
            let rho = rho_dinv_a(&cur, &dinv) * 1.1;
            let omega = 4.0 / (3.0 * rho.max(1e-300));
            // S = I - omega D^-1 A, P = S Pt
            let mut s = Bsr { n: cur.n, row_ptr: cur.row_ptr.clone(), col: cur.col.clone(), val: cur.val.clone(), xyz: Vec::new() };
            for i in 0..cur.n {
                for p in s.row_ptr[i] as usize..s.row_ptr[i + 1] as usize {
                    let blk: B3 = cur.val[9 * p..9 * p + 9].try_into().expect("9-entry block");
                    let mut m = mul3(&dinv[i], &blk);
                    for t in m.iter_mut() {
                        *t *= -omega;
                    }
                    if s.col[p] as usize == i {
                        m[0] += 1.0;
                        m[4] += 1.0;
                        m[8] += 1.0;
                    }
                    s.val[9 * p..9 * p + 9].copy_from_slice(&m);
                }
            }
            let mut p = spgemm(&s, &pt, nc);
            drop(s);
            // constrained dofs get no coarse correction
            for i in 0..p.n {
                for q in p.row_ptr[i] as usize..p.row_ptr[i + 1] as usize {
                    for r in 0..3 {
                        if fixed_rows[3 * i + r] {
                            for c in 0..3 {
                                p.val[9 * q + 3 * r + c] = 0.0;
                            }
                        }
                    }
                }
            }
            let r = transpose(&p, nc);
            let ap = spgemm(&cur, &p, nc);
            let ac = spgemm(&r, &ap, nc);
            drop(ap);
            // coarse levels carry no explicit fixed dofs (their rows are simply empty/decoupled)
            fixed_rows = vec![false; 3 * nc];
            levels.push(Level { a: cur, dinv, p, r });
            cur = ac;
            if use_rot {
                paired = true;
                uxyz = cen;
                uscale = rsc;
            }
        }
        if 3 * cur.n > MAX_COARSE_DOFS {
            return None;
        }
        let (chol, cn) = cholesky(&cur)?;
        Some(Amg { levels, coarse_a: cur, chol, cn, threads: op.threads })
    }

    pub fn n_levels(&self) -> usize {
        self.levels.len() + 1
    }

    pub fn workspace(&self) -> Workspace {
        let mut sizes: Vec<usize> = self.levels.iter().map(|l| 3 * l.a.n).collect();
        sizes.push(3 * self.coarse_a.n);
        Workspace {
            b: sizes.iter().map(|&s| vec![0.0; s]).collect(),
            x: sizes.iter().map(|&s| vec![0.0; s]).collect(),
            r: sizes.iter().map(|&s| vec![0.0; s]).collect(),
            cb: vec![0.0; self.cn],
        }
    }

    /// `z = M^-1 r` (one V-cycle from a zero initial guess).
    pub fn apply(&self, r: &[f64], z: &mut [f64], ws: &mut Workspace) {
        ws.b[0].copy_from_slice(r);
        self.cycle(0, ws);
        z.copy_from_slice(&ws.x[0]);
    }

    fn cycle(&self, l: usize, ws: &mut Workspace) {
        if l == self.levels.len() {
            let n = self.cn;
            let (m, y) = (&self.chol, &mut ws.cb);
            y.copy_from_slice(&ws.b[l]);
            for i in 0..n {
                let mut s = y[i];
                for k in 0..i {
                    s -= m[i * n + k] * y[k];
                }
                y[i] = s / m[i * n + i];
            }
            for i in (0..n).rev() {
                let mut s = y[i];
                for k in i + 1..n {
                    s -= m[k * n + i] * y[k];
                }
                y[i] = s / m[i * n + i];
            }
            ws.x[l].copy_from_slice(y);
            return;
        }
        let lv = &self.levels[l];
        ws.x[l].iter_mut().for_each(|v| *v = 0.0);
        gs_sweep(&lv.a, &lv.dinv, &ws.b[l], &mut ws.x[l], true);
        {
            let (x, rr, b) = (&ws.x[l], &mut ws.r[l], &ws.b[l]);
            lv.a.matvec(x, rr, self.threads);
            for (ri, bi) in rr.iter_mut().zip(b.iter()) {
                *ri = bi - *ri;
            }
        }
        {
            let (_, hi) = ws.b.split_at_mut(l + 1);
            lv.r.matvec(&ws.r[l], &mut hi[0], self.threads);
        }
        self.cycle(l + 1, ws);
        {
            let (xl, xh) = ws.x.split_at_mut(l + 1);
            let tmp = &mut ws.r[l];
            lv.p.matvec(&xh[0], tmp, self.threads);
            for (xi, ti) in xl[l].iter_mut().zip(tmp.iter()) {
                *xi += ti;
            }
        }
        gs_sweep(&lv.a, &lv.dinv, &ws.b[l], &mut ws.x[l], false);
    }
}

/// One block Gauss-Seidel sweep (`forward` or backward) on `A x = b`.
fn gs_sweep(a: &Bsr, dinv: &[B3], b: &[f64], x: &mut [f64], forward: bool) {
    let mut row = |i: usize| {
        let (mut s0, mut s1, mut s2) = (0.0, 0.0, 0.0);
        for p in a.row_ptr[i] as usize..a.row_ptr[i + 1] as usize {
            let c = a.col[p] as usize;
            let v = &a.val[9 * p..9 * p + 9];
            let (x0, x1, x2) = (x[3 * c], x[3 * c + 1], x[3 * c + 2]);
            s0 += v[0] * x0 + v[1] * x1 + v[2] * x2;
            s1 += v[3] * x0 + v[4] * x1 + v[5] * x2;
            s2 += v[6] * x0 + v[7] * x1 + v[8] * x2;
        }
        let (r0, r1, r2) = (b[3 * i] - s0, b[3 * i + 1] - s1, b[3 * i + 2] - s2);
        let d = &dinv[i];
        x[3 * i] += d[0] * r0 + d[1] * r1 + d[2] * r2;
        x[3 * i + 1] += d[3] * r0 + d[4] * r1 + d[5] * r2;
        x[3 * i + 2] += d[6] * r0 + d[7] * r1 + d[8] * r2;
    };
    if forward {
        for i in 0..a.n {
            row(i);
        }
    } else {
        for i in (0..a.n).rev() {
            row(i);
        }
    }
}
