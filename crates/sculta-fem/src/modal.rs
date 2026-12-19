//! Modal analysis: the lowest eigenpairs of `K φ = λ M φ` (`λ = ω²`) with a lumped (diagonal) mass matrix.
//!
//! Block LOBPCG (Knyazev) on the free DOFs. The preconditioner is the geometric multigrid V-cycle of the
//! static solver (or Jacobi), so the cost is a few dozen preconditioner applications per mode instead of
//! the hundreds of full CG solves that shifted inverse iteration would need. Singular `K` (free rigid
//! modes, e.g. radial-only supports leave a rotation about Z) is harmless: LOBPCG never inverts `K`, and
//! rigid modes simply converge to `λ ≈ 0` and are reported as such.
//!
//! Vector blocks are stored row-major (`n × s`, one row per DOF) so that the dense kernels (Gram matrices,
//! block-times-small-matrix) split into disjoint row ranges and run on the same worker threads as the
//! matvec.

use crate::multigrid::Multigrid;
use crate::solver::{default_threads, HexOperator};

/// Row-major block of `s` column vectors of length `n`.
#[derive(Clone)]
struct Block {
    n: usize,
    s: usize,
    d: Vec<f64>,
}

const PAR_MIN_WORK: usize = 400_000;

fn threads_for(n: usize, s: usize) -> usize {
    if n * s.max(1) < PAR_MIN_WORK {
        1
    } else {
        default_threads().max(1)
    }
}

impl Block {
    fn zeros(n: usize, s: usize) -> Block {
        Block { n, s, d: vec![0.0; n * s] }
    }

    fn from_cols(cols: &[Vec<f64>], n: usize) -> Block {
        let s = cols.len();
        let mut b = Block::zeros(n, s);
        for (j, c) in cols.iter().enumerate() {
            for (i, ci) in c.iter().enumerate().take(n) {
                b.d[i * s + j] = *ci;
            }
        }
        b
    }

    fn col(&self, j: usize) -> Vec<f64> {
        (0..self.n).map(|i| self.d[i * self.s + j]).collect()
    }

    /// Columns `idx` as a new block.
    fn select(&self, idx: &[usize]) -> Block {
        let mut b = Block::zeros(self.n, idx.len());
        for i in 0..self.n {
            for (k, &j) in idx.iter().enumerate() {
                b.d[i * idx.len() + k] = self.d[i * self.s + j];
            }
        }
        b
    }

    fn hcat(parts: &[&Block]) -> Block {
        let n = parts[0].n;
        let s: usize = parts.iter().map(|p| p.s).sum();
        let mut b = Block::zeros(n, s);
        for i in 0..n {
            let mut o = 0;
            for p in parts {
                b.d[i * s + o..i * s + o + p.s].copy_from_slice(&p.d[i * p.s..(i + 1) * p.s]);
                o += p.s;
            }
        }
        b
    }
}

/// `A^T diag(w) B` (`sa × sb`, row-major); `w = None` is the plain product.
fn gram(a: &Block, b: &Block, w: Option<&[f64]>) -> Vec<f64> {
    let (sa, sb, n) = (a.s, b.s, a.n);
    let nt = threads_for(n, sa.max(sb));
    let part = |lo: usize, hi: usize| -> Vec<f64> {
        let mut g = vec![0.0; sa * sb];
        for i in lo..hi {
            let wi = w.map_or(1.0, |w| w[i]);
            if wi == 0.0 {
                continue;
            }
            let ra = &a.d[i * sa..(i + 1) * sa];
            let rb = &b.d[i * sb..(i + 1) * sb];
            for (p, &x) in ra.iter().enumerate() {
                let xw = wi * x;
                let row = &mut g[p * sb..(p + 1) * sb];
                for (gq, &y) in row.iter_mut().zip(rb.iter()) {
                    *gq += xw * y;
                }
            }
        }
        g
    };
    if nt <= 1 {
        return part(0, n);
    }
    let chunk = n.div_ceil(nt);
    let mut total = vec![0.0; sa * sb];
    std::thread::scope(|sc| {
        let handles: Vec<_> = (0..nt)
            .map(|t| {
                let (lo, hi) = (t * chunk, ((t + 1) * chunk).min(n));
                let part = &part;
                sc.spawn(move || if lo < hi { part(lo, hi) } else { vec![0.0; sa * sb] })
            })
            .collect();
        for h in handles {
            if let Ok(g) = h.join() {
                for (t, v) in total.iter_mut().zip(g) {
                    *t += v;
                }
            }
        }
    });
    total
}

/// `A · T` with `T` an `a.s × k` row-major matrix.
fn mul(a: &Block, t: &[f64], k: usize) -> Block {
    let (n, s) = (a.n, a.s);
    let mut out = Block::zeros(n, k);
    if k == 0 {
        return out;
    }
    let nt = threads_for(n, s.max(k));
    let work = |first: usize, dst: &mut [f64]| {
        for (li, orow) in dst.chunks_exact_mut(k).enumerate() {
            let arow = &a.d[(first + li) * s..(first + li + 1) * s];
            for (p, &x) in arow.iter().enumerate() {
                if x == 0.0 {
                    continue;
                }
                let trow = &t[p * k..(p + 1) * k];
                for (o, &tv) in orow.iter_mut().zip(trow.iter()) {
                    *o += x * tv;
                }
            }
        }
    };
    if nt <= 1 {
        work(0, &mut out.d);
    } else {
        let chunk = n.div_ceil(nt);
        std::thread::scope(|sc| {
            for (ci, dst) in out.d.chunks_mut(chunk * k).enumerate() {
                let work = &work;
                sc.spawn(move || work(ci * chunk, dst));
            }
        });
    }
    out
}

/// Eigen-decomposition of a small symmetric matrix by cyclic Jacobi rotations. Returns eigenvalues in
/// ascending order and the matching eigenvectors as the columns of the row-major `n × n` matrix.
pub fn sym_eig(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut m = a.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _sweep in 0..60 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..n {
            diag += m[i * n + i] * m[i * n + i];
            for j in 0..i {
                off += m[i * n + j] * m[i * n + j];
            }
        }
        if off <= 1e-30 * diag.max(1e-300) {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = m[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (m[q * n + q] - m[p * n + p]) / (2.0 * apq);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (kp, kq) = (m[k * n + p], m[k * n + q]);
                    m[k * n + p] = c * kp - s * kq;
                    m[k * n + q] = s * kp + c * kq;
                }
                for k in 0..n {
                    let (pk, qk) = (m[p * n + k], m[q * n + k]);
                    m[p * n + k] = c * pk - s * qk;
                    m[q * n + k] = s * pk + c * qk;
                }
                for k in 0..n {
                    let (kp, kq) = (v[k * n + p], v[k * n + q]);
                    v[k * n + p] = c * kp - s * kq;
                    v[k * n + q] = s * kp + c * kq;
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| m[i * n + i].total_cmp(&m[j * n + j]));
    let vals: Vec<f64> = order.iter().map(|&i| m[i * n + i]).collect();
    let mut vecs = vec![0.0; n * n];
    for (newj, &oldj) in order.iter().enumerate() {
        for k in 0..n {
            vecs[k * n + newj] = v[k * n + oldj];
        }
    }
    (vals, vecs)
}

/// SVQB: coefficients `T` (`s × k`) such that `S T` is `M`-orthonormal, dropping (near-)dependent directions.
fn svqb_coeffs(b: &[f64], s: usize) -> (Vec<f64>, usize) {
    let d: Vec<f64> = (0..s).map(|i| if b[i * s + i] > 1e-300 { 1.0 / b[i * s + i].sqrt() } else { 0.0 }).collect();
    let mut bh = vec![0.0; s * s];
    for i in 0..s {
        for j in 0..s {
            bh[i * s + j] = d[i] * b[i * s + j] * d[j];
        }
    }
    let (lam, q) = sym_eig(&bh, s);
    let lmax = lam.iter().cloned().fold(0.0, f64::max);
    let keep: Vec<usize> = (0..s).filter(|&j| lam[j] > 1e-9 * lmax && lmax > 0.0).collect();
    let k = keep.len();
    let mut t = vec![0.0; s * k];
    for (c, &j) in keep.iter().enumerate() {
        let sc = 1.0 / lam[j].sqrt();
        for i in 0..s {
            t[i * k + c] = d[i] * q[i * s + j] * sc;
        }
    }
    (t, k)
}

fn matmul_small(a: &[f64], ar: usize, ac: usize, b: &[f64], bc: usize) -> Vec<f64> {
    let mut c = vec![0.0; ar * bc];
    for i in 0..ar {
        for p in 0..ac {
            let x = a[i * ac + p];
            if x == 0.0 {
                continue;
            }
            for j in 0..bc {
                c[i * bc + j] += x * b[p * bc + j];
            }
        }
    }
    c
}

fn symmetrize(a: &mut [f64], n: usize) {
    for i in 0..n {
        for j in 0..i {
            let m = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = m;
            a[j * n + i] = m;
        }
    }
}

/// Raw LOBPCG output.
pub struct RawModes {
    /// Eigenvalues `λ = ω²` (rad²/s²), ascending.
    pub lambda: Vec<f64>,
    /// `M`-orthonormal eigenvectors (`φᵀ M φ = 1`, SI units), full DOF length, zero on constrained DOFs.
    pub shapes: Vec<Vec<f64>>,
    pub iterations: usize,
    /// All of the first `n_conv` modes met the tolerance.
    pub converged: bool,
    /// Largest relative residual among the first `n_conv` modes at the last check.
    pub residual: f64,
}

/// Lowest `p` eigenpairs of the free-DOF problem. The first `n_conv` must converge to `tol`; the rest of the
/// block only speeds convergence up (guard vectors).
#[expect(clippy::too_many_arguments, reason = "mirrors the solver inputs; bundling them would only add a struct")]
pub fn lobpcg(
    op: &HexOperator<'_>,
    mg: Option<&Multigrid>,
    fixed: &[bool],
    mass: &[f64],
    p: usize,
    n_conv: usize,
    tol: f64,
    max_iter: usize,
) -> RawModes {
    let n = op.n_dofs;
    let diag = op.diagonal();
    let inv_d: Vec<f64> = (0..n).map(|i| if fixed[i] || diag[i] <= 0.0 { 0.0 } else { 1.0 / diag[i] }).collect();
    let mask = |v: &mut [f64]| {
        for (x, &f) in v.iter_mut().zip(fixed.iter()) {
            if f {
                *x = 0.0;
            }
        }
    };
    let precond = |r: &[f64]| -> Vec<f64> {
        let mut z = vec![0.0; n];
        match mg {
            Some(m) => m.apply(op, r, &mut z),
            None => {
                for i in 0..n {
                    z[i] = r[i] * inv_d[i];
                }
            }
        }
        mask(&mut z);
        z
    };
    let kmul = |x: &[f64]| -> Vec<f64> {
        let mut y = vec![0.0; n];
        op.apply(x, &mut y);
        mask(&mut y);
        y
    };
    let n_free = fixed.iter().filter(|&&f| !f).count();
    let p = p.min(n_free / 3).max(1);
    let n_conv = n_conv.min(p);

    // Initial block: smooth (preconditioned) deterministic pseudo-random vectors.
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    let mut cols = Vec::with_capacity(p);
    for _ in 0..p {
        let mut r = vec![0.0; n];
        for x in r.iter_mut() {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *x = ((seed >> 33) as f64 / (1u64 << 31) as f64) - 0.5;
        }
        mask(&mut r);
        cols.push(precond(&r));
    }
    let x0 = Block::from_cols(&cols, n);
    drop(cols);
    // M-orthonormalise, then Rayleigh-Ritz.
    let (t, k) = svqb_coeffs(&gram(&x0, &x0, Some(mass)), p);
    let mut x = mul(&x0, &t, k);
    let kcols: Vec<Vec<f64>> = (0..k).map(|j| kmul(&x.col(j))).collect();
    let mut kx = Block::from_cols(&kcols, n);
    drop(kcols);
    let mut a = gram(&x, &kx, None);
    symmetrize(&mut a, k);
    let (theta, c) = sym_eig(&a, k);
    x = mul(&x, &c, k);
    kx = mul(&kx, &c, k);
    let mut lam = theta;
    let mut pb = Block::zeros(n, 0);
    let mut kp = Block::zeros(n, 0);
    let mut iterations = 0;
    let mut worst = f64::INFINITY;
    let mut converged = false;
    for it in 1..=max_iter {
        iterations = it;
        let kc = x.s;
        // Residuals r_j = K x_j − λ_j M x_j, scaled by the larger of ‖K x_j‖ and ‖λ_j M x_j‖ (with a floor
        // so that a rigid mode, where both are ~0, still has a finite target).
        let lam_ref = lam[..n_conv.min(kc)].iter().cloned().fold(0.0, f64::max);
        let mut r_cols: Vec<Vec<f64>> = Vec::with_capacity(kc);
        let mut res = vec![0.0; kc];
        worst = 0.0;
        for j in 0..kc {
            let (xj, kxj) = (x.col(j), kx.col(j));
            let mut r = vec![0.0; n];
            let (mut rn, mut kn, mut mn) = (0.0, 0.0, 0.0);
            for i in 0..n {
                let mx = mass[i] * xj[i];
                r[i] = kxj[i] - lam[j] * mx;
                rn += r[i] * r[i];
                kn += kxj[i] * kxj[i];
                mn += mx * mx;
            }
            // A rigid-body mode (eigenvalue 0 up to round-off, e.g. a free rotation about the shaft axis) has no
            // meaningful relative residual: its Rayleigh quotient wanders around 0 and the generic floor can never
            // be met. It counts as converged once `K x` is small against the elastic scale `lam_ref`.
            let rigid_like = lam[j].abs() <= 1e-5 * lam_ref;
            let scale = if rigid_like {
                lam_ref * mn.sqrt()
            } else {
                kn.sqrt().max(lam[j].abs() * mn.sqrt()).max(1e-3 * lam_ref * mn.sqrt())
            }
            .max(1e-300);
            res[j] = rn.sqrt() / scale;
            if j < n_conv {
                worst = worst.max(res[j]);
            }
            r_cols.push(r);
        }
        if (0..n_conv.min(kc)).all(|j| res[j] <= tol) {
            converged = true;
            break;
        }
        let active: Vec<usize> = (0..kc).filter(|&j| res[j] > tol * 0.1).collect();
        let w_cols: Vec<Vec<f64>> = active.iter().map(|&j| precond(&r_cols[j])).collect();
        drop(r_cols);
        let kw_cols: Vec<Vec<f64>> = w_cols.iter().map(|w| kmul(w)).collect();
        let w = Block::from_cols(&w_cols, n);
        let kw = Block::from_cols(&kw_cols, n);
        drop((w_cols, kw_cols));
        // Previous search directions of the active vectors only.
        let (p_act, kp_act) =
            if pb.s == kc { (pb.select(&active), kp.select(&active)) } else { (Block::zeros(n, 0), Block::zeros(n, 0)) };
        let s_blk = Block::hcat(&[&x, &w, &p_act]);
        let ks_blk = Block::hcat(&[&kx, &kw, &kp_act]);
        let s = s_blk.s;
        let (t, k2) = svqb_coeffs(&gram(&s_blk, &s_blk, Some(mass)), s);
        if k2 < kc {
            break;
        }
        // Reduced matrix in the orthonormal basis: Tᵀ (SᵀKS) T.
        let mut sks = gram(&s_blk, &ks_blk, None);
        symmetrize(&mut sks, s);
        let mut tt = vec![0.0; k2 * s];
        for i in 0..s {
            for j in 0..k2 {
                tt[j * s + i] = t[i * k2 + j];
            }
        }
        let mut a2 = matmul_small(&matmul_small(&tt, k2, s, &sks, s), k2, s, &t, k2);
        symmetrize(&mut a2, k2);
        let (theta, cvec) = sym_eig(&a2, k2);
        // Coefficients of the new Ritz vectors w.r.t. the raw basis S: G = T · C[:, :kc].
        let mut cp = vec![0.0; k2 * kc];
        for i in 0..k2 {
            for j in 0..kc {
                cp[i * kc + j] = cvec[i * k2 + j];
            }
        }
        let g = matmul_small(&t, s, k2, &cp, kc);
        x = mul(&s_blk, &g, kc);
        kx = mul(&ks_blk, &g, kc);
        // New search directions: the W and P parts of the update only.
        let g_wp = &g[kc * kc..];
        let wp = Block::hcat(&[&w, &p_act]);
        let kwp = Block::hcat(&[&kw, &kp_act]);
        pb = mul(&wp, g_wp, kc);
        kp = mul(&kwp, g_wp, kc);
        lam = theta[..kc].to_vec();
    }
    let shapes: Vec<Vec<f64>> = (0..x.s).map(|j| x.col(j)).collect();
    RawModes { lambda: lam, shapes, iterations, converged, residual: worst }
}

/// One reported mode.
#[derive(Debug, Clone, serde::Serialize)]
pub struct ModeInfo {
    /// 1-based number in the reported list (rigid-body modes first).
    pub index: usize,
    pub freq_hz: f64,
    /// Free rigid-body motion (frequency ≈ 0), reported instead of failing.
    pub rigid: bool,
    /// Effective modal mass as a fraction of the total mass per global axis (x, y, z).
    pub eff_mass: [f64; 3],
    /// Share of the kinetic energy per axis (x, y, z; sums to 1).
    pub kinetic: [f64; 3],
    /// Axis of the dominant displacement (`x`, `y` or `z`).
    pub dir: char,
    /// `bending`, `axial`, `twist about X`, `motion` (compact parts) or `rigid`.
    pub kind: String,
    /// Relative residual `‖Kφ − λMφ‖ / scale` at the last check.
    pub residual: f64,
}

pub struct ModalInput<'a> {
    pub op: &'a HexOperator<'a>,
    pub mg: Option<&'a Multigrid>,
    pub fixed: &'a [bool],
    /// Lumped mass per DOF (kg), 3 equal entries per node (all nodes, also the fixed ones).
    pub mass: &'a [f64],
    /// Node positions in metres (compact node order).
    pub pos: &'a [[f64; 3]],
    pub n_modes: usize,
    /// Rigid-body modes to expect on top of `n_modes` (6 free body, 1 radial-only supports, else 0).
    pub rigid_hint: usize,
    pub tol: f64,
    pub max_iter: usize,
}

pub struct ModalOutput {
    pub modes: Vec<ModeInfo>,
    /// `M`-normalised mode shapes (SI), same order as `modes`.
    pub shapes: Vec<Vec<f64>>,
    pub iterations: usize,
    pub converged: bool,
    pub residual: f64,
    pub total_mass_kg: f64,
}

/// Lowest `n_modes` elastic modes (plus any rigid-body modes found) with effective masses and directions.
pub fn compute(inp: &ModalInput<'_>) -> ModalOutput {
    let n_nodes = inp.pos.len();
    let guard = 3.max(inp.n_modes / 2);
    let want = inp.n_modes + inp.rigid_hint;
    let raw = lobpcg(inp.op, inp.mg, inp.fixed, inp.mass, want + guard, want, inp.tol, inp.max_iter);
    let nm = raw.lambda.len();
    // Rigid-body modes: eigenvalue negligible against the highest converged one.
    let lam_top = raw.lambda[(want.min(nm)).saturating_sub(1)].max(0.0);
    let rigid: Vec<bool> = raw.lambda.iter().map(|&l| l <= 1e-5 * lam_top).collect();
    let mut order: Vec<usize> = (0..nm).filter(|&i| rigid[i]).collect();
    order.extend((0..nm).filter(|&i| !rigid[i]).take(inp.n_modes));

    let total: f64 = (0..n_nodes).map(|n| inp.mass[3 * n]).sum();
    let mut c = [0.0; 3];
    for n in 0..n_nodes {
        for (a, ca) in c.iter_mut().enumerate() {
            *ca += inp.mass[3 * n] * inp.pos[n][a];
        }
    }
    if total > 0.0 {
        for v in c.iter_mut() {
            *v /= total;
        }
    }
    // Rigid rotations about the centroid.
    let rot = |n: usize, a: usize| -> [f64; 3] {
        let d = [inp.pos[n][0] - c[0], inp.pos[n][1] - c[1], inp.pos[n][2] - c[2]];
        match a {
            0 => [0.0, -d[2], d[1]],
            1 => [d[2], 0.0, -d[0]],
            _ => [-d[1], d[0], 0.0],
        }
    };
    let mut inertia = [0.0; 3];
    for n in 0..n_nodes {
        for (a, ia) in inertia.iter_mut().enumerate() {
            let r = rot(n, a);
            *ia += inp.mass[3 * n] * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
        }
    }
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    for p in inp.pos {
        for a in 0..3 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    let ext = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let long = (0..3).max_by(|&a, &b| ext[a].total_cmp(&ext[b])).unwrap_or(2);
    let mid = ext[long];
    let second = (0..3).filter(|&a| a != long).map(|a| ext[a]).fold(0.0, f64::max);
    let slender = second > 0.0 && mid / second >= 1.8;
    let axis_name = ['X', 'Y', 'Z'];

    let mut modes = Vec::with_capacity(order.len());
    let mut shapes = Vec::with_capacity(order.len());
    for (k, &i) in order.iter().enumerate() {
        let phi = &raw.shapes[i];
        let (mut gamma, mut kin, mut theta) = ([0.0; 3], [0.0; 3], [0.0; 3]);
        for n in 0..n_nodes {
            let m = inp.mass[3 * n];
            let u = [phi[3 * n], phi[3 * n + 1], phi[3 * n + 2]];
            for a in 0..3 {
                gamma[a] += m * u[a];
                kin[a] += m * u[a] * u[a];
                let r = rot(n, a);
                theta[a] += m * (u[0] * r[0] + u[1] * r[1] + u[2] * r[2]);
            }
        }
        let eff: [f64; 3] = std::array::from_fn(|a| if total > 0.0 { gamma[a] * gamma[a] / total } else { 0.0 });
        let kin_sum: f64 = kin.iter().sum::<f64>().max(1e-300);
        let kinetic: [f64; 3] = std::array::from_fn(|a| kin[a] / kin_sum);
        let crot: [f64; 3] = std::array::from_fn(|a| if inertia[a] > 0.0 { theta[a] * theta[a] / inertia[a] } else { 0.0 });
        let dir_i = (0..3).max_by(|&a, &b| kinetic[a].total_cmp(&kinetic[b])).unwrap_or(0);
        let rot_i = (0..3).max_by(|&a, &b| crot[a].total_cmp(&crot[b])).unwrap_or(0);
        let max_eff = eff.iter().cloned().fold(0.0, f64::max);
        let is_rigid = rigid[i];
        let kind = if is_rigid {
            "rigid".to_string()
        } else if crot[rot_i] > 0.3 && max_eff < 0.15 {
            format!("twist about {}", axis_name[rot_i])
        } else if !slender {
            "motion".to_string()
        } else if dir_i == long {
            "axial".to_string()
        } else {
            "bending".to_string()
        };
        modes.push(ModeInfo {
            index: k + 1,
            freq_hz: raw.lambda[i].max(0.0).sqrt() / (2.0 * std::f64::consts::PI),
            rigid: is_rigid,
            eff_mass: eff,
            kinetic,
            dir: ['x', 'y', 'z'][dir_i],
            kind,
            residual: raw.residual,
        });
        shapes.push(phi.clone());
    }
    ModalOutput { modes, shapes, iterations: raw.iterations, converged: raw.converged, residual: raw.residual, total_mass_kg: total }
}
