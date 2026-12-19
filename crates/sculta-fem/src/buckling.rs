//! Linear (eigenvalue) buckling of 3-D frames: `(K + lambda Kg) phi = 0`.
//!
//! `K` is the (Timoshenko) elastic stiffness of the static run, `Kg` the geometric stiffness built from the
//! axial force `N` of that run (tension positive; the usual consistent cubic-Hermite matrix of a prismatic
//! beam plus the torsional term `N Ip / (A L)`). The load factor `lambda` multiplies the applied loads; the
//! smallest positive values are the critical load factors. Solved by inverse subspace iteration on
//! `K^-1 G phi = mu phi` (`G = -Kg`, `mu = 1/lambda`) with Rayleigh-Ritz, re-using the factorised band `K`
//! of the static run, so no extra factorisation and no threads (wasm32 ok).
//!
//! Limits (documented, not hidden):
//! * `Kg` holds the axial force `N` (bending and the torsional term `N Ip/A`) and the bending-moment coupling
//!   `My v'' theta + Mz w'' theta` with the moments varying linearly along each element (lateral-torsional
//!   buckling, Kippen). Load height (`z_a`: point load above the shear centre) adds `Fz z_a` to the twist DOF
//!   (`-F z_a theta^2/2` potential); a channel's shear-centre offset `ys` couples `w` and the twist through `N`
//!   (`-N ys w' theta'`, torsion radius `i0^2 = Ip/A + ys^2`). Not modelled: Wagner term of weak-axis bending of a
//!   channel, the torsional moment's own coupling, pre-buckling deflection.
//! * Open thin-walled sections (`i`, `u`: warping constant `Iw`) get a 7th DOF per node, the twist rate
//!   (Vlasov, Hermite torsion element with `E Iw`); fully clamped nodes fix it, all others leave warping free.
//!   Compact and closed sections (rod, rect, tube, rect_tube) use `Iw = 0` and the 6-DOF model with St. Venant
//!   torsion only. Flexural-torsional buckling under axial compression follows from the torsional `Kg` term.
//! * `Kg` uses the Euler-Bernoulli shape functions; the shear flexibility of the Timoshenko `K` (default)
//!   still lowers `lambda` for stocky members, which is the dominant shear effect.
//! * Pre-buckling displacements are neglected (linear buckling): imperfection-sensitive structures overpredict.

use crate::modal::sym_eig;
use serde::Serialize;

/// One element as the buckling solver needs it (global DOF = 6 per node: ux uy uz rx ry rz; 7 with the warping DOF).
pub struct BElem {
    pub n1: usize,
    pub n2: usize,
    /// Rows (ex, ey, ez) of the local frame.
    pub r: [[f64; 3]; 3],
    pub l: f64,
    /// Local 12x12 elastic stiffness.
    pub k: [[f64; 12]; 12],
    /// Axial force of the static run (N, tension positive, element average).
    pub n_axial: f64,
    /// Polar radius of gyration squared `(Iy + Iz) / A` (m^2).
    pub ip_over_a: f64,
    /// Internal bending moments My / Mz (N*m) at the element start and end of the static run.
    pub my: [f64; 2],
    pub mz: [f64; 2],
    /// Warping stiffness `E Iw` (N*m^4); `> 0` adds the warping DOF (twist rate) at every node (Vlasov).
    pub ei_w: f64,
    /// Local y coordinate of the shear centre relative to the centroid (m); couples `w` and the twist through `N`.
    pub ys: f64,
    /// Load-height term `Fz z_a + Fy y_a` (N*m) added to the twist DOF at the element start / end.
    pub load_h: [f64; 2],
}

#[derive(Debug, Clone, Serialize)]
pub struct BucklingMode {
    /// Factor on the applied loads at which the frame buckles.
    pub load_factor: f64,
    /// Mode shape per node `[ux, uy, uz, rx, ry, rz]`, scaled to a largest translation of 1.
    pub shape: Vec<[f64; 6]>,
    /// Share of the twist rotation in the largest rotation of the mode (1 = pure torsion/lateral-torsional).
    pub twist: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct LinearBuckling {
    /// Smallest positive load factors first.
    pub modes: Vec<BucklingMode>,
    /// Node coordinates (model units) matching `shape`.
    pub nodes: Vec<[f64; 3]>,
    pub iterations: usize,
    pub converged: bool,
}

const KG4: [[f64; 4]; 4] = [[36.0, 3.0, -36.0, 3.0], [3.0, 4.0, -3.0, -1.0], [-36.0, -3.0, 36.0, -3.0], [3.0, -1.0, -3.0, 4.0]];
const KW4: [[f64; 4]; 4] = [[12.0, 6.0, -12.0, 6.0], [6.0, 4.0, -6.0, 2.0], [-12.0, -6.0, 12.0, -6.0], [6.0, 2.0, -6.0, 4.0]];

/// Hermite pattern with the length scaling of the rotation DOFs (`3L` -> `3 l`, `4 L^2` -> `4 l^2`).
fn herm(m: &[[f64; 4]; 4], l: f64, a: usize, b: usize) -> f64 {
    let sc = |i: usize| if i % 2 == 1 { l } else { 1.0 };
    m[a][b] * sc(a) * sc(b)
}

/// Local elastic stiffness, `ne x ne` row-major, with `ndn` DOFs per node (7: Hermite torsion with warping).
fn local_k(e: &BElem, ndn: usize) -> Vec<f64> {
    let ne = 2 * ndn;
    let mut k = vec![0.0; ne * ne];
    let map = |i: usize| if ndn == 6 || i < 6 { i } else { i + 1 };
    for i in 0..12 {
        for j in 0..12 {
            k[map(i) * ne + map(j)] = e.k[i][j];
        }
    }
    if ndn == 7 {
        let t = e.k[3][3];
        let gj = t * e.l;
        for (i, j, s) in [(3, 3, -1.0), (10, 10, -1.0), (3, 10, 1.0), (10, 3, 1.0)] {
            k[i * ne + j] += s * t;
        }
        let idx = [3, 6, 10, 13];
        for a in 0..4 {
            for b in 0..4 {
                k[idx[a] * ne + idx[b]] += gj / (30.0 * e.l) * herm(&KG4, e.l, a, b) + e.ei_w / e.l.powi(3) * herm(&KW4, e.l, a, b);
            }
        }
    }
    k
}

/// Local geometric stiffness (tension +): axial-force terms (bending, torsion `N Ip/A`) and the moment coupling
/// `My v'' theta + Mz w'' theta` that drives lateral-torsional buckling.
fn local_kg(e: &BElem, ndn: usize) -> Vec<f64> {
    let ne = 2 * ndn;
    let l = e.l;
    let mut k = vec![0.0; ne * ne];
    let id = |node: usize, d: usize| node * ndn + d;
    let vi = [id(0, 1), id(0, 5), id(1, 1), id(1, 5)];
    let wi = [id(0, 2), id(0, 4), id(1, 2), id(1, 4)];
    let sw = [1.0, -1.0, 1.0, -1.0]; // ry = -w'
    let c = e.n_axial / (30.0 * l);
    for a in 0..4 {
        for b in 0..4 {
            let m = herm(&KG4, l, a, b);
            k[vi[a] * ne + vi[b]] += c * m;
            k[wi[a] * ne + wi[b]] += c * m * sw[a] * sw[b];
        }
    }
    let th: Vec<usize> = if ndn == 6 { vec![id(0, 3), id(1, 3)] } else { vec![id(0, 3), id(0, 6), id(1, 3), id(1, 6)] };
    if ndn == 6 {
        let t = e.n_axial * e.ip_over_a / l;
        k[th[0] * ne + th[0]] += t;
        k[th[1] * ne + th[1]] += t;
        k[th[0] * ne + th[1]] -= t;
        k[th[1] * ne + th[0]] -= t;
    } else {
        for a in 0..4 {
            for b in 0..4 {
                k[th[a] * ne + th[b]] += e.n_axial * e.ip_over_a / (30.0 * l) * herm(&KG4, l, a, b);
            }
        }
    }
    if ndn == 7 {
        // shear centre off the centroid: N (w' - ys theta')^2 -> coupling -N ys w' theta'
        if e.ys != 0.0 {
            for a in 0..4 {
                for b in 0..4 {
                    let c = -e.n_axial * e.ys * sw[a] * herm(&KG4, l, a, b) / (30.0 * l);
                    k[wi[a] * ne + th[b]] += c;
                    k[th[b] * ne + wi[a]] += c;
                }
            }
        }
    }
    for (node, h) in e.load_h.iter().enumerate() {
        k[id(node, 3) * ne + id(node, 3)] += h;
    }
    if e.my.iter().chain(e.mz.iter()).any(|m| *m != 0.0) {
        let g = 0.6f64.sqrt() * 0.5;
        for (xi, wt) in [(0.5 - g, 5.0 / 18.0), (0.5, 8.0 / 18.0), (0.5 + g, 5.0 / 18.0)] {
            let d2 = [(-6.0 + 12.0 * xi) / (l * l), (-4.0 + 6.0 * xi) / l, (6.0 - 12.0 * xi) / (l * l), (-2.0 + 6.0 * xi) / l];
            let nt: Vec<f64> = if ndn == 6 {
                vec![1.0 - xi, xi]
            } else {
                vec![1.0 - 3.0 * xi * xi + 2.0 * xi.powi(3), l * (xi - 2.0 * xi * xi + xi.powi(3)), 3.0 * xi * xi - 2.0 * xi.powi(3), l * (-xi * xi + xi.powi(3))]
            };
            let my = e.my[0] + (e.my[1] - e.my[0]) * xi;
            let mz = e.mz[0] + (e.mz[1] - e.mz[0]) * xi;
            for a in 0..4 {
                for (j, &tj) in th.iter().enumerate() {
                    let cv = my * d2[a] * nt[j] * wt * l;
                    let cw = mz * d2[a] * sw[a] * nt[j] * wt * l;
                    k[vi[a] * ne + tj] += cv;
                    k[tj * ne + vi[a]] += cv;
                    k[wi[a] * ne + tj] += cw;
                    k[tj * ne + wi[a]] += cw;
                }
            }
        }
    }
    k
}

/// `sign * T^T M T`, `T` rotating the translation and rotation triples of every node (the warping DOF is invariant).
fn to_global_matrix(r: &[[f64; 3]; 3], m: &[f64], ndn: usize, sign: f64) -> Vec<f64> {
    let ne = 2 * ndn;
    let mut t = vec![0.0; ne * ne];
    for node in 0..2 {
        for blk in 0..2 {
            for i in 0..3 {
                for j in 0..3 {
                    t[(node * ndn + 3 * blk + i) * ne + node * ndn + 3 * blk + j] = r[i][j];
                }
            }
        }
        if ndn == 7 {
            t[(node * 7 + 6) * ne + node * 7 + 6] = 1.0;
        }
    }
    let mut mt = vec![0.0; ne * ne]; // M T
    for i in 0..ne {
        for j in 0..ne {
            mt[i * ne + j] = (0..ne).map(|k| m[i * ne + k] * t[k * ne + j]).sum();
        }
    }
    let mut out = vec![0.0; ne * ne];
    for i in 0..ne {
        for j in 0..ne {
            out[i * ne + j] = sign * (0..ne).map(|k| t[k * ne + i] * mt[k * ne + j]).sum::<f64>();
        }
    }
    out
}

struct Mats {
    dofs: Vec<Vec<usize>>,
    k: Vec<Vec<f64>>,
    g: Vec<Vec<f64>>,
}

fn apply(mats: &[Vec<f64>], dofs: &[Vec<usize>], fixed: &[bool], x: &[f64], y: &mut [f64]) {
    y.iter_mut().for_each(|v| *v = 0.0);
    for (m, d) in mats.iter().zip(dofs) {
        let ne = d.len();
        let xe: Vec<f64> = d.iter().map(|&i| x[i]).collect();
        for i in 0..ne {
            let row = &m[ne * i..ne * i + ne];
            y[d[i]] += row.iter().zip(xe.iter()).map(|(a, b)| a * b).sum::<f64>();
        }
    }
    for (v, &f) in y.iter_mut().zip(fixed) {
        if f {
            *v = 0.0;
        }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Rayleigh-Ritz of `G c = mu K c` in the span of `v`. Returns the Ritz values (descending) and vectors.
fn ritz(mats: &Mats, fixed: &[bool], v: &[Vec<f64>]) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let m = v.len();
    let nd = fixed.len();
    let mut kv = vec![vec![0.0; nd]; m];
    let mut gv = vec![vec![0.0; nd]; m];
    for j in 0..m {
        apply(&mats.k, &mats.dofs, fixed, &v[j], &mut kv[j]);
        apply(&mats.g, &mats.dofs, fixed, &v[j], &mut gv[j]);
    }
    let mut kr = vec![0.0; m * m];
    let mut gr = vec![0.0; m * m];
    for i in 0..m {
        for j in i..m {
            let a = 0.5 * (dot(&v[i], &kv[j]) + dot(&v[j], &kv[i]));
            let b = 0.5 * (dot(&v[i], &gv[j]) + dot(&v[j], &gv[i]));
            kr[i * m + j] = a;
            kr[j * m + i] = a;
            gr[i * m + j] = b;
            gr[j * m + i] = b;
        }
    }
    // Cholesky kr = L L^T
    let mx = (0..m).map(|i| kr[i * m + i]).fold(0.0, f64::max);
    let mut l = vec![0.0; m * m];
    for j in 0..m {
        let mut d = kr[j * m + j];
        for k in 0..j {
            d -= l[j * m + k] * l[j * m + k];
        }
        if d <= 1e-13 * mx || !d.is_finite() {
            return None;
        }
        let d = d.sqrt();
        l[j * m + j] = d;
        for i in j + 1..m {
            let mut s = kr[i * m + j];
            for k in 0..j {
                s -= l[i * m + k] * l[j * m + k];
            }
            l[i * m + j] = s / d;
        }
    }
    // C = L^-1 gr L^-T: first Y = L^-1 gr (column-wise), then C = Y L^-T
    let mut y = gr;
    for c in 0..m {
        for i in 0..m {
            let mut s = y[i * m + c];
            for k in 0..i {
                s -= l[i * m + k] * y[k * m + c];
            }
            y[i * m + c] = s / l[i * m + i];
        }
    }
    let mut cm = vec![0.0; m * m];
    for r in 0..m {
        for i in 0..m {
            let mut s = y[r * m + i];
            for k in 0..i {
                s -= l[i * m + k] * cm[r * m + k];
            }
            cm[r * m + i] = s / l[i * m + i];
        }
    }
    for i in 0..m {
        for j in i + 1..m {
            let a = 0.5 * (cm[i * m + j] + cm[j * m + i]);
            cm[i * m + j] = a;
            cm[j * m + i] = a;
        }
    }
    let (vals, vecs) = sym_eig(&cm, m);
    let mut vout = Vec::with_capacity(m);
    let mut mu = Vec::with_capacity(m);
    for idx in (0..m).rev() {
        // c = L^-T d
        let mut c: Vec<f64> = (0..m).map(|i| vecs[i * m + idx]).collect();
        for i in (0..m).rev() {
            let mut s = c[i];
            for k in i + 1..m {
                s -= l[k * m + i] * c[k];
            }
            c[i] = s / l[i * m + i];
        }
        let mut x = vec![0.0; nd];
        for (ci, vi) in c.iter().zip(v) {
            for (xx, vv) in x.iter_mut().zip(vi) {
                *xx += ci * vv;
            }
        }
        mu.push(vals[idx]);
        vout.push(x);
    }
    Some((mu, vout))
}

/// Lowest `n_modes` positive buckling load factors. `solve_k` solves `K x = b` in place with the supports
/// already imposed; `fixed` marks the constrained DOFs; `nodes` are for the report only.
pub fn linear_buckling(elems: &[BElem], nodes: &[[f64; 3]], fixed6: &[bool], solve6: &dyn Fn(&mut [f64]), n_modes: usize) -> LinearBuckling {
    let n_nodes = nodes.len();
    let warp = elems.iter().any(|e| e.ei_w > 0.0);
    let ndn = if warp { 7 } else { 6 };
    let nd = ndn * n_nodes;
    // warping DOF: fixed where the node is fully clamped (all three rotations), free otherwise (fork support)
    let fixed: Vec<bool> = if warp {
        (0..nd).map(|i| if i % 7 < 6 { fixed6[6 * (i / 7) + i % 7] } else { (3..6).all(|d| fixed6[6 * (i / 7) + d]) }).collect()
    } else {
        fixed6.to_vec()
    };
    let mut mats = Mats { dofs: Vec::new(), k: Vec::new(), g: Vec::new() };
    for e in elems {
        mats.dofs.push((0..2 * ndn).map(|i| ndn * if i < ndn { e.n1 } else { e.n2 } + i % ndn).collect());
        mats.k.push(to_global_matrix(&e.r, &local_k(e, ndn), ndn, 1.0));
        mats.g.push(to_global_matrix(&e.r, &local_kg(e, ndn), ndn, -1.0));
    }
    let n_free = fixed.iter().filter(|f| !**f).count();
    let empty = |iterations: usize, converged: bool| LinearBuckling { modes: Vec::new(), nodes: nodes.to_vec(), iterations, converged };
    let loaded = elems.iter().any(|e| e.n_axial < 0.0 || e.load_h.iter().any(|h| *h != 0.0) || e.my.iter().chain(e.mz.iter()).any(|m| *m != 0.0));
    if n_modes == 0 || n_free == 0 || !loaded {
        return empty(0, true);
    }
    // the warping model has its own stiffness band (the static factorisation has no warping DOF)
    let mut band = None;
    if warp {
        let bw = elems.iter().map(|e| ndn * e.n1.abs_diff(e.n2) + 2 * ndn - 1).max().unwrap_or(2 * ndn - 1).min(nd.saturating_sub(1));
        let mut b = crate::frame::Band::new(nd, bw);
        for (m, d) in mats.k.iter().zip(&mats.dofs) {
            let ne = d.len();
            for a in 0..ne {
                for c in a..ne {
                    *b.at(d[a], d[c]) += m[a * ne + c];
                }
            }
        }
        for (i, _) in fixed.iter().enumerate().filter(|(_, f)| **f) {
            {
                for j in i.saturating_sub(bw)..(i + bw + 1).min(nd) {
                    if j != i {
                        *b.at(i, j) = 0.0;
                    }
                }
                *b.at(i, i) = 1.0;
            }
        }
        if !b.factor() {
            return empty(0, false);
        }
        band = Some(b);
    }
    let solve_k = |v: &mut [f64]| match &band {
        Some(b) => b.solve(v),
        None => solve6(v),
    };
    let m = (2 * n_modes + 8).min(n_free);
    let mut seed = 0x2545_F491_4F6C_DD1Du64;
    let mut v: Vec<Vec<f64>> = (0..m)
        .map(|_| {
            (0..nd)
                .map(|i| {
                    seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                    if fixed[i] {
                        0.0
                    } else {
                        ((seed >> 11) as f64 / (1u64 << 53) as f64) - 0.5
                    }
                })
                .collect()
        })
        .collect();
    let mut mu_prev = vec![0.0; n_modes.min(m)];
    let mut iterations = 0;
    let mut converged = false;
    let mut mu: Vec<f64> = Vec::new();
    let mut gx = vec![0.0; nd];
    for it in 1..=400 {
        iterations = it;
        for vj in v.iter_mut() {
            apply(&mats.g, &mats.dofs, &fixed, vj, &mut gx);
            vj.copy_from_slice(&gx);
            solve_k(vj);
            for (x, &f) in vj.iter_mut().zip(&fixed) {
                if f {
                    *x = 0.0;
                }
            }
        }
        let Some((mus, vs)) = ritz(&mats, &fixed, &v) else {
            break;
        };
        mu = mus;
        v = vs;
        let top = mu_prev.len();
        let mut done = it > 1;
        for i in 0..top {
            if mu[i] <= 0.0 || (mu[i] - mu_prev[i]).abs() > 1e-11 * mu[i].abs() {
                done = false;
            }
        }
        mu_prev.copy_from_slice(&mu[..top]);
        if done {
            converged = true;
            break;
        }
        if mu[0] <= 0.0 && it > 3 {
            // no positive eigenvalue present in the subspace: all tension
            converged = true;
            break;
        }
    }
    let mut modes = Vec::new();
    let mu_max = mu.first().copied().unwrap_or(0.0);
    for (i, &mui) in mu.iter().enumerate() {
        if modes.len() >= n_modes {
            break;
        }
        if mui <= 1e-12 * mu_max || mui <= 0.0 {
            continue;
        }
        let x = &v[i];
        let tmax = (0..n_nodes).map(|n| (x[ndn * n].powi(2) + x[ndn * n + 1].powi(2) + x[ndn * n + 2].powi(2)).sqrt()).fold(0.0, f64::max);
        let scale = if tmax > 0.0 { 1.0 / tmax } else { 1.0 };
        let shape: Vec<[f64; 6]> = (0..n_nodes).map(|n| std::array::from_fn(|d| x[ndn * n + d] * scale)).collect();
        let rmax = |d: usize| shape.iter().map(|s| s[d].abs()).fold(0.0, f64::max);
        let all = rmax(3).max(rmax(4)).max(rmax(5));
        let twist = if all > 0.0 { rmax(3) / all } else { 0.0 };
        modes.push(BucklingMode { load_factor: 1.0 / mui, shape, twist });
    }
    LinearBuckling { modes, nodes: nodes.to_vec(), iterations, converged }
}
