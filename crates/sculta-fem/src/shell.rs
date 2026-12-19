//! Linear-static shell analysis for thin plates / sheet metal.
//!
//! Elements (6 DOF per node: `ux uy uz rx ry rz`, global axes):
//! * **Quad**: flat-projected 4-node shell. Membrane = Q4 with incompatible modes (Taylor, condensed);
//!   bending + transverse shear = Reissner-Mindlin **MITC4** (Bathe-Dvorkin tied shear, shear factor 5/6);
//!   drilling DOF stabilised by an in-plane-rotation penalty (see `drill_stiffness`). Warped quads are handled by
//!   projecting onto the mean plane with rigid offset links, so rigid-body motions stay exactly stress-free.
//! * **Tri**: CST membrane + DSG3 (discrete shear gap) Reissner-Mindlin bending/shear + the same drilling penalty.
//!
//! Solver: reverse Cuthill-McKee node ordering, envelope (skyline) Cholesky with iterative refinement.
//! Pure safe Rust, no threads, no `Instant` (wasm32 friendly).
//!
//! Conventions: SI throughout (lengths in `unit`, default metres; N, N*m, Pa for pressure, MPa for stresses).
//! Element normal `n = x,r × x,s` follows the node order (counter-clockwise = +n). A positive `pressure`
//! pushes along `+n`. "Top" fibre is the `+n` side. Quad nodes must be ordered around the element.

// Dense element matrices are written with explicit index loops (clearer than iterator chains here).
#![allow(clippy::needless_range_loop, reason = "dense element matrices use explicit index loops")]

use crate::material::get_material;
use crate::{FemError, Result};
use serde::{Deserialize, Serialize};

type V3 = [f64; 3];

/// Shear correction factor of the Reissner-Mindlin model.
const KAPPA: f64 = 5.0 / 6.0;
/// Drilling penalty relative to `G t A`.
/// Drilling penalty `gamma = G t A * t^2 / (t^2 + DRILL_AREA * A)` (see [`drill_stiffness`]).
const DRILL_AREA: f64 = 100.0;

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: V3) -> Option<V3> {
    let n = norm(a);
    if n.is_finite() && n > 1e-300 {
        Some([a[0] / n, a[1] / n, a[2] / n])
    } else {
        None
    }
}

// ----------------------------------------------------------------------------------------------------------------
// Input / output

/// 4-node shell element, nodes ordered around the element. `t` in the input length unit, `pressure` in Pa (+n).
#[derive(Debug, Clone, Deserialize)]
pub struct QuadSpec {
    pub n: [usize; 4],
    pub t: f64,
    #[serde(default)]
    pub pressure: f64,
}

/// 3-node shell element (see [`QuadSpec`]).
#[derive(Debug, Clone, Deserialize)]
pub struct TriSpec {
    pub n: [usize; 3],
    pub t: f64,
    #[serde(default)]
    pub pressure: f64,
}

fn all_fixed() -> [bool; 6] {
    [true; 6]
}

/// Constrained DOFs of a node (`ux uy uz rx ry rz`); default: fully clamped.
#[derive(Debug, Clone, Deserialize)]
pub struct ShellSupport {
    pub node: usize,
    #[serde(default = "all_fixed")]
    pub fixed: [bool; 6],
}

/// Nodal force (N) and moment (N*m) in global axes.
#[derive(Debug, Clone, Deserialize)]
pub struct ShellLoad {
    pub node: usize,
    #[serde(default)]
    pub force: V3,
    #[serde(default)]
    pub moment: V3,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ShellInput {
    /// Length unit of `nodes` and `t`: `"m"` (default), `"cm"` or `"mm"`.
    #[serde(default)]
    pub unit: Option<String>,
    /// Material preset id (see `fem_materials`); `e_gpa` / `nu` / `yield_mpa` / `density` override it.
    #[serde(default, alias = "mat")]
    pub material: Option<String>,
    #[serde(default)]
    pub e_gpa: Option<f64>,
    #[serde(default, alias = "poisson")]
    pub nu: Option<f64>,
    #[serde(default)]
    pub yield_mpa: Option<f64>,
    /// kg/m³.
    #[serde(default)]
    pub density: Option<f64>,
    pub nodes: Vec<V3>,
    #[serde(default)]
    pub quads: Vec<QuadSpec>,
    #[serde(default)]
    pub tris: Vec<TriSpec>,
    #[serde(default)]
    pub supports: Vec<ShellSupport>,
    #[serde(default, alias = "forces")]
    pub loads: Vec<ShellLoad>,
    /// Gravity acceleration vector (m/s²), e.g. `[0,0,-9.81]`; needs a density.
    #[serde(default)]
    pub gravity: Option<V3>,
    /// Required safety factor against yield (default 1.5).
    #[serde(default)]
    pub required_sf: Option<f64>,
    /// `von_mises` (default) or `tresca`: the equivalent stress behind the safety factor.
    #[serde(default)]
    pub criterion: Option<String>,
    /// Deflection limit on the largest displacement: millimetres, or `"L/300"` with `L` = largest model extent.
    #[serde(default)]
    pub max_deflection: Option<serde_json::Value>,
    /// Thermal expansion coefficient override (1/K); default from the material.
    #[serde(default)]
    pub alpha: Option<f64>,
    /// Uniform temperature change (K) of every element (thermal initial strain `alpha * dT`).
    #[serde(default)]
    pub delta_t: Option<f64>,
    /// Temperature difference through the thickness in K, `T(+n side) - T(-n side)`; free curvature `alpha * dT / t`.
    #[serde(default)]
    pub delta_t_gradient: Option<f64>,
}

impl ShellInput {
    pub fn from_json(text: &str) -> Result<ShellInput> {
        let mut v: serde_json::Value =
            serde_json::from_str(text).map_err(|e| FemError::Input(format!("shell json: {e}")))?;
        crate::shellgen::expand(&mut v).map_err(|e| FemError::Input(format!("shell mesh: {e}")))?;
        serde_json::from_value(v).map_err(|e| FemError::Input(format!("shell json: {e}")))
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct ShellReaction {
    pub node: usize,
    pub force_n: V3,
    pub moment_nm: V3,
}

#[derive(Debug, Clone, Serialize)]
pub struct ShellElemResult {
    /// `"quad"` or `"tri"`; quads come first, then tris (same order as the input lists).
    pub kind: String,
    /// Largest von Mises stress (MPa) over the Gauss points on the `+n` (top), mid and `-n` (bottom) layer.
    pub vm_top_mpa: f64,
    pub vm_mid_mpa: f64,
    pub vm_bot_mpa: f64,
    /// `max(top, mid, bottom)`.
    pub vm_mpa: f64,
    /// Bending moments `mx, my, mxy` (N*m/m) at the centre in the element frame.
    pub moment: [f64; 3],
    /// Membrane forces `nx, ny, nxy` (N/m) at the centre in the element frame.
    pub membrane: [f64; 3],
}

#[derive(Debug, Clone, Serialize)]
pub struct ShellResult {
    pub material: String,
    pub e_gpa: f64,
    pub poisson: f64,
    pub yield_mpa: Option<f64>,
    pub nodes: usize,
    pub quads: usize,
    pub tris: usize,
    pub dofs: usize,
    /// Nodal translations (m) and rotations (rad), global axes.
    pub displacements: Vec<V3>,
    pub rotations: Vec<V3>,
    pub reactions: Vec<ShellReaction>,
    pub elements: Vec<ShellElemResult>,
    /// Node-averaged moment tensor (N*m/m), global axes `[xx, yy, zz, xy, yz, zx]`.
    pub nodal_moment: Vec<[f64; 6]>,
    pub umax_mm: f64,
    pub umax_node: usize,
    pub vm_max_mpa: f64,
    pub vm_max_element: usize,
    /// Design safety factor `yield / design stress` (needs a yield strength).
    pub safety_factor: Option<f64>,
    pub required_sf: f64,
    /// `von_mises` or `tresca`: the equivalent stress behind `safety_factor`.
    pub criterion: String,
    pub tresca_max_mpa: f64,
    /// Largest displacement allowed (mm) when `max_deflection` was given.
    pub max_deflection_mm: Option<f64>,
    /// `OK`, or the failed checks (`SF`, `DEFLECTION`).
    pub verdict: String,
    pub mass_kg: f64,
    /// Relative force / moment imbalance of loads + reactions, and the relative free-DOF residual.
    pub equilibrium_error: f64,
    pub residual: f64,
    pub solve_ms: f64,
    pub warnings: Vec<String>,
}

impl ShellResult {
    /// Compact multi-line summary.
    pub fn summary(&self) -> String {
        let status = match self.safety_factor {
            Some(sf) if sf < 1.0 => "SHELL YIELD",
            _ if self.verdict != "OK" => "SHELL FAIL",
            _ => "SHELL OK",
        };
        let mut s = format!(
            "{status} | SF={} | vm max={} MPa | u_max={}mm | {} (E={}GPa) nodes={} quads={} tris={} dofs={} [{:.0}ms]\n  u_max={}mm @node {} | vm max={} MPa @elem {}{} | mass={}kg | eq_err={:.1e} res={:.1e}\n",
            self.safety_factor.map_or("n/a".to_string(), crate::fmt_g),
            crate::fmt_g(self.vm_max_mpa),
            crate::fmt_g(self.umax_mm),
            self.material,
            crate::fmt_g(self.e_gpa),
            self.nodes,
            self.quads,
            self.tris,
            self.dofs,
            self.solve_ms,
            crate::fmt_g(self.umax_mm),
            self.umax_node,
            crate::fmt_g(self.vm_max_mpa),
            self.vm_max_element,
            self.safety_factor
                .map(|v| format!(" | SF=Re/{}={} (required {}) {}", if self.criterion == "tresca" { "tresca" } else { "vm" }, crate::fmt_g(v), crate::fmt_g(self.required_sf), self.verdict))
                .unwrap_or_default(),
            crate::fmt_g(self.mass_kg),
            self.equilibrium_error,
            self.residual
        );
        for r in &self.reactions {
            s.push_str(&format!("  support node {}: R={} N M={} N*m\n", r.node, crate::fmt_v(r.force_n), crate::fmt_v(r.moment_nm)));
        }
        for w in &self.warnings {
            s.push_str(&format!("  warn: {w}\n"));
        }
        s.trim_end().to_string()
    }
}

// ----------------------------------------------------------------------------------------------------------------
// Material and element frames

#[derive(Debug, Clone, Copy)]
struct Mat {
    e: f64,
    nu: f64,
    g: f64,
}

impl Mat {
    /// Plane-stress constitutive matrix (per unit thickness).
    fn plane(&self) -> [[f64; 3]; 3] {
        let c = self.e / (1.0 - self.nu * self.nu);
        [[c, c * self.nu, 0.0], [c * self.nu, c, 0.0], [0.0, 0.0, c * (1.0 - self.nu) / 2.0]]
    }
    fn scaled(&self, f: f64) -> [[f64; 3]; 3] {
        let mut d = self.plane();
        for row in d.iter_mut() {
            for v in row.iter_mut() {
                *v *= f;
            }
        }
        d
    }
}

/// Local element frame: rows `e1 e2 e3`, in-plane node coordinates and out-of-plane offsets `w`.
#[derive(Debug, Clone)]
struct Frame {
    r: [V3; 3],
    xy: [[f64; 2]; 4],
    w: [f64; 4],
    nn: usize,
}

fn make_frame(x: &[V3]) -> Option<Frame> {
    let nn = x.len();
    let (e1, e3) = if nn == 4 {
        let d1 = sub(x[2], x[0]);
        let d2 = sub(x[3], x[1]);
        let e3 = unit(cross(d1, d2))?;
        let e1 = unit(sub(d1, d2))?;
        (e1, e3)
    } else {
        let a = sub(x[1], x[0]);
        let e3 = unit(cross(a, sub(x[2], x[0])))?;
        (unit(a)?, e3)
    };
    let e2 = cross(e3, e1);
    let mut c = [0.0; 3];
    for p in x {
        for k in 0..3 {
            c[k] += p[k] / nn as f64;
        }
    }
    let mut xy = [[0.0; 2]; 4];
    let mut w = [0.0; 4];
    for (i, p) in x.iter().enumerate() {
        let d = sub(*p, c);
        xy[i] = [dot(d, e1), dot(d, e2)];
        w[i] = if nn == 4 { dot(d, e3) } else { 0.0 };
    }
    Some(Frame { r: [e1, e2, e3], xy, w, nn })
}

impl Frame {
    /// Global nodal vector (6 per node) -> local frame incl. rigid offset links to the projected nodes.
    fn to_local(&self, ue: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; 6 * self.nn];
        for i in 0..self.nn {
            for blk in 0..2 {
                let g = [ue[6 * i + 3 * blk], ue[6 * i + 3 * blk + 1], ue[6 * i + 3 * blk + 2]];
                for a in 0..3 {
                    out[6 * i + 3 * blk + a] = dot(self.r[a], g);
                }
            }
            let w = self.w[i];
            let (tx, ty) = (out[6 * i + 3], out[6 * i + 4]);
            out[6 * i] -= w * ty;
            out[6 * i + 1] += w * tx;
        }
        out
    }

    /// Dense transformation `T` (local = T * global), row-major `(6nn)²`.
    fn t_matrix(&self) -> Vec<f64> {
        let n = 6 * self.nn;
        let mut t = vec![0.0; n * n];
        for i in 0..self.nn {
            for blk in 0..2 {
                for a in 0..3 {
                    for b in 0..3 {
                        t[(6 * i + 3 * blk + a) * n + 6 * i + 3 * blk + b] = self.r[a][b];
                    }
                }
            }
            let w = self.w[i];
            // u' = u - w*ty ; v' = v + w*tx  (rows 0 / 1 of the node get a copy of rotation rows 4 / 3)
            for c in 0..n {
                let ry = t[(6 * i + 4) * n + c];
                let rx = t[(6 * i + 3) * n + c];
                t[(6 * i) * n + c] -= w * ry;
                t[(6 * i + 1) * n + c] += w * rx;
            }
        }
        t
    }
}

// ----------------------------------------------------------------------------------------------------------------
// Dense helpers

fn matmul(a: &[f64], m: usize, k: usize, b: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; m * n];
    for i in 0..m {
        for l in 0..k {
            let v = a[i * k + l];
            if v != 0.0 {
                for j in 0..n {
                    c[i * n + j] += v * b[l * n + j];
                }
            }
        }
    }
    c
}

/// `K_local -> Tᵀ K T`.
fn transform(kl: &[f64], t: &[f64], n: usize) -> Vec<f64> {
    let kt = matmul(kl, n, n, t, n);
    let mut out = vec![0.0; n * n];
    for i in 0..n {
        for l in 0..n {
            let v = t[l * n + i];
            if v != 0.0 {
                for j in 0..n {
                    out[i * n + j] += v * kt[l * n + j];
                }
            }
        }
    }
    // symmetrise
    for i in 0..n {
        for j in 0..i {
            let a = 0.5 * (out[i * n + j] + out[j * n + i]);
            out[i * n + j] = a;
            out[j * n + i] = a;
        }
    }
    out
}

/// `out += w * Aᵀ D B` with `A: M×NA`, `D: M×M`, `B: M×NB`.
fn add_atdb<const M: usize, const NA: usize, const NB: usize>(out: &mut [[f64; NB]; NA], a: &[[f64; NA]; M], d: &[[f64; M]; M], b: &[[f64; NB]; M], w: f64) {
    let mut db = [[0.0; NB]; M];
    for l in 0..M {
        for k in 0..M {
            for j in 0..NB {
                db[l][j] += d[l][k] * b[k][j];
            }
        }
    }
    for i in 0..NA {
        for l in 0..M {
            let v = w * a[l][i];
            for j in 0..NB {
                out[i][j] += v * db[l][j];
            }
        }
    }
}

/// Solve the small dense SPD system `A X = B` (A `n×n`, B `n×m`) in place by Gaussian elimination with pivoting.
fn small_solve(a: &mut [Vec<f64>], b: &mut [Vec<f64>]) {
    let n = a.len();
    for c in 0..n {
        let mut p = c;
        for r in c + 1..n {
            if a[r][c].abs() > a[p][c].abs() {
                p = r;
            }
        }
        a.swap(c, p);
        b.swap(c, p);
        let piv = a[c][c];
        for r in c + 1..n {
            let f = a[r][c] / piv;
            if f != 0.0 {
                for k in c..n {
                    let v = a[c][k];
                    a[r][k] -= f * v;
                }
                for k in 0..b[c].len() {
                    let v = b[c][k];
                    b[r][k] -= f * v;
                }
            }
        }
    }
    for c in (0..n).rev() {
        for k in 0..b[c].len() {
            let mut s = b[c][k];
            for j in c + 1..n {
                s -= a[c][j] * b[j][k];
            }
            b[c][k] = s / a[c][c];
        }
    }
}

// ----------------------------------------------------------------------------------------------------------------
// Quad element

struct Shape {
    n: [f64; 4],
    dnr: [f64; 4],
    dns: [f64; 4],
    dnx: [f64; 4],
    dny: [f64; 4],
    j: [[f64; 2]; 2],
    jinv: [[f64; 2]; 2],
    det: f64,
}

const SIGN: [(f64, f64); 4] = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];

fn q4_shape(xy: &[[f64; 2]; 4], r: f64, s: f64) -> Shape {
    let mut n = [0.0; 4];
    let mut dnr = [0.0; 4];
    let mut dns = [0.0; 4];
    let mut j = [[0.0; 2]; 2];
    for i in 0..4 {
        let (ri, si) = SIGN[i];
        n[i] = 0.25 * (1.0 + ri * r) * (1.0 + si * s);
        dnr[i] = 0.25 * ri * (1.0 + si * s);
        dns[i] = 0.25 * si * (1.0 + ri * r);
        j[0][0] += dnr[i] * xy[i][0];
        j[0][1] += dnr[i] * xy[i][1];
        j[1][0] += dns[i] * xy[i][0];
        j[1][1] += dns[i] * xy[i][1];
    }
    let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    let id = 1.0 / det;
    let jinv = [[j[1][1] * id, -j[0][1] * id], [-j[1][0] * id, j[0][0] * id]];
    let mut dnx = [0.0; 4];
    let mut dny = [0.0; 4];
    for i in 0..4 {
        dnx[i] = jinv[0][0] * dnr[i] + jinv[0][1] * dns[i];
        dny[i] = jinv[1][0] * dnr[i] + jinv[1][1] * dns[i];
    }
    Shape { n, dnr, dns, dnx, dny, j, jinv, det }
}

struct QRows {
    bm: [[f64; 8]; 3],
    gm: [[f64; 4]; 3],
    bb: [[f64; 12]; 3],
    bs: [[f64; 12]; 2],
    det: f64,
    dnx: [f64; 4],
    dny: [f64; 4],
}

/// Shear strain rows (natural, covariant) `gamma_rz` (`s_dir = false`) or `gamma_sz` at natural point `(r, s)`.
fn shear_nat(xy: &[[f64; 2]; 4], r: f64, s: f64, s_dir: bool) -> [f64; 12] {
    let sh = q4_shape(xy, r, s);
    let mut row = [0.0; 12];
    for i in 0..4 {
        let (d, jx, jy) = if s_dir { (sh.dns[i], sh.j[1][0], sh.j[1][1]) } else { (sh.dnr[i], sh.j[0][0], sh.j[0][1]) };
        row[3 * i] = d;
        row[3 * i + 1] = -jy * sh.n[i];
        row[3 * i + 2] = jx * sh.n[i];
    }
    row
}

fn quad_rows(xy: &[[f64; 2]; 4], r: f64, s: f64) -> QRows {
    let sh = q4_shape(xy, r, s);
    let s0 = q4_shape(xy, 0.0, 0.0);
    let mut bm = [[0.0; 8]; 3];
    let mut bb = [[0.0; 12]; 3];
    for i in 0..4 {
        bm[0][2 * i] = sh.dnx[i];
        bm[1][2 * i + 1] = sh.dny[i];
        bm[2][2 * i] = sh.dny[i];
        bm[2][2 * i + 1] = sh.dnx[i];
        bb[0][3 * i + 2] = sh.dnx[i];
        bb[1][3 * i + 1] = -sh.dny[i];
        bb[2][3 * i + 2] = sh.dny[i];
        bb[2][3 * i + 1] = -sh.dnx[i];
    }
    // incompatible modes (1-r², 1-s²) for u and v, Taylor correction det(J0)/det(J)
    let sc = s0.det / sh.det;
    let d1 = [-2.0 * r, 0.0];
    let d2 = [0.0, -2.0 * s];
    let px = |d: [f64; 2]| sc * (s0.jinv[0][0] * d[0] + s0.jinv[0][1] * d[1]);
    let py = |d: [f64; 2]| sc * (s0.jinv[1][0] * d[0] + s0.jinv[1][1] * d[1]);
    let mut gm = [[0.0; 4]; 3];
    gm[0][0] = px(d1);
    gm[0][1] = px(d2);
    gm[1][2] = py(d1);
    gm[1][3] = py(d2);
    gm[2][0] = py(d1);
    gm[2][1] = py(d2);
    gm[2][2] = px(d1);
    gm[2][3] = px(d2);
    // MITC4 tied transverse shear
    let ga = shear_nat(xy, 0.0, 1.0, false);
    let gb = shear_nat(xy, 0.0, -1.0, false);
    let gc = shear_nat(xy, 1.0, 0.0, true);
    let gd = shear_nat(xy, -1.0, 0.0, true);
    let mut bs = [[0.0; 12]; 2];
    for k in 0..12 {
        let gr = 0.5 * ((1.0 + s) * ga[k] + (1.0 - s) * gb[k]);
        let gs = 0.5 * ((1.0 + r) * gc[k] + (1.0 - r) * gd[k]);
        bs[0][k] = sh.jinv[0][0] * gr + sh.jinv[0][1] * gs;
        bs[1][k] = sh.jinv[1][0] * gr + sh.jinv[1][1] * gs;
    }
    QRows { bm, gm, bb, bs, det: sh.det, dnx: sh.dnx, dny: sh.dny }
}

fn put(ke: &mut [f64], n: usize, row: usize, col: usize, v: f64) {
    ke[row * n + col] += v;
}

/// Drilling (in-plane rotation) penalty stiffness of one element, `gamma = G t A * t^2 / (t^2 + 100 A)`.
///
/// The penalty ties the nodal rotation about the element normal to the element-averaged in-plane rotation. Where
/// neighbouring elements are not coplanar (curved shells, folds, twisted strips) that nodal component is *also* a
/// bending rotation of the neighbour, so a penalty of the classical size `G t A` locks thin doubly curved shells
/// (the misfit energy scales with `A/t^2` against the bending stiffness), while a tiny constant (`1e-3 G t A`)
/// leaves folds and twisted meshes about 7 % too soft. Scaling with `t^2/(t^2 + 100 A)` makes the penalty a fixed
/// small multiple (`G t^3 / 100`) of the *bending* stiffness scale for thin shells, and keeps the classical
/// `G t A` for thick/small elements. Validated by the twisted beam (+0.5 %), the 8x8 hemisphere, and the folded
/// channel in `tests/shell.rs`.
fn drill_stiffness(g: f64, t: f64, area: f64) -> f64 {
    g * t * area * t * t / (t * t + DRILL_AREA * area)
}

/// Add `k * b bᵀ` drilling penalty. `omega` is the averaged in-plane rotation row over `(u,v)` pairs.
fn add_drilling(ke: &mut [f64], nn: usize, omega: &[f64], k: f64) {
    let n = 6 * nn;
    for i in 0..nn {
        let mut b = vec![0.0; n];
        b[6 * i + 5] += 1.0;
        for j in 0..nn {
            b[6 * j] -= omega[2 * j];
            b[6 * j + 1] -= omega[2 * j + 1];
        }
        for p in 0..n {
            if b[p] != 0.0 {
                for q in 0..n {
                    if b[q] != 0.0 {
                        ke[p * n + q] += k * b[p] * b[q];
                    }
                }
            }
        }
    }
}

/// Local 24×24 quad stiffness and the incompatible-mode recovery matrix `alpha = ta * (u,v)`.
fn quad_local(f: &Frame, t: f64, m: &Mat) -> (Vec<f64>, [[f64; 8]; 4]) {
    let n = 24;
    let g = 1.0 / 3f64.sqrt();
    let pts = [(-g, -g), (g, -g), (g, g), (-g, g)];
    let dm = m.scaled(t);
    let db = m.scaled(t * t * t / 12.0);
    let gs = KAPPA * m.g * t;
    let mut kuu = [[0.0; 8]; 8];
    let mut kua = [[0.0; 4]; 8];
    let mut kaa = [[0.0; 4]; 4];
    let mut kb = [[0.0; 12]; 12];
    let mut omega = [0.0; 8];
    let mut area = 0.0;
    for &(r, s) in &pts {
        let q = quad_rows(&f.xy, r, s);
        let w = q.det;
        add_atdb(&mut kuu, &q.bm, &dm, &q.bm, w);
        add_atdb(&mut kua, &q.bm, &dm, &q.gm, w);
        add_atdb(&mut kaa, &q.gm, &dm, &q.gm, w);
        add_atdb(&mut kb, &q.bb, &db, &q.bb, w);
        let ds = [[gs, 0.0], [0.0, gs]];
        add_atdb(&mut kb, &q.bs, &ds, &q.bs, w);
        area += w;
        for i in 0..4 {
            omega[2 * i] -= 0.5 * q.dny[i] * w;
            omega[2 * i + 1] += 0.5 * q.dnx[i] * w;
        }
    }
    for v in omega.iter_mut() {
        *v /= area;
    }
    // condensation: kc = kuu - kua kaa^-1 kau ; ta = -kaa^-1 kau
    let mut a: Vec<Vec<f64>> = kaa.iter().map(|r| r.to_vec()).collect();
    let mut b: Vec<Vec<f64>> = (0..4).map(|i| (0..8).map(|j| kua[j][i]).collect()).collect();
    small_solve(&mut a, &mut b);
    let mut ta = [[0.0; 8]; 4];
    for i in 0..4 {
        for j in 0..8 {
            ta[i][j] = -b[i][j];
        }
    }
    let mut ke = vec![0.0; n * n];
    for i in 0..8 {
        for j in 0..8 {
            let mut v = kuu[i][j];
            for l in 0..4 {
                v += kua[i][l] * ta[l][j];
            }
            put(&mut ke, n, 6 * (i / 2) + i % 2, 6 * (j / 2) + j % 2, v);
        }
    }
    for i in 0..12 {
        for j in 0..12 {
            put(&mut ke, n, 6 * (i / 3) + 2 + i % 3, 6 * (j / 3) + 2 + j % 3, kb[i][j]);
        }
    }
    add_drilling(&mut ke, 4, &omega, drill_stiffness(m.g, t, area));
    (ke, ta)
}

// ----------------------------------------------------------------------------------------------------------------
// Triangle element

struct TRows {
    bm: [[f64; 6]; 3],
    bb: [[f64; 9]; 3],
    bs: [[f64; 9]; 2],
    area: f64,
    dnx: [f64; 3],
    dny: [f64; 3],
}

fn tri_rows(xy: &[[f64; 2]; 4]) -> TRows {
    let (x, y) = ([xy[0][0], xy[1][0], xy[2][0]], [xy[0][1], xy[1][1], xy[2][1]]);
    let area = 0.5 * ((x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]));
    let b = [y[1] - y[2], y[2] - y[0], y[0] - y[1]];
    let c = [x[2] - x[1], x[0] - x[2], x[1] - x[0]];
    let mut dnx = [0.0; 3];
    let mut dny = [0.0; 3];
    let mut bm = [[0.0; 6]; 3];
    let mut bb = [[0.0; 9]; 3];
    for i in 0..3 {
        dnx[i] = b[i] / (2.0 * area);
        dny[i] = c[i] / (2.0 * area);
        bm[0][2 * i] = dnx[i];
        bm[1][2 * i + 1] = dny[i];
        bm[2][2 * i] = dny[i];
        bm[2][2 * i + 1] = dnx[i];
        bb[0][3 * i + 2] = dnx[i];
        bb[1][3 * i + 1] = -dny[i];
        bb[2][3 * i + 2] = dny[i];
        bb[2][3 * i + 1] = -dnx[i];
    }
    // DSG3: shear gaps relative to node 0, gamma = grad of the linearly interpolated gap field
    let mut gap = [[0.0; 9]; 3];
    for i in 1..3 {
        let (dx, dy) = (x[i] - x[0], y[i] - y[0]);
        gap[i][3 * i] += 1.0;
        gap[i][0] -= 1.0;
        gap[i][2] += 0.5 * dx;
        gap[i][3 * i + 2] += 0.5 * dx;
        gap[i][1] -= 0.5 * dy;
        gap[i][3 * i + 1] -= 0.5 * dy;
    }
    let mut bs = [[0.0; 9]; 2];
    for k in 0..9 {
        bs[0][k] = dnx[1] * gap[1][k] + dnx[2] * gap[2][k];
        bs[1][k] = dny[1] * gap[1][k] + dny[2] * gap[2][k];
    }
    TRows { bm, bb, bs, area, dnx, dny }
}

fn tri_local(f: &Frame, t: f64, m: &Mat) -> Vec<f64> {
    let n = 18;
    let q = tri_rows(&f.xy);
    let dm = m.scaled(t);
    let db = m.scaled(t * t * t / 12.0);
    let gs = KAPPA * m.g * t;
    let mut km = [[0.0; 6]; 6];
    let mut kb = [[0.0; 9]; 9];
    add_atdb(&mut km, &q.bm, &dm, &q.bm, q.area);
    add_atdb(&mut kb, &q.bb, &db, &q.bb, q.area);
    add_atdb(&mut kb, &q.bs, &[[gs, 0.0], [0.0, gs]], &q.bs, q.area);
    let mut ke = vec![0.0; n * n];
    for i in 0..6 {
        for j in 0..6 {
            put(&mut ke, n, 6 * (i / 2) + i % 2, 6 * (j / 2) + j % 2, km[i][j]);
        }
    }
    for i in 0..9 {
        for j in 0..9 {
            put(&mut ke, n, 6 * (i / 3) + 2 + i % 3, 6 * (j / 3) + 2 + j % 3, kb[i][j]);
        }
    }
    let mut omega = [0.0; 6];
    for i in 0..3 {
        omega[2 * i] = -0.5 * q.dny[i];
        omega[2 * i + 1] = 0.5 * q.dnx[i];
    }
    add_drilling(&mut ke, 3, &omega, drill_stiffness(m.g, t, q.area));
    ke
}

/// Local equivalent nodal loads of a uniform thermal strain `eth` (membrane, both normal components) and free
/// curvature `kth` (bending): `integral Bᵀ D eps_th`.
fn thermal_local(f: &Frame, t: f64, m: &Mat, eth: f64, kth: f64) -> Vec<f64> {
    let n = 6 * f.nn;
    let mut out = vec![0.0; n];
    let nm = matvec3(&m.scaled(t), [eth, eth, 0.0]);
    let mb = matvec3(&m.scaled(t * t * t / 12.0), [kth, kth, 0.0]);
    let mut add = |bm: &[&[f64]], bb: &[&[f64]], w: f64| {
        for (j, o) in (0..bm[0].len()).map(|j| (j, 6 * (j / 2) + j % 2)) {
            out[o] += w * (0..3).map(|k| bm[k][j] * nm[k]).sum::<f64>();
        }
        for (j, o) in (0..bb[0].len()).map(|j| (j, 6 * (j / 3) + 2 + j % 3)) {
            out[o] += w * (0..3).map(|k| bb[k][j] * mb[k]).sum::<f64>();
        }
    };
    if f.nn == 4 {
        let g = 1.0 / 3f64.sqrt();
        for &(r, s) in &[(-g, -g), (g, -g), (g, g), (-g, g)] {
            let q = quad_rows(&f.xy, r, s);
            let bm: Vec<&[f64]> = q.bm.iter().map(|r| &r[..]).collect();
            let bb: Vec<&[f64]> = q.bb.iter().map(|r| &r[..]).collect();
            add(&bm, &bb, q.det);
        }
    } else {
        let q = tri_rows(&f.xy);
        let bm: Vec<&[f64]> = q.bm.iter().map(|r| &r[..]).collect();
        let bb: Vec<&[f64]> = q.bb.iter().map(|r| &r[..]).collect();
        add(&bm, &bb, q.area);
    }
    out
}

// ----------------------------------------------------------------------------------------------------------------
// Public element-level API (used by the tests: rigid-body checks)

fn global_stiffness(x: &[V3], t: f64, e: f64, nu: f64) -> Result<Vec<f64>> {
    let m = Mat { e, nu, g: e / (2.0 * (1.0 + nu)) };
    let f = make_frame(x).ok_or_else(|| FemError::Input("degenerate shell element".into()))?;
    let kl = if x.len() == 4 { quad_local(&f, t, &m).0 } else { tri_local(&f, t, &m) };
    Ok(transform(&kl, &f.t_matrix(), 6 * x.len()))
}

/// Global 24×24 stiffness (row-major, DOF order `ux uy uz rx ry rz` per node) of one quad. `e` in Pa.
pub fn quad_stiffness(x: [V3; 4], t: f64, e: f64, nu: f64) -> Result<Vec<f64>> {
    global_stiffness(&x, t, e, nu)
}

/// Global 18×18 stiffness of one triangle.
pub fn tri_stiffness(x: [V3; 3], t: f64, e: f64, nu: f64) -> Result<Vec<f64>> {
    global_stiffness(&x, t, e, nu)
}

// ----------------------------------------------------------------------------------------------------------------
// Stress recovery

struct Point {
    eps: [f64; 3],
    kap: [f64; 3],
    gam: [f64; 2],
}

struct Elem {
    nn: usize,
    nodes: [usize; 4],
    frame: Frame,
    t: f64,
    pressure: f64,
    ke: Vec<f64>,
    ta: [[f64; 8]; 4],
    /// Thermal initial membrane strain `alpha dT` and free curvature `alpha dT_grad / t`.
    th_eps: f64,
    th_kap: f64,
}

impl Elem {
    fn dofs(&self) -> Vec<usize> {
        let mut d = Vec::with_capacity(6 * self.nn);
        for i in 0..self.nn {
            for k in 0..6 {
                d.push(6 * self.nodes[i] + k);
            }
        }
        d
    }

    fn eval(&self, ul: &[f64], r: f64, s: f64) -> Point {
        let nn = self.nn;
        let mut uv = [0.0; 8];
        let mut pl = [0.0; 12];
        for i in 0..nn {
            uv[2 * i] = ul[6 * i];
            uv[2 * i + 1] = ul[6 * i + 1];
            pl[3 * i] = ul[6 * i + 2];
            pl[3 * i + 1] = ul[6 * i + 3];
            pl[3 * i + 2] = ul[6 * i + 4];
        }
        let mut eps = [0.0; 3];
        let mut kap = [0.0; 3];
        let mut gam = [0.0; 2];
        if nn == 4 {
            let q = quad_rows(&self.frame.xy, r, s);
            let mut alpha = [0.0; 4];
            for a in 0..4 {
                for j in 0..8 {
                    alpha[a] += self.ta[a][j] * uv[j];
                }
            }
            for k in 0..3 {
                for j in 0..8 {
                    eps[k] += q.bm[k][j] * uv[j];
                }
                for a in 0..4 {
                    eps[k] += q.gm[k][a] * alpha[a];
                }
                for j in 0..12 {
                    kap[k] += q.bb[k][j] * pl[j];
                }
            }
            for k in 0..2 {
                for j in 0..12 {
                    gam[k] += q.bs[k][j] * pl[j];
                }
            }
        } else {
            let q = tri_rows(&self.frame.xy);
            for k in 0..3 {
                for j in 0..6 {
                    eps[k] += q.bm[k][j] * uv[j];
                }
                for j in 0..9 {
                    kap[k] += q.bb[k][j] * pl[j];
                }
            }
            for k in 0..2 {
                for j in 0..9 {
                    gam[k] += q.bs[k][j] * pl[j];
                }
            }
        }
        for k in 0..2 {
            eps[k] -= self.th_eps;
            kap[k] -= self.th_kap;
        }
        Point { eps, kap, gam }
    }
}

fn vm_layer(p: &Point, z: f64, m: &Mat) -> f64 {
    let c = m.e / (1.0 - m.nu * m.nu);
    let ex = p.eps[0] + z * p.kap[0];
    let ey = p.eps[1] + z * p.kap[1];
    let gxy = p.eps[2] + z * p.kap[2];
    let sx = c * (ex + m.nu * ey);
    let sy = c * (ey + m.nu * ex);
    let txy = m.g * gxy;
    (sx * sx - sx * sy + sy * sy + 3.0 * txy * txy).sqrt()
}

fn vm_mid(p: &Point, m: &Mat) -> f64 {
    let base = vm_layer(p, 0.0, m);
    let tau = 1.5 * KAPPA * m.g * (p.gam[0].hypot(p.gam[1]));
    (base * base + 3.0 * tau * tau).sqrt()
}

/// Largest Tresca stress over top / mid / bottom layer (mid incl. parabolic transverse shear).
fn tresca_point(p: &Point, m: &Mat, t: f64) -> f64 {
    let c = m.e / (1.0 - m.nu * m.nu);
    let mut best = 0.0f64;
    for (z, shear) in [(1.0, false), (0.0, true), (-1.0, false)] {
        let z = z * 0.5 * t;
        let (ex, ey, gxy) = (p.eps[0] + z * p.kap[0], p.eps[1] + z * p.kap[1], p.eps[2] + z * p.kap[2]);
        let (sx, sy) = (c * (ex + m.nu * ey), c * (ey + m.nu * ex));
        let (tx, ty) = if shear { (1.5 * KAPPA * m.g * p.gam[0], 1.5 * KAPPA * m.g * p.gam[1]) } else { (0.0, 0.0) };
        best = best.max(crate::design::tresca(&[sx, sy, 0.0, m.g * gxy, ty, tx]));
    }
    best
}

fn matvec3(d: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    let mut o = [0.0; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i] += d[i][j] * v[j];
        }
    }
    o
}

// ----------------------------------------------------------------------------------------------------------------
// Skyline Cholesky

struct Skyline {
    first: Vec<usize>,
    ptr: Vec<usize>,
    a: Vec<f64>,
}

impl Skyline {
    fn new(first: Vec<usize>) -> Result<Skyline> {
        let n = first.len();
        let mut ptr = vec![0usize; n + 1];
        for i in 0..n {
            ptr[i + 1] = ptr[i] + (i - first[i] + 1);
        }
        if ptr[n] > 160_000_000 {
            return Err(FemError::Model(format!("shell model too large for the skyline solver ({} stored entries); coarsen the mesh", ptr[n])));
        }
        let a = vec![0.0; ptr[n]];
        Ok(Skyline { first, ptr, a })
    }

    fn add(&mut self, i: usize, j: usize, v: f64) {
        let idx = self.ptr[i] + j - self.first[i];
        self.a[idx] += v;
    }

    fn factor(&mut self) -> Result<()> {
        let n = self.first.len();
        let diag0: Vec<f64> = (0..n).map(|i| self.a[self.ptr[i + 1] - 1]).collect();
        for i in 0..n {
            let fi = self.first[i];
            let base_i = self.ptr[i];
            for j in fi..=i {
                let fj = self.first[j];
                let k0 = fi.max(fj);
                let (head, tail) = self.a.split_at_mut(base_i);
                let row_i = &mut tail[..i - fi + 1];
                let mut s = row_i[j - fi];
                if j < i {
                    let row_j = &head[self.ptr[j]..self.ptr[j + 1]];
                    for k in k0..j {
                        s -= row_i[k - fi] * row_j[k - fj];
                    }
                    row_i[j - fi] = s / row_j[j - fj];
                } else {
                    for k in k0..j {
                        s -= row_i[k - fi] * row_i[k - fi];
                    }
                    if s <= 1e-12 * diag0[i] || !s.is_finite() {
                        return Err(FemError::Model("shell model is unstable (singular stiffness): add supports that remove all rigid-body motions".into()));
                    }
                    row_i[j - fi] = s.sqrt();
                }
            }
        }
        Ok(())
    }

    fn solve(&self, b: &mut [f64]) {
        let n = self.first.len();
        for i in 0..n {
            let fi = self.first[i];
            let row = &self.a[self.ptr[i]..self.ptr[i + 1]];
            let mut s = b[i];
            for k in fi..i {
                s -= row[k - fi] * b[k];
            }
            b[i] = s / row[i - fi];
        }
        for i in (0..n).rev() {
            let fi = self.first[i];
            let row = &self.a[self.ptr[i]..self.ptr[i + 1]];
            b[i] /= row[i - fi];
            let bi = b[i];
            for k in fi..i {
                b[k] -= row[k - fi] * bi;
            }
        }
    }
}

/// Reverse Cuthill-McKee order (new -> old node).
fn rcm(n: usize, adj: &[Vec<usize>]) -> Vec<usize> {
    let mut seen = vec![false; n];
    let mut order = Vec::with_capacity(n);
    let mut starts: Vec<usize> = (0..n).collect();
    starts.sort_by_key(|&i| adj[i].len());
    for &s in &starts {
        if seen[s] {
            continue;
        }
        seen[s] = true;
        let mut head = order.len();
        order.push(s);
        while head < order.len() {
            let v = order[head];
            head += 1;
            let mut nb: Vec<usize> = adj[v].iter().copied().filter(|&w| !seen[w]).collect();
            nb.sort_by_key(|&w| adj[w].len());
            for w in nb {
                seen[w] = true;
                order.push(w);
            }
        }
    }
    order.reverse();
    order
}

fn internal_forces(elems: &[Elem], u: &[f64]) -> Vec<f64> {
    let mut f = vec![0.0; u.len()];
    for e in elems {
        let d = e.dofs();
        let n = d.len();
        for i in 0..n {
            let mut s = 0.0;
            for j in 0..n {
                s += e.ke[i * n + j] * u[d[j]];
            }
            f[d[i]] += s;
        }
    }
    f
}

// ----------------------------------------------------------------------------------------------------------------
// Solve

fn length_scale(unit: &Option<String>) -> Result<f64> {
    match unit.as_deref().map(|s| s.trim().to_ascii_lowercase()) {
        None => Ok(1.0),
        Some(u) => match u.as_str() {
            "" | "m" => Ok(1.0),
            "cm" => Ok(0.01),
            "mm" => Ok(0.001),
            o => Err(FemError::Input(format!("shell unit '{o}' (m|cm|mm)"))),
        },
    }
}

/// Linear-static shell analysis.
pub fn solve_shell(inp: &ShellInput) -> Result<ShellResult> {
    let t0 = crate::now_ms();
    let sc = length_scale(&inp.unit)?;
    let (name, e_gpa, nu, yield_mpa, preset_density, alpha_mat) = {
        let p = match &inp.material {
            Some(n) => Some(get_material(n).ok_or_else(|| FemError::Input(format!("unknown material '{n}' (see fem_materials)")))?),
            None => None,
        };
        let e = inp.e_gpa.or(p.as_ref().map(|m| m.e_gpa)).ok_or_else(|| FemError::Input("shell: set 'material' or 'e_gpa'".into()))?;
        let nu = inp.nu.or(p.as_ref().map(|m| m.poisson)).unwrap_or(0.3);
        (
            p.as_ref().map(|m| m.id.clone()).unwrap_or_else(|| "custom".into()),
            e,
            nu,
            inp.yield_mpa.or(p.as_ref().map(|m| m.yield_mpa)),
            p.as_ref().map(|m| m.density),
            p.as_ref().map_or(0.0, |m| m.alpha),
        )
    };
    if !(e_gpa.is_finite() && e_gpa > 0.0) || !(nu.is_finite() && (0.0..0.5).contains(&nu)) {
        return Err(FemError::Input("shell: need E > 0 and 0 <= nu < 0.5".into()));
    }
    let density = inp.density.or(preset_density).unwrap_or(0.0);
    let mat = Mat { e: e_gpa * 1e9, nu, g: e_gpa * 1e9 / (2.0 * (1.0 + nu)) };

    let nnodes = inp.nodes.len();
    if nnodes == 0 || inp.quads.len() + inp.tris.len() == 0 {
        return Err(FemError::Input("shell: need nodes and at least one quad/tri".into()));
    }
    let mut xs: Vec<V3> = Vec::with_capacity(nnodes);
    for p in &inp.nodes {
        if !p.iter().all(|v| v.is_finite()) {
            return Err(FemError::Input("shell: non-finite node coordinate".into()));
        }
        xs.push([p[0] * sc, p[1] * sc, p[2] * sc]);
    }
    let mut warnings = Vec::new();

    // ---- thermal
    let (dt_mean, dt_grad) = (inp.delta_t.unwrap_or(0.0), inp.delta_t_gradient.unwrap_or(0.0));
    if !(dt_mean.is_finite() && dt_grad.is_finite()) {
        return Err(FemError::Input("delta_t / delta_t_gradient must be finite".into()));
    }
    let alpha = inp.alpha.unwrap_or(alpha_mat);
    if (dt_mean != 0.0 || dt_grad != 0.0) && !(alpha.is_finite() && alpha > 0.0) {
        return Err(FemError::Input("thermal loads need a thermal expansion coefficient alpha > 0 (give alpha)".into()));
    }

    // ---- elements
    let mut specs: Vec<(Vec<usize>, f64, f64)> = Vec::new();
    for q in &inp.quads {
        specs.push((q.n.to_vec(), q.t, q.pressure));
    }
    for q in &inp.tris {
        specs.push((q.n.to_vec(), q.t, q.pressure));
    }
    let mut elems: Vec<Elem> = Vec::with_capacity(specs.len());
    let mut used = vec![false; nnodes];
    let mut mass = 0.0;
    let mut max_aspect = 0.0f64;
    for (ei, (n, t, p)) in specs.iter().enumerate() {
        let t = *t * sc;
        if !(t.is_finite() && t > 0.0) {
            return Err(FemError::Input(format!("shell element {ei}: thickness must be > 0")));
        }
        if let Some(&bad) = n.iter().find(|&&i| i >= nnodes) {
            return Err(FemError::Input(format!("shell element {ei}: node index {bad} out of range")));
        }
        let x: Vec<V3> = n.iter().map(|&i| xs[i]).collect();
        let frame = make_frame(&x).ok_or_else(|| FemError::Input(format!("shell element {ei} is degenerate")))?;
        let (ke_l, ta) = if n.len() == 4 { quad_local(&frame, t, &mat) } else { (tri_local(&frame, t, &mat), [[0.0; 8]; 4]) };
        let ke = transform(&ke_l, &frame.t_matrix(), 6 * n.len());
        let mut nodes = [0usize; 4];
        for (k, &i) in n.iter().enumerate() {
            nodes[k] = i;
            used[i] = true;
        }
        // geometry warnings
        let ext = |a: usize, b: usize| norm(sub(x[a], x[b]));
        let (lmin, lmax) = (0..n.len()).map(|i| ext(i, (i + 1) % n.len())).fold((f64::MAX, 0.0f64), |(lo, hi), l| (lo.min(l), hi.max(l)));
        max_aspect = max_aspect.max(lmax / lmin.max(1e-300));
        // area (3-D) for mass
        let area = if n.len() == 4 {
            0.5 * norm(cross(sub(x[2], x[0]), sub(x[3], x[1])))
        } else {
            0.5 * norm(cross(sub(x[1], x[0]), sub(x[2], x[0])))
        };
        mass += density * t * area;
        elems.push(Elem { nn: n.len(), nodes, frame, t, pressure: *p, ke, ta, th_eps: alpha * dt_mean, th_kap: alpha * dt_grad / t });
    }
    if max_aspect > 10.0 {
        warnings.push(format!("element aspect ratio up to {max_aspect:.0}: refine or regularise the mesh"));
    }
    let nu_unused = used.iter().filter(|&&u| !u).count();
    if nu_unused > 0 {
        warnings.push(format!("{nu_unused} node(s) not used by any element are ignored"));
    }

    // ---- loads
    let ndof = 6 * nnodes;
    let mut f = vec![0.0; ndof];
    for l in &inp.loads {
        if l.node >= nnodes {
            return Err(FemError::Input(format!("load node {} out of range", l.node)));
        }
        for k in 0..3 {
            f[6 * l.node + k] += l.force[k];
            f[6 * l.node + 3 + k] += l.moment[k];
        }
    }
    for e in &elems {
        if e.th_eps != 0.0 || e.th_kap != 0.0 {
            let fl = thermal_local(&e.frame, e.t, &mat, e.th_eps, e.th_kap);
            let t = e.frame.t_matrix();
            let n = 6 * e.nn;
            for i in 0..e.nn {
                for k in 0..6 {
                    f[6 * e.nodes[i] + k] += (0..n).map(|r| t[r * n + 6 * i + k] * fl[r]).sum::<f64>();
                }
            }
        }
    }
    let grav = inp.gravity.unwrap_or([0.0; 3]);
    if inp.gravity.is_some() && density <= 0.0 {
        warnings.push("gravity given but density is 0: no self-weight applied".into());
    }
    for e in &elems {
        let x: Vec<V3> = (0..e.nn).map(|i| xs[e.nodes[i]]).collect();
        let rho_t = density * e.t;
        if e.nn == 4 {
            let g = 1.0 / 3f64.sqrt();
            for &(r, s) in &[(-g, -g), (g, -g), (g, g), (-g, g)] {
                let mut xr = [0.0; 3];
                let mut xs_ = [0.0; 3];
                let mut nv = [0.0; 4];
                for i in 0..4 {
                    let (ri, si) = SIGN[i];
                    nv[i] = 0.25 * (1.0 + ri * r) * (1.0 + si * s);
                    for k in 0..3 {
                        xr[k] += 0.25 * ri * (1.0 + si * s) * x[i][k];
                        xs_[k] += 0.25 * si * (1.0 + ri * r) * x[i][k];
                    }
                }
                let av = cross(xr, xs_);
                let al = norm(av);
                for i in 0..4 {
                    for k in 0..3 {
                        f[6 * e.nodes[i] + k] += nv[i] * (e.pressure * av[k] + rho_t * grav[k] * al);
                    }
                }
            }
        } else {
            let av = cross(sub(x[1], x[0]), sub(x[2], x[0]));
            let al = norm(av) * 0.5;
            for i in 0..3 {
                for k in 0..3 {
                    f[6 * e.nodes[i] + k] += (e.pressure * 0.5 * av[k] + rho_t * grav[k] * al) / 3.0;
                }
            }
        }
    }

    // ---- constraints
    let mut fixed = vec![false; ndof];
    for (i, u) in used.iter().enumerate() {
        if !u {
            for k in 0..6 {
                fixed[6 * i + k] = true;
            }
        }
    }
    for s in &inp.supports {
        if s.node >= nnodes {
            return Err(FemError::Input(format!("support node {} out of range", s.node)));
        }
        for k in 0..6 {
            if s.fixed[k] {
                fixed[6 * s.node + k] = true;
            }
        }
    }

    // ---- numbering + skyline
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); nnodes];
    for e in &elems {
        for a in 0..e.nn {
            for b in 0..e.nn {
                if a != b {
                    adj[e.nodes[a]].push(e.nodes[b]);
                }
            }
        }
    }
    for a in adj.iter_mut() {
        a.sort_unstable();
        a.dedup();
    }
    let order = rcm(nnodes, &adj);
    let mut free_of = vec![usize::MAX; ndof];
    let mut nfree = 0;
    for &node in &order {
        for k in 0..6 {
            if !fixed[6 * node + k] {
                free_of[6 * node + k] = nfree;
                nfree += 1;
            }
        }
    }
    if nfree == 0 {
        return Err(FemError::Model("shell: every DOF is constrained".into()));
    }
    let mut first: Vec<usize> = (0..nfree).collect();
    for e in &elems {
        let ids: Vec<usize> = e.dofs().iter().map(|&d| free_of[d]).filter(|&i| i != usize::MAX).collect();
        if let Some(&mn) = ids.iter().min() {
            for &i in &ids {
                first[i] = first[i].min(mn);
            }
        }
    }
    let mut sky = Skyline::new(first)?;
    for e in &elems {
        let d = e.dofs();
        let n = d.len();
        for a in 0..n {
            let ia = free_of[d[a]];
            if ia == usize::MAX {
                continue;
            }
            for b in 0..n {
                let ib = free_of[d[b]];
                if ib != usize::MAX && ib <= ia {
                    sky.add(ia, ib, e.ke[a * n + b]);
                }
            }
        }
    }
    sky.factor()?;

    let mut rhs = vec![0.0; nfree];
    let mut fnorm = 0.0;
    for d in 0..ndof {
        if free_of[d] != usize::MAX {
            rhs[free_of[d]] = f[d];
            fnorm += f[d] * f[d];
        }
    }
    let mut u = vec![0.0; ndof];
    let mut sol = rhs.clone();
    sky.solve(&mut sol);
    for d in 0..ndof {
        if free_of[d] != usize::MAX {
            u[d] = sol[free_of[d]];
        }
    }
    let mut residual = 0.0;
    for _ in 0..3 {
        let fi = internal_forces(&elems, &u);
        let mut res = vec![0.0; nfree];
        let mut rn = 0.0;
        for d in 0..ndof {
            if free_of[d] != usize::MAX {
                let r = f[d] - fi[d];
                res[free_of[d]] = r;
                rn += r * r;
            }
        }
        residual = if fnorm > 0.0 { (rn / fnorm).sqrt() } else { rn.sqrt() };
        if residual < 1e-14 {
            break;
        }
        sky.solve(&mut res);
        for d in 0..ndof {
            if free_of[d] != usize::MAX {
                u[d] += res[free_of[d]];
            }
        }
    }

    // ---- reactions + equilibrium
    let fint = internal_forces(&elems, &u);
    let mut reactions = Vec::new();
    let mut r_all = vec![0.0; ndof];
    for node in 0..nnodes {
        if !used[node] {
            continue;
        }
        let mut any = false;
        for k in 0..6 {
            if fixed[6 * node + k] {
                r_all[6 * node + k] = fint[6 * node + k] - f[6 * node + k];
                any = true;
            }
        }
        if any {
            reactions.push(ShellReaction {
                node,
                force_n: [r_all[6 * node], r_all[6 * node + 1], r_all[6 * node + 2]],
                moment_nm: [r_all[6 * node + 3], r_all[6 * node + 4], r_all[6 * node + 5]],
            });
        }
    }
    let (mut sf, mut sm) = ([0.0; 3], [0.0; 3]);
    let (mut fscale, mut mscale) = (0.0, 0.0);
    for node in 0..nnodes {
        let ft = [f[6 * node] + r_all[6 * node], f[6 * node + 1] + r_all[6 * node + 1], f[6 * node + 2] + r_all[6 * node + 2]];
        let mt = [f[6 * node + 3] + r_all[6 * node + 3], f[6 * node + 4] + r_all[6 * node + 4], f[6 * node + 5] + r_all[6 * node + 5]];
        let fa = [f[6 * node], f[6 * node + 1], f[6 * node + 2]];
        let ma = [f[6 * node + 3], f[6 * node + 4], f[6 * node + 5]];
        let c = cross(xs[node], ft);
        for k in 0..3 {
            sf[k] += ft[k];
            sm[k] += c[k] + mt[k];
        }
        fscale += norm(fa);
        mscale += norm(cross(xs[node], fa)) + norm(ma);
    }
    let eq_f = if fscale > 0.0 { norm(sf) / fscale } else { norm(sf) };
    let eq_m = if mscale > 0.0 { norm(sm) / mscale } else { norm(sm) };
    let equilibrium_error = eq_f.max(eq_m);

    // ---- results
    let displacements: Vec<V3> = (0..nnodes).map(|i| [u[6 * i], u[6 * i + 1], u[6 * i + 2]]).collect();
    let rotations: Vec<V3> = (0..nnodes).map(|i| [u[6 * i + 3], u[6 * i + 4], u[6 * i + 5]]).collect();
    let (mut umax, mut umax_node) = (0.0f64, 0usize);
    for (i, d) in displacements.iter().enumerate() {
        if norm(*d) > umax {
            umax = norm(*d);
            umax_node = i;
        }
    }
    let g = 1.0 / 3f64.sqrt();
    let gauss = [(-g, -g), (g, -g), (g, g), (-g, g)];
    let mut eres = Vec::with_capacity(elems.len());
    let mut nodal = vec![[0.0f64; 6]; nnodes];
    let mut cnt = vec![0.0f64; nnodes];
    let (mut vm_max, mut vm_el) = (0.0f64, 0usize);
    let mut tresca_max = 0.0f64;
    for (ei, e) in elems.iter().enumerate() {
        let mut ue = vec![0.0; 6 * e.nn];
        for (k, d) in e.dofs().iter().enumerate() {
            ue[k] = u[*d];
        }
        let ul = e.frame.to_local(&ue);
        let pts: Vec<(f64, f64)> = if e.nn == 4 { gauss.to_vec() } else { vec![(0.0, 0.0)] };
        let (mut vt, mut vmid, mut vb) = (0.0f64, 0.0f64, 0.0f64);
        for &(r, s) in &pts {
            let p = e.eval(&ul, r, s);
            vt = vt.max(vm_layer(&p, e.t / 2.0, &mat));
            vb = vb.max(vm_layer(&p, -e.t / 2.0, &mat));
            vmid = vmid.max(vm_mid(&p, &mat));
            tresca_max = tresca_max.max(tresca_point(&p, &mat, e.t));
        }
        let pc = e.eval(&ul, 0.0, 0.0);
        let moment = matvec3(&mat.scaled(e.t * e.t * e.t / 12.0), pc.kap);
        let membrane = matvec3(&mat.scaled(e.t), pc.eps);
        // nodal moment tensors (corner values) embedded in global axes
        let (e1, e2) = (e.frame.r[0], e.frame.r[1]);
        for i in 0..e.nn {
            let kap = if e.nn == 4 { e.eval(&ul, SIGN[i].0, SIGN[i].1).kap } else { pc.kap };
            let m = matvec3(&mat.scaled(e.t * e.t * e.t / 12.0), kap);
            let mut t = [0.0; 6];
            let comp = |a: usize, b: usize| m[0] * e1[a] * e1[b] + m[1] * e2[a] * e2[b] + m[2] * (e1[a] * e2[b] + e2[a] * e1[b]);
            t[0] = comp(0, 0);
            t[1] = comp(1, 1);
            t[2] = comp(2, 2);
            t[3] = comp(0, 1);
            t[4] = comp(1, 2);
            t[5] = comp(2, 0);
            let node = e.nodes[i];
            for k in 0..6 {
                nodal[node][k] += t[k];
            }
            cnt[node] += 1.0;
        }
        let vm = vt.max(vmid).max(vb);
        if vm > vm_max {
            vm_max = vm;
            vm_el = ei;
        }
        eres.push(ShellElemResult {
            kind: if e.nn == 4 { "quad".into() } else { "tri".into() },
            vm_top_mpa: vt / 1e6,
            vm_mid_mpa: vmid / 1e6,
            vm_bot_mpa: vb / 1e6,
            vm_mpa: vm / 1e6,
            moment,
            membrane,
        });
    }
    for (i, n) in nodal.iter_mut().enumerate() {
        if cnt[i] > 0.0 {
            for v in n.iter_mut() {
                *v /= cnt[i];
            }
        }
    }
    let tmin = elems.iter().map(|e| e.t).fold(f64::MAX, f64::min);
    if umax > 0.5 * tmin {
        warnings.push(format!("max displacement {:.3e} m exceeds half the thinnest wall ({:.3e} m): linear theory ignores membrane stiffening, treat results as conservative/indicative", umax, tmin));
    }
    let vm_mpa = vm_max / 1e6;
    let tresca_mpa = tresca_max / 1e6;
    let use_tresca = match inp.criterion.as_deref().map(str::trim) {
        None | Some("" | "von_mises" | "vm") => false,
        Some("tresca") => true,
        Some(o) => return Err(FemError::Input(format!("criterion '{o}' (von_mises|tresca)"))),
    };
    let required_sf = inp.required_sf.unwrap_or(1.5);
    if !(required_sf.is_finite() && required_sf > 0.0) {
        return Err(FemError::Input("required_sf must be > 0".into()));
    }
    let design = if use_tresca { tresca_mpa } else { vm_mpa };
    let safety_factor = yield_mpa.map(|y| if design > 0.0 { y / design } else { f64::INFINITY });
    let max_deflection_mm = match &inp.max_deflection {
        None | Some(serde_json::Value::Null) => None,
        Some(serde_json::Value::Number(n)) => Some(n.as_f64().unwrap_or(f64::NAN)),
        Some(serde_json::Value::String(t)) => {
            let x = t.trim().strip_prefix("L/").or_else(|| t.trim().strip_prefix("l/")).and_then(|r| r.trim().parse::<f64>().ok());
            let x = x.ok_or_else(|| FemError::Input(format!("max_deflection '{t}': use mm or \"L/300\"")))?;
            let mut ext = 0.0f64;
            for k in 0..3 {
                let (lo, hi) = xs.iter().fold((f64::MAX, f64::MIN), |(lo, hi), p| (lo.min(p[k]), hi.max(p[k])));
                ext = ext.max(hi - lo);
            }
            Some(ext * 1e3 / x)
        }
        Some(_) => return Err(FemError::Input("max_deflection: number (mm) or \"L/x\"".into())),
    };
    if max_deflection_mm.is_some_and(|d| !(d.is_finite() && d > 0.0)) {
        return Err(FemError::Input("max_deflection must be > 0".into()));
    }
    let mut failed = Vec::new();
    if safety_factor.is_some_and(|sf| sf < required_sf) {
        failed.push("SF");
    }
    if max_deflection_mm.is_some_and(|d| umax * 1e3 > d) {
        failed.push("DEFLECTION");
    }
    let verdict = if failed.is_empty() { "OK".to_string() } else { failed.join("+") };
    Ok(ShellResult {
        material: name,
        e_gpa,
        poisson: nu,
        yield_mpa,
        nodes: nnodes,
        quads: inp.quads.len(),
        tris: inp.tris.len(),
        dofs: nfree,
        displacements,
        rotations,
        reactions,
        elements: eres,
        nodal_moment: nodal,
        umax_mm: umax * 1e3,
        umax_node,
        vm_max_mpa: vm_mpa,
        vm_max_element: vm_el,
        safety_factor,
        required_sf,
        criterion: if use_tresca { "tresca" } else { "von_mises" }.into(),
        tresca_max_mpa: tresca_mpa,
        max_deflection_mm,
        verdict,
        mass_kg: mass,
        equilibrium_error,
        residual,
        solve_ms: crate::now_ms() - t0,
        warnings,
    })
}

/// Parse the JSON input and solve.
pub fn solve_shell_json(text: &str) -> Result<ShellResult> {
    solve_shell(&ShellInput::from_json(text)?)
}
