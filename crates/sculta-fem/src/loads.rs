//! Load cases: total force, pressure, torque and self-weight, superposed into one nodal vector.
//!
//! All loads are applied to the free nodes only; load that would land on a clamped node goes
//! straight into the support and is dropped (so the reported totals are what the solve sees).

use crate::bc::{face_nodes, parse_selector, select_boundary_faces};
use crate::voxel::VoxelGrid;
use crate::{FemError, Result};
use sculta_core::math::Vec3;
use sculta_core::PolyMesh;
use serde::Serialize;

#[derive(Debug, Clone)]
pub enum Load {
    /// Total force (N) spread over the exposed voxel faces of `sel` by area.
    Force { sel: String, force: [f64; 3] },
    /// Pressure (MPa) pushing into the part on every exposed voxel face of `sel`.
    Pressure { sel: String, mpa: f64 },
    /// Torque (N·m) about an axis through `at` (model units; default the centroid of the
    /// selected nodes) as tangential forces on the nodes of `sel`.
    Torque { sel: String, t_nm: [f64; 3], at: Option<[f64; 3]> },
    /// Self-weight with acceleration `g` (m/s²) and the material density.
    Gravity { g: [f64; 3] },
    /// Thermal load: temperature change `dt + grad . (p - at) + radial * r` in K (`p`, `at`, `grad`, `radial` in model
    /// units; `r` = distance from the Z axis through `at`), isotropic initial strain `alpha * dT`. Loads add up.
    Thermal { dt: f64, grad: [f64; 3], at: [f64; 3], radial: f64 },
}

/// Sum of all thermal loads as one temperature field (`p` in model units).
#[derive(Debug, Clone)]
pub struct ThermalField {
    pub c: f64,
    pub g: [f64; 3],
    /// `(coefficient, axis x, axis y)` terms `coefficient * hypot(x - ax, y - ay)`.
    pub radial: Vec<(f64, f64, f64)>,
}

impl ThermalField {
    pub fn at(&self, p: [f64; 3]) -> f64 {
        let mut t = self.c + self.g[0] * p[0] + self.g[1] * p[1] + self.g[2] * p[2];
        for &(k, ax, ay) in &self.radial {
            t += k * (p[0] - ax).hypot(p[1] - ay);
        }
        t
    }
}

/// Combined thermal field of a load list, `None` when it has no thermal load.
pub fn thermal_field(loads: &[Load]) -> Option<ThermalField> {
    let mut out: Option<ThermalField> = None;
    for l in loads {
        if let Load::Thermal { dt, grad, at, radial } = l {
            let o = out.get_or_insert(ThermalField { c: 0.0, g: [0.0; 3], radial: Vec::new() });
            o.c += dt - grad[0] * at[0] - grad[1] * at[1] - grad[2] * at[2];
            for (acc, g) in o.g.iter_mut().zip(grad) {
                *acc += g;
            }
            if *radial != 0.0 {
                o.radial.push((*radial, at[0], at[1]));
            }
        }
    }
    out
}

/// Net effect of one load as applied to the free nodes (moment about the model origin).
#[derive(Debug, Clone, Serialize)]
pub struct LoadSummary {
    pub kind: String,
    pub selector: Option<String>,
    pub faces: usize,
    pub force_n: [f64; 3],
    pub moment_nm: [f64; 3],
}

/// Everything `assemble` needs to know about the discretisation.
pub struct Model<'a> {
    pub mesh: &'a PolyMesh,
    pub grid: &'a VoxelGrid,
    pub node_map: &'a [u32],
    pub node_grid: &'a [usize],
    pub elems: &'a [[u32; 8]],
    pub fixed: &'a [bool],
    /// Metres per model unit.
    pub unit_m: f64,
    /// kg/m³ (uniform; used when `elem_density` is `None`).
    pub density: f64,
    /// kg/m³ per element (assemblies with per-part materials).
    pub elem_density: Option<&'a [f64]>,
    /// `[E (Pa), nu, alpha (1/K)]` per element (thermal loads).
    pub elem_thermal: Option<&'a [[f64; 3]]>,
    /// Grid cell index of every element.
    pub elem_cell: &'a [usize],
    /// Filled volume fraction of every element (cut cells; 1.0 for full cells).
    pub elem_fill: &'a [f64],
}

pub struct Assembled {
    /// Nodal load vector in N, 3 per compact node.
    pub f: Vec<f64>,
    pub summaries: Vec<LoadSummary>,
    pub loaded_nodes: usize,
    pub force_n: [f64; 3],
    pub moment_nm: [f64; 3],
    /// Σ |f_i| over all nodes (scale for equilibrium errors).
    pub abs_sum: f64,
    /// Equivalent nodal forces of the thermal loads on ALL nodes (clamped ones too, for the reactions).
    pub f_thermal: Vec<f64>,
    pub warnings: Vec<String>,
    /// Exposed voxel faces `(cell, dir)` that carry a force / pressure / torque load.
    pub loaded_faces: Vec<(usize, usize)>,
}

fn parse_vec3(s: &str, what: &str) -> std::result::Result<[f64; 3], String> {
    let parts: Vec<&str> = s.split(',').map(str::trim).collect();
    if parts.len() != 3 {
        return Err(format!("{what} expects 3 comma-separated numbers (got '{s}')"));
    }
    let mut v = [0.0; 3];
    for (slot, p) in v.iter_mut().zip(&parts) {
        *slot = p
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .ok_or_else(|| format!("{what}: '{p}' is not a finite number"))?;
    }
    Ok(v)
}

impl Load {
    /// `SEL:MPA`, e.g. `r<15:10` or `tag:bore:2.5`.
    pub fn parse_pressure(s: &str) -> std::result::Result<Self, String> {
        let (sel, v) = s.rsplit_once(':').ok_or_else(|| format!("pressure expects SEL:MPA (got '{s}')"))?;
        let mpa = v
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .ok_or_else(|| format!("pressure: '{v}' is not a number"))?;
        Ok(Load::Pressure { sel: sel.trim().to_string(), mpa })
    }

    /// `SEL:Tx,Ty,Tz` or `SEL:Tx,Ty,Tz@x,y,z` (axis point in model units).
    pub fn parse_torque(s: &str) -> std::result::Result<Self, String> {
        let (head, at) = match s.rsplit_once('@') {
            Some((h, a)) => (h, Some(parse_vec3(a, "torque axis point")?)),
            None => (s, None),
        };
        let (sel, v) = head
            .rsplit_once(':')
            .ok_or_else(|| format!("torque expects SEL:Tx,Ty,Tz[@x,y,z] (got '{s}')"))?;
        Ok(Load::Torque { sel: sel.trim().to_string(), t_nm: parse_vec3(v, "torque")?, at })
    }

    /// `DT[:gx,gy,gz[,gr]][@x,y,z]`: uniform K, plus an optional linear field (gradient in K per model unit) and a
    /// radial term `gr * r` (distance from the Z axis), all about the point `x,y,z` (default origin).
    pub fn parse_thermal(s: &str) -> std::result::Result<Self, String> {
        let (body, at) = match s.rsplit_once('@') {
            Some((b, a)) => (b, parse_vec3(a, "thermal reference point")?),
            None => (s, [0.0; 3]),
        };
        let (dt_s, rest) = match body.split_once(':') {
            Some((a, b)) => (a, Some(b)),
            None => (body, None),
        };
        let dt = dt_s
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .ok_or_else(|| format!("thermal expects DT[:gx,gy,gz[,gr]][@x,y,z] (got '{s}')"))?;
        let (mut grad, mut radial) = ([0.0; 3], 0.0);
        if let Some(r) = rest {
            let parts: Vec<&str> = r.split(',').collect();
            if parts.len() == 4 {
                radial = parts[3].trim().parse::<f64>().ok().filter(|x| x.is_finite()).ok_or("thermal: radial term is not a number")?;
                grad = parse_vec3(&parts[..3].join(","), "thermal gradient")?;
            } else {
                grad = parse_vec3(r, "thermal gradient")?;
            }
        }
        Ok(Load::Thermal { dt, grad, at, radial })
    }

    /// `gx,gy,gz` in m/s².
    pub fn parse_gravity(s: &str) -> std::result::Result<Self, String> {
        Ok(Load::Gravity { g: parse_vec3(s, "gravity")? })
    }

    pub(crate) fn kind(&self) -> &'static str {
        match self {
            Load::Force { .. } => "force",
            Load::Pressure { .. } => "pressure",
            Load::Torque { .. } => "torque",
            Load::Gravity { .. } => "gravity",
            Load::Thermal { .. } => "thermal",
        }
    }

    pub(crate) fn selector(&self) -> Option<&str> {
        match self {
            Load::Force { sel, .. } | Load::Pressure { sel, .. } | Load::Torque { sel, .. } => Some(sel),
            Load::Gravity { .. } | Load::Thermal { .. } => None,
        }
    }

    /// Reject non-finite or all-zero magnitudes before any work is done.
    pub fn validate(&self) -> Result<()> {
        let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
        match self {
            Load::Force { force, .. } => {
                if !finite(force) {
                    return Err(FemError::Input("force must be finite".into()));
                }
                if force.iter().all(|&v| v == 0.0) {
                    return Err(FemError::Input("force is zero".into()));
                }
            }
            Load::Pressure { mpa, .. } => {
                if !mpa.is_finite() || *mpa == 0.0 {
                    return Err(FemError::Input("pressure must be finite and non-zero".into()));
                }
            }
            Load::Torque { t_nm, at, .. } => {
                if !finite(t_nm) || t_nm.iter().all(|&v| v == 0.0) {
                    return Err(FemError::Input("torque must be finite and non-zero".into()));
                }
                if at.is_some_and(|a| !finite(&a)) {
                    return Err(FemError::Input("torque axis point must be finite".into()));
                }
            }
            Load::Gravity { g } => {
                if !finite(g) || g.iter().all(|&v| v == 0.0) {
                    return Err(FemError::Input("gravity must be finite and non-zero".into()));
                }
            }
            Load::Thermal { dt, grad, at, radial } => {
                if !dt.is_finite() || !finite(grad) || !finite(at) || !radial.is_finite() {
                    return Err(FemError::Input("thermal load must be finite".into()));
                }
                if *dt == 0.0 && *radial == 0.0 && grad.iter().all(|&v| v == 0.0) {
                    return Err(FemError::Input("thermal load is zero".into()));
                }
            }
        }
        Ok(())
    }
}

/// Exposed voxel faces of a selector, with per-node area weights over the free nodes.
struct FaceLoadSet {
    faces: Vec<(usize, usize)>,
    mesh_faces: usize,
    /// Weight per compact node (0.25 per adjacent selected face corner); clamped nodes get 0.
    weight: Vec<f64>,
    dropped: usize,
}

fn face_set(m: &Model, sel: &str, n_nodes: usize) -> Result<FaceLoadSet> {
    let parsed = parse_selector(sel).map_err(|e| FemError::Input(format!("load: {e}")))?;
    let bs = select_boundary_faces(m.mesh, m.grid, &parsed);
    if bs.faces.is_empty() {
        return Err(FemError::Model(crate::bc::no_faces_with_extent(m.mesh, "load", sel, bs.mesh_faces, m.grid.h)));
    }
    let mut weight = vec![0.0; n_nodes];
    let mut dropped = 0;
    for &(cell, d) in &bs.faces {
        let (i, j, k) = m.grid.cell_ijk(cell);
        for g in face_nodes(m.grid, i, j, k, d) {
            let n = m.node_map[g];
            if n == u32::MAX {
                continue;
            }
            if m.fixed[n as usize] {
                dropped += 1;
            } else {
                weight[n as usize] += 0.25;
            }
        }
    }
    Ok(FaceLoadSet { faces: bs.faces, mesh_faces: bs.mesh_faces, weight, dropped })
}

/// Exact resultant of pressure `p` (Pa, positive = into the part) on the CAD faces selected by `sel`:
/// (force N, moment N·m about the model origin, total |p|·area N as magnitude scale). `None` when the selector
/// does not parse. A flat triangle's moment is `centroid x area-vector` exactly.
pub(crate) fn cad_pressure_resultant(mesh: &PolyMesh, unit_m: f64, sel: &str, p: f64) -> Option<(Vec3, Vec3, f64)> {
    let parsed = parse_selector(sel).ok()?;
    let mut f = Vec3::new(0.0, 0.0, 0.0);
    let mut mo = Vec3::new(0.0, 0.0, 0.0);
    let mut area = 0.0;
    for fi in parsed.select(mesh) {
        for [ia, ib, ic] in mesh.triangulate_face(fi) {
            let (a, b, c) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
            let av = (b - a).cross(c - a) * (0.5 * unit_m * unit_m);
            let cen = (a + b + c) * (unit_m / 3.0);
            f += av * (-p);
            mo += cen.cross(av) * (-p);
            area += av.len() * p.abs();
        }
    }
    Some((f, mo, area))
}

/// Area centroid (metres) of the CAD faces selected by `sel`; `None` when the selector does not parse or is empty.
pub(crate) fn cad_area_centroid(mesh: &PolyMesh, unit_m: f64, sel: &str) -> Option<Vec3> {
    let parsed = parse_selector(sel).ok()?;
    let (mut c, mut area) = (Vec3::new(0.0, 0.0, 0.0), 0.0);
    for fi in parsed.select(mesh) {
        for [ia, ib, ic] in mesh.triangulate_face(fi) {
            let (a, b, d) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
            let ar = (b - a).cross(d - a).len() * 0.5;
            c += (a + b + d) * (unit_m / 3.0 * ar);
            area += ar;
        }
    }
    (area > 0.0).then(|| c / area)
}

/// Add a correction to the nodal loads `fl` (3 per node) so that their resultant, plus `extra_f` / `extra_m`
/// already carried elsewhere (load absorbed by clamped nodes), equals `want_f` / `want_m` (moment about the
/// origin). The correction is `w_n (a + b x (r_n - c))` with `w_n` the nodal force magnitude, `c` the
/// weight centroid: it matches all six components and stays proportional to the existing load pattern.
/// Returns the relative deviation that was removed (force over `fscale`, moment over `fscale` times the
/// load extent, whichever is larger).
pub(crate) fn restore_resultant(
    pos: &[Vec3],
    fl: &mut [f64],
    extra: (Vec3, Vec3),
    want: (Vec3, Vec3),
    fscale: f64,
) -> Option<f64> {
    let n_nodes = pos.len();
    let (mut got_f, mut got_m) = extra;
    let mut w = vec![0.0; n_nodes];
    let (mut wsum, mut c) = (0.0, Vec3::new(0.0, 0.0, 0.0));
    for n in 0..n_nodes {
        let fv = Vec3::new(fl[3 * n], fl[3 * n + 1], fl[3 * n + 2]);
        got_f += fv;
        got_m += pos[n].cross(fv);
        w[n] = fv.len();
        wsum += w[n];
        c += pos[n] * w[n];
    }
    if wsum <= 0.0 || fscale <= 0.0 {
        return None;
    }
    c = c / wsum;
    let df = want.0 - got_f;
    let dm = want.1 - got_m;
    // Inertia-like tensor J = sum w (|rho|^2 I - rho rho^T) of the load pattern.
    let mut j = [[0.0f64; 3]; 3];
    let mut rms2 = 0.0;
    for n in 0..n_nodes {
        if w[n] == 0.0 {
            continue;
        }
        let r = pos[n] - c;
        let r2 = r.len_sq();
        rms2 += w[n] * r2;
        let rv = [r.x, r.y, r.z];
        for a in 0..3 {
            for b in 0..3 {
                j[a][b] += w[n] * (if a == b { r2 } else { 0.0 } - rv[a] * rv[b]);
            }
        }
    }
    let extent = (rms2 / wsum).sqrt().max(c.len());
    let dev = (df.len() / fscale).max(dm.len() / (fscale * extent.max(1e-12)));
    if dev < 1e-9 {
        return Some(dev);
    }
    // Moment still to supply about the weight centroid after the uniform part of the force correction.
    let rhs = dm - c.cross(df);
    let tr = (j[0][0] + j[1][1] + j[2][2]) / 3.0;
    let reg = 1e-6 * tr;
    let b = solve3(
        [[j[0][0] + reg, j[0][1], j[0][2]], [j[1][0], j[1][1] + reg, j[1][2]], [j[2][0], j[2][1], j[2][2] + reg]],
        [rhs.x, rhs.y, rhs.z],
    )
    .map_or(Vec3::new(0.0, 0.0, 0.0), |v| Vec3::new(v[0], v[1], v[2]));
    let a = df / wsum;
    for n in 0..n_nodes {
        if w[n] == 0.0 {
            continue;
        }
        let d = (a + b.cross(pos[n] - c)) * w[n];
        fl[3 * n] += d.x;
        fl[3 * n + 1] += d.y;
        fl[3 * n + 2] += d.z;
    }
    Some(dev)
}

fn solve3(m: [[f64; 3]; 3], r: [f64; 3]) -> Option<[f64; 3]> {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if det.abs() < 1e-300 {
        return None;
    }
    let col = |k: usize| {
        let mut t = m;
        for i in 0..3 {
            t[i][k] = r[i];
        }
        t[0][0] * (t[1][1] * t[2][2] - t[1][2] * t[2][1]) - t[0][1] * (t[1][0] * t[2][2] - t[1][2] * t[2][0])
            + t[0][2] * (t[1][0] * t[2][1] - t[1][1] * t[2][0])
    };
    Some([col(0) / det, col(1) / det, col(2) / det])
}

/// Quadrature points on the CAD triangles of the faces selected by `sel`: `(point, outward unit normal, area in
/// model units²)`. Triangles are split until their longest edge is at most `max_edge`; each leaf uses the 3-point
/// edge-midpoint rule (exact for quadratics).
fn cad_quadrature(mesh: &PolyMesh, sel: &crate::bc::Selector, max_edge: f64) -> Vec<(Vec3, Vec3, f64)> {
    // Halve the longest edge: the point count stays proportional to the area for slivers (long shaft facets),
    // where splitting into four grows with the square of the aspect ratio.
    fn rec(a: Vec3, b: Vec3, c: Vec3, n: Vec3, max_edge: f64, out: &mut Vec<(Vec3, Vec3, f64)>) {
        let (lab, lbc, lca) = ((b - a).len(), (c - b).len(), (a - c).len());
        if lab.max(lbc).max(lca) > max_edge {
            if lab >= lbc && lab >= lca {
                let m = (a + b) * 0.5;
                rec(a, m, c, n, max_edge, out);
                rec(m, b, c, n, max_edge, out);
            } else if lbc >= lca {
                let m = (b + c) * 0.5;
                rec(a, b, m, n, max_edge, out);
                rec(a, m, c, n, max_edge, out);
            } else {
                let m = (c + a) * 0.5;
                rec(a, b, m, n, max_edge, out);
                rec(m, b, c, n, max_edge, out);
            }
            return;
        }
        let ar = (b - a).cross(c - a).len() * 0.5;
        for p in [(a + b) * 0.5, (b + c) * 0.5, (c + a) * 0.5] {
            out.push((p, n, ar / 3.0));
        }
    }
    let mut out = Vec::new();
    for fi in sel.select(mesh) {
        for [ia, ib, ic] in mesh.triangulate_face(fi) {
            let (a, b, c) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
            let nv = (b - a).cross(c - a);
            let nl = nv.len();
            if nl < 1e-30 {
                continue;
            }
            rec(a, b, c, nv / nl, max_edge, &mut out);
        }
    }
    out
}

/// Distribute a point force `f` (N) acting at `p` (model units, on the CAD surface with outward normal `n`) onto the
/// 8 nodes of the element that contains it, with the trilinear shape functions (consistent nodal loads: the
/// resultant and the moment about any point are exact). The point sits on the surface, so the cell is searched
/// a little inward; `None` when no solid cell lies within one cell of it. Returns `(compact node, force)` pairs.
fn scatter_point(m: &Model, p: Vec3, n: Vec3, f: Vec3) -> Option<[(u32, Vec3); 8]> {
    const SX: [f64; 8] = [-1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0];
    const SY: [f64; 8] = [-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0];
    const SZ: [f64; 8] = [-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0];
    let h = m.grid.h;
    let mut cell = None;
    for d in [0.02, 0.25, 0.5, 0.75, 1.0] {
        let q = p - n * (d * h);
        let (i, j, k) = m.grid.cell_coords_of(q);
        if m.grid.is_solid_signed(i, j, k) {
            cell = Some((i as usize, j as usize, k as usize));
            break;
        }
    }
    let (i, j, k) = cell?;
    let o = m.grid.origin + Vec3::new(i as f64, j as f64, k as f64) * h;
    let xi = |v: f64| (2.0 * v / h - 1.0).clamp(-1.0, 1.0);
    let (a, b, c) = (xi(p.x - o.x), xi(p.y - o.y), xi(p.z - o.z));
    let gn = m.grid.cell_nodes(i, j, k);
    let mut out = [(u32::MAX, Vec3::new(0.0, 0.0, 0.0)); 8];
    for q in 0..8 {
        let w = (1.0 + SX[q] * a) * (1.0 + SY[q] * b) * (1.0 + SZ[q] * c) / 8.0;
        out[q] = (m.node_map[gn[q]], f * w);
    }
    Some(out)
}

fn node_pos(m: &Model, n: usize) -> Vec3 {
    m.grid.node_pos(m.node_grid[n])
}

/// Build the nodal load vector for all loads.
pub fn assemble(m: &Model, loads: &[Load]) -> Result<Assembled> {
    let n_nodes = m.node_grid.len();
    let mut f = vec![0.0; 3 * n_nodes];
    let mut f_thermal = vec![0.0; 3 * n_nodes];
    let mut summaries = Vec::new();
    let mut warnings = Vec::new();
    let mut loaded_faces: Vec<(usize, usize)> = Vec::new();
    let h_m = m.grid.h * m.unit_m;

    for load in loads {
        let mut fl = vec![0.0; 3 * n_nodes];
        let mut faces = 0usize;
        let mut is_thermal = false;
        match load {
            Load::Thermal { .. } => {
                is_thermal = true;
                let et = m.elem_thermal.ok_or_else(|| FemError::Input("thermal load without material data".into()))?;
                if et.iter().all(|x| x[2] == 0.0) {
                    return Err(FemError::Input(
                        "thermal load needs a thermal expansion coefficient alpha > 0 (set alpha for custom materials)".into(),
                    ));
                }
                let one = thermal_field(std::slice::from_ref(load)).expect("thermal load");
                let g1 = 1.0 / 3f64.sqrt();
                let hm = m.grid.h;
                for (e, el) in m.elems.iter().enumerate() {
                    let [e_pa, nu, alpha] = et[e];
                    let coef = e_pa * alpha / (1.0 - 2.0 * nu);
                    let c = m.grid.cell_center(m.elem_cell[e]).to_array();
                    for gp in 0..8 {
                        let (a, b, cc) = (
                            if gp & 1 == 0 { -g1 } else { g1 },
                            if gp & 2 == 0 { -g1 } else { g1 },
                            if gp & 4 == 0 { -g1 } else { g1 },
                        );
                        let t = one.at([c[0] + 0.5 * hm * a, c[1] + 0.5 * hm * b, c[2] + 0.5 * hm * cc]);
                        for (i, &node) in el.iter().enumerate() {
                            // corner signs follow the hexahedron node order of `VoxelGrid::cell_nodes`
                            const SX: [f64; 8] = [-1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0];
                            const SY: [f64; 8] = [-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0];
                            const SZ: [f64; 8] = [-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0];
                            let (sx, sy, sz) = (SX[i], SY[i], SZ[i]);
                            let (fx, fy, fz) = (1.0 + sx * a, 1.0 + sy * b, 1.0 + sz * cc);
                            // dN/dx dV = (2/h) sx fy fz / 8 * (h/2)^3
                            let w = coef * t * h_m * h_m / 32.0;
                            let nd = node as usize;
                            fl[3 * nd] += w * sx * fy * fz;
                            fl[3 * nd + 1] += w * fx * sy * fz;
                            fl[3 * nd + 2] += w * fx * fy * sz;
                        }
                    }
                }
            }
            Load::Force { sel, force } => {
                let fs = face_set(m, sel, n_nodes)?;
                loaded_faces.extend_from_slice(&fs.faces);
                faces = fs.mesh_faces;
                let w_sum: f64 = fs.weight.iter().sum();
                if w_sum == 0.0 {
                    return Err(FemError::Model("every load node is also fixed; the load would vanish".into()));
                }
                // Uniform traction F / A on the TRUE CAD surface, spread with the trilinear shape functions like a
                // pressure. In a cut cell the surface lies inside the cell, so a node far from the material gets
                // only its small shape-function share; the voxel-face corners would load it like a surface node.
                let parsed = parse_selector(sel).map_err(|e| FemError::Input(format!("load: {e}")))?;
                let quad = cad_quadrature(m.mesh, &parsed, 0.5 * m.grid.h);
                let area: f64 = quad.iter().map(|q| q.2).sum();
                let ft = Vec3::new(force[0], force[1], force[2]);
                if area > 0.0 {
                    for &(pt, nrm, ar) in &quad {
                        let Some(nodes) = scatter_point(m, pt, nrm, ft * (ar / area)) else { continue };
                        for (n, v) in nodes {
                            if n != u32::MAX && !m.fixed[n as usize] {
                                for c in 0..3 {
                                    fl[3 * n as usize + c] += [v.x, v.y, v.z][c];
                                }
                            }
                        }
                    }
                }
                if fl.iter().all(|v| *v == 0.0) {
                    // No quadrature point found a cell (feature thinner than the voxels): voxel-face corners.
                    for (n, &w) in fs.weight.iter().enumerate() {
                        for c in 0..3 {
                            fl[3 * n + c] = force[c] * w / w_sum;
                        }
                    }
                }
                // The resultant must be the full force through the CAD area centroid of the selection: shares on
                // clamped nodes or outside the cells go to the free load nodes.
                if let Some(cc) = cad_area_centroid(m.mesh, m.unit_m, sel) {
                    let pos: Vec<Vec3> = (0..n_nodes).map(|n| node_pos(m, n) * m.unit_m).collect();
                    let zero = Vec3::new(0.0, 0.0, 0.0);
                    if let Some(dev) = restore_resultant(&pos, &mut fl, (zero, zero), (ft, cc.cross(ft)), ft.len()) {
                        if dev > 0.02 && fs.dropped == 0 {
                            warnings.push(format!(
                                "force '{sel}': {:.1}% of the load (force or lever arm) was not carried by the cells; resultant restored",
                                100.0 * dev
                            ));
                        }
                    }
                }
                if fs.dropped > 0 {
                    warnings.push(format!(
                        "{} load-face corners of '{sel}' coincide with fixed nodes; their share went to free nodes",
                        fs.dropped
                    ));
                }
            }
            Load::Pressure { sel, mpa } => {
                let fs = face_set(m, sel, n_nodes)?;
                loaded_faces.extend_from_slice(&fs.faces);
                faces = fs.mesh_faces;
                // Pressure on the TRUE CAD surface: quadrature points on the selected triangles, each spread
                // over the 8 nodes of its cell with the trilinear shape functions (consistent nodal loads).
                // Share that lands on clamped nodes goes straight into the support; it still counts as carried.
                let mut absorbed = (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
                let parsed = parse_selector(sel).map_err(|e| FemError::Input(format!("load: {e}")))?;
                let p_pa = mpa * 1e6;
                let area_m2 = m.unit_m * m.unit_m;
                for (pt, nrm, ar) in cad_quadrature(m.mesh, &parsed, 0.5 * m.grid.h) {
                    // pressure pushes into the part: against the outward normal
                    let fpt = nrm * (-p_pa * ar * area_m2);
                    let Some(nodes) = scatter_point(m, pt, nrm, fpt) else { continue };
                    for (n, v) in nodes {
                        if n == u32::MAX {
                            continue;
                        }
                        if m.fixed[n as usize] {
                            absorbed.0 += v;
                            absorbed.1 += (node_pos(m, n as usize) * m.unit_m).cross(v);
                        } else {
                            for c in 0..3 {
                                fl[3 * n as usize + c] += [v.x, v.y, v.z][c];
                            }
                        }
                    }
                }
                // Check (and safety net): the quadrature is exact up to points that found no cell; report anything
                // the restore step still has to correct.
                if let Some((cf, cm, scale)) = cad_pressure_resultant(m.mesh, m.unit_m, sel, mpa * 1e6) {
                    let pos: Vec<Vec3> = (0..n_nodes).map(|n| node_pos(m, n) * m.unit_m).collect();
                    if let Some(dev) = restore_resultant(&pos, &mut fl, absorbed, (cf, cm), scale) {
                        if dev > 0.02 {
                            warnings.push(format!(
                                "pressure '{sel}': {:.1}% of the CAD resultant was not carried by the cells (quadrature points outside the solid cells); resultant restored",
                                100.0 * dev
                            ));
                        }
                    }
                }
                if fs.dropped > 0 {
                    warnings.push(format!(
                        "{} pressure-face corners of '{sel}' lie on fixed nodes and are absorbed by the support",
                        fs.dropped
                    ));
                }
            }
            Load::Torque { sel, t_nm, at } => {
                let fs = face_set(m, sel, n_nodes)?;
                loaded_faces.extend_from_slice(&fs.faces);
                faces = fs.mesh_faces;
                let w_sum: f64 = fs.weight.iter().sum();
                if w_sum == 0.0 {
                    return Err(FemError::Model("every torque node is also fixed; the load would vanish".into()));
                }
                let centre = match at {
                    Some(a) => Vec3::new(a[0], a[1], a[2]),
                    None => {
                        let mut c = Vec3::new(0.0, 0.0, 0.0);
                        for (n, &w) in fs.weight.iter().enumerate() {
                            if w > 0.0 {
                                c += node_pos(m, n) * w;
                            }
                        }
                        c / w_sum
                    }
                };
                let t = Vec3::new(t_nm[0], t_nm[1], t_nm[2]);
                let t_hat = t.normalized();
                let mut s = 0.0;
                let mut rperp = vec![Vec3::new(0.0, 0.0, 0.0); n_nodes];
                for (n, &w) in fs.weight.iter().enumerate() {
                    if w > 0.0 {
                        let r = (node_pos(m, n) - centre) * m.unit_m;
                        let rp = r - t_hat * r.dot(t_hat);
                        s += w * rp.len_sq();
                        rperp[n] = rp;
                    }
                }
                if s < 1e-24 {
                    return Err(FemError::Model("torque selector lies on the torque axis; no lever arm".into()));
                }
                for (n, &w) in fs.weight.iter().enumerate() {
                    if w > 0.0 {
                        let fv = t.cross(rperp[n]) * (w / s);
                        fl[3 * n] = fv.x;
                        fl[3 * n + 1] = fv.y;
                        fl[3 * n + 2] = fv.z;
                    }
                }
                if fs.dropped > 0 {
                    warnings.push(format!(
                        "{} torque-face corners of '{sel}' lie on fixed nodes and carry no load",
                        fs.dropped
                    ));
                }
            }
            Load::Gravity { g } => {
                let min_rho = m.elem_density.map_or(m.density, |d| d.iter().copied().fold(f64::INFINITY, f64::min));
                if !(min_rho.is_finite() && min_rho > 0.0) {
                    return Err(FemError::Input(
                        "gravity needs a material density > 0 (set density for custom materials)".into(),
                    ));
                }
                // Weight follows the CAD volume, not the staircase volume (they differ by a few percent).
                let vox_vol = m.elem_fill.iter().sum::<f64>() * h_m * h_m * h_m;
                let cad_vol = m.mesh.signed_volume().abs() * m.unit_m.powi(3);
                let vscale = if vox_vol > 0.0 && cad_vol.is_finite() && cad_vol > 0.0 { cad_vol / vox_vol } else { 1.0 };
                if (vscale - 1.0).abs() > 0.02 {
                    warnings.push(format!(
                        "gravity: the voxel volume is {:+.1}% off the CAD volume; self-weight scaled to the CAD mass",
                        100.0 * (1.0 / vscale - 1.0)
                    ));
                }
                for (e, el) in m.elems.iter().enumerate() {
                    let per_node = vscale * m.elem_density.map_or(m.density, |d| d[e]) * h_m * h_m * h_m / 8.0;
                    for &node in el {
                        let n = node as usize;
                        if m.fixed[n] {
                            continue;
                        }
                        for c in 0..3 {
                            fl[3 * n + c] += per_node * g[c];
                        }
                    }
                }
            }
        }

        let mut force = [0.0; 3];
        let mut moment = Vec3::new(0.0, 0.0, 0.0);
        for n in 0..n_nodes {
            let fv = Vec3::new(fl[3 * n], fl[3 * n + 1], fl[3 * n + 2]);
            if fv.len_sq() == 0.0 {
                continue;
            }
            force[0] += fv.x;
            force[1] += fv.y;
            force[2] += fv.z;
            moment += (node_pos(m, n) * m.unit_m).cross(fv);
        }
        summaries.push(LoadSummary {
            kind: load.kind().to_string(),
            selector: load.selector().map(str::to_string),
            faces,
            force_n: force,
            moment_nm: moment.to_array(),
        });
        let dst = if is_thermal { &mut f_thermal } else { &mut f };
        for (a, b) in dst.iter_mut().zip(&fl) {
            *a += b;
        }
    }

    let mut force_n = [0.0; 3];
    let mut moment = Vec3::new(0.0, 0.0, 0.0);
    let mut abs_sum = 0.0;
    let mut loaded_nodes = 0;
    for n in 0..n_nodes {
        let fv = Vec3::new(f[3 * n], f[3 * n + 1], f[3 * n + 2]);
        let mag = fv.len();
        if mag == 0.0 {
            continue;
        }
        loaded_nodes += 1;
        abs_sum += mag;
        force_n[0] += fv.x;
        force_n[1] += fv.y;
        force_n[2] += fv.z;
        moment += (node_pos(m, n) * m.unit_m).cross(fv);
    }
    let th_sum: f64 = (0..n_nodes)
        .map(|n| (f_thermal[3 * n].powi(2) + f_thermal[3 * n + 1].powi(2) + f_thermal[3 * n + 2].powi(2)).sqrt())
        .sum();
    abs_sum += th_sum;
    if abs_sum == 0.0 {
        return Err(FemError::Model("the loads vanish: every loaded node is clamped".into()));
    }
    Ok(Assembled { f, summaries, loaded_nodes, force_n, moment_nm: moment.to_array(), abs_sum, f_thermal, warnings, loaded_faces })
}
