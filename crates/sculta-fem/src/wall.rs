//! Wall thickness along the surface normal, for the mesh-resolution warning of the voxel model.
//!
//! Points are spread over the whole surface by area (not one per facet), and from each one a ray goes inward along
//! the normal to the opposite wall. The result answers "how much of the surface sits on walls thinner than t", so a
//! warning can name the share of the part that is under-resolved, its thickness and where it is.

use sculta_core::bvh4::Bvh4;
use sculta_core::math::{Aabb, Vec3};
use sculta_core::PolyMesh;

/// Rays cast for one part (area-weighted surface points).
const MAX_SAMPLES: usize = 6000;

/// Thickness samples of one closed mesh.
pub struct WallSamples {
    /// (point, thickness, area weight) of every ray that met an opposite wall.
    pts: Vec<(Vec3, f64, f64)>,
    /// Surface area the samples stand for (rays that found no opposite wall included).
    total: f64,
}

/// The part of the surface on walls thinner than a limit.
#[derive(Clone, Debug)]
pub struct ThinWalls {
    /// Share of the surface area (0..1).
    pub area_frac: f64,
    /// Area of that surface (model units²).
    pub area: f64,
    /// Area-weighted median thickness of those walls.
    pub t_med: f64,
    /// Bounding box of the thin samples.
    pub lo: Vec3,
    pub hi: Vec3,
}

struct Tri {
    v0: Vec3,
    e1: Vec3,
    e2: Vec3,
    n: Vec3,
}

fn hit(o: Vec3, d: Vec3, t: &Tri, t_max: f64) -> Option<f64> {
    let pv = d.cross(t.e2);
    let det = t.e1.dot(pv);
    if det.abs() < 1e-18 {
        return None;
    }
    let inv = 1.0 / det;
    let tv = o - t.v0;
    let u = tv.dot(pv) * inv;
    if !(0.0..=1.0).contains(&u) {
        return None;
    }
    let qv = tv.cross(t.e1);
    let v = d.dot(qv) * inv;
    if v < 0.0 || u + v > 1.0 {
        return None;
    }
    let s = t.e2.dot(qv) * inv;
    (s > 0.0 && s < t_max).then_some(s)
}

impl WallSamples {
    /// Cast the rays. Returns `None` for a mesh without usable triangles.
    pub fn of(mesh: &PolyMesh) -> Option<Self> {
        let mut tris = Vec::with_capacity(mesh.faces.len() * 2);
        for fi in 0..mesh.faces.len() {
            for [a, b, c] in mesh.triangulate_face(fi) {
                let (v0, v1, v2) = (mesh.verts[a], mesh.verts[b], mesh.verts[c]);
                let (e1, e2) = (v1 - v0, v2 - v0);
                let nv = e1.cross(e2);
                let l = nv.len();
                if l.is_finite() && l > 1e-30 {
                    tris.push(Tri { v0, e1, e2, n: nv / l });
                }
            }
        }
        if tris.is_empty() {
            return None;
        }
        let total: f64 = tris.iter().map(|t| 0.5 * t.e1.cross(t.e2).len()).sum();
        if total <= 0.0 {
            return None;
        }
        let bvh = Bvh4::build(
            tris.len(),
            |i| {
                let t = &tris[i];
                let (v1, v2) = (t.v0 + t.e1, t.v0 + t.e2);
                Aabb { min: t.v0.min(v1).min(v2), max: t.v0.max(v1).max(v2) }
            },
            |i| {
                let t = &tris[i];
                t.v0 * 3.0 + t.e1 + t.e2
            },
        );
        let diag = (bvh.root_aabb.max - bvh.root_aabb.min).len().max(1e-12);
        let eps = 1e-6 * diag;

        // Area-weighted points: every triangle is split until its pieces are about `edge` long, one point per piece
        // at its centroid. Pieces from many tiny facets are thinned to MAX_SAMPLES with a fixed stride.
        let edge = (2.0 * total / MAX_SAMPLES as f64).sqrt();
        // Halving the longest edge keeps the piece count proportional to the area even for slivers (a 1000 x 1 mm
        // shaft facet); splitting into four would grow with the square of the aspect ratio.
        fn split(a: Vec3, b: Vec3, c: Vec3, n: Vec3, edge: f64, depth: u32, out: &mut Vec<(Vec3, Vec3, f64)>) {
            let (lab, lbc, lca) = ((b - a).len(), (c - b).len(), (a - c).len());
            if lab.max(lbc).max(lca) > edge && depth < 40 {
                if lab >= lbc && lab >= lca {
                    let m = (a + b) * 0.5;
                    split(a, m, c, n, edge, depth + 1, out);
                    split(m, b, c, n, edge, depth + 1, out);
                } else if lbc >= lca {
                    let m = (b + c) * 0.5;
                    split(a, b, m, n, edge, depth + 1, out);
                    split(a, m, c, n, edge, depth + 1, out);
                } else {
                    let m = (c + a) * 0.5;
                    split(a, b, m, n, edge, depth + 1, out);
                    split(m, b, c, n, edge, depth + 1, out);
                }
                return;
            }
            out.push(((a + b + c) * (1.0 / 3.0), n, 0.5 * (b - a).cross(c - a).len()));
        }
        let mut pts: Vec<(Vec3, Vec3, f64)> = Vec::new();
        for t in &tris {
            split(t.v0, t.v0 + t.e1, t.v0 + t.e2, t.n, edge, 0, &mut pts);
        }
        if pts.len() > MAX_SAMPLES {
            let stride = pts.len().div_ceil(MAX_SAMPLES);
            let scale = stride as f64;
            pts = pts.into_iter().step_by(stride).map(|(p, n, w)| (p, n, w * scale)).collect();
        }

        let mut out = Vec::with_capacity(pts.len());
        for (p, n, w) in pts {
            let dir = -n;
            let o = p + dir * eps;
            let mut best = f64::INFINITY;
            let mut best_dot = 0.0;
            bvh.traverse_ray_ordered(o, dir, eps, &mut best, |idx, best_t| {
                for &ti in idx {
                    let t = &tris[ti as usize];
                    if let Some(s) = hit(o, dir, t, *best_t) {
                        *best_t = s;
                        best_dot = t.n.dot(n);
                    }
                }
            });
            // Only an opposite wall (facing back at the point) measures a thickness; a ray that leaves through a
            // side face near an edge or corner says nothing about the wall.
            if best.is_finite() && best_dot < -0.5 {
                out.push((p, best + eps, w));
            }
        }
        Some(Self { pts: out, total })
    }

    /// The surface on walls no thicker than `limit` (0.1 % tolerance, so a wall of exactly `limit` counts whatever
    /// the rounding of its rays); `None` when there is none.
    pub fn thinner_than(&self, limit: f64) -> Option<ThinWalls> {
        let lim = limit * (1.0 + 1e-3);
        let mut thin: Vec<(Vec3, f64, f64)> = self.pts.iter().copied().filter(|q| q.1 <= lim).collect();
        if thin.is_empty() {
            return None;
        }
        let area: f64 = thin.iter().map(|q| q.2).sum();
        thin.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut acc = 0.0;
        let mut t_med = thin[thin.len() - 1].1;
        for q in &thin {
            acc += q.2;
            if acc >= 0.5 * area {
                t_med = q.1;
                break;
            }
        }
        let (mut lo, mut hi) = (thin[0].0, thin[0].0);
        for q in &thin {
            lo = lo.min(q.0);
            hi = hi.max(q.0);
        }
        Some(ThinWalls { area_frac: area / self.total, area, t_med, lo, hi })
    }
}

/// Below this many cells through a wall the voxel model is not trusted in bending. Angle bracket with 6 mm walls
/// (tests/slab.rs), swept over h = 1.0 ... 3.2: from 2.6 cells on within ±4 % of the reference, at 2.5 cells and
/// fewer it scatters between -9 % and +8 % with the grid alignment. The recommended voxel keeps 3 cells.
pub const MIN_CELLS: f64 = 2.5;

/// Cells through the thinnest walls that the recommended voxel aims for.
pub const WANT_CELLS: f64 = 3.0;

/// Smallest thin-wall patch worth a warning: 1 % of the surface and at least two cells by two cells. Single facets
/// at sharp tips or along hole edges stay below it.
pub fn worth_warning(t: &ThinWalls, h: f64) -> bool {
    t.area_frac >= 0.01 && t.area >= 4.0 * h * h
}
