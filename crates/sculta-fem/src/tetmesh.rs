//! Body-fitted tetrahedral meshing of a watertight Sculta mesh by isosurface stuffing
//! (Labelle & Shewchuk 2007) on a BCC lattice, plus the TET10 upgrade (mid-edge nodes projected
//! onto the surface).
//!
//! Lattice: cube corners and cube centres, spacing `h`, aligned with the part's bounding box so
//! that box-like parts (faces on lattice planes) are meshed exactly. Each shared face of two
//! adjacent cubes yields four tets (centre, centre, face-edge); a cube therefore holds 12 tets.
//!
//! Stuffing: (1) a lattice vertex whose incident lattice edge crosses the surface within
//! `alpha * |edge|` of it is *warped* onto the surface; (2) lattice edges that still cross the
//! surface get a *cut point* (exact segment/triangle intersection); (3) the part of every lattice tet
//! on the inside is tetrahedralised by a pulling triangulation of its boundary (the lowest vertex key
//! is the apex, faces are fanned from their own lowest key), which makes neighbouring tets conform
//! without lookup tables. Boundary nodes lie on the surface: warped lattice vertices and cut points.

use sculta_core::math::Vec3;
use sculta_core::PolyMesh;
use std::collections::HashMap;

/// Bucket grid over the triangles of a mesh: segment intersection and nearest-triangle queries.
pub struct TriGrid {
    tris: Vec<[Vec3; 3]>,
    normals: Vec<Vec3>,
    face: Vec<u32>,
    lo: Vec3,
    cell: f64,
    dim: [usize; 3],
    start: Vec<u32>,
    items: Vec<u32>,
}

impl TriGrid {
    pub fn new(mesh: &PolyMesh, cell: f64) -> Self {
        let mut tris = Vec::new();
        let mut normals = Vec::new();
        let mut face = Vec::new();
        for fi in 0..mesh.faces.len() {
            for [ia, ib, ic] in mesh.triangulate_face(fi) {
                let (a, b, c) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
                let n = (b - a).cross(c - a);
                let nl = n.len();
                if nl < 1e-30 {
                    continue;
                }
                tris.push([a, b, c]);
                normals.push(n / nl);
                face.push(fi as u32);
            }
        }
        let bb = mesh.aabb();
        let mut cell = cell.max(1e-12);
        let size = bb.size();
        // At most ~4M buckets.
        loop {
            let d = |s: f64| (s / cell).floor() + 2.0;
            if d(size.x) * d(size.y) * d(size.z) <= 4.0e6 {
                break;
            }
            cell *= 1.3;
        }
        let dim = [
            (size.x / cell).floor() as usize + 2,
            (size.y / cell).floor() as usize + 2,
            (size.z / cell).floor() as usize + 2,
        ];
        let lo = bb.min - Vec3::new(0.5 * cell, 0.5 * cell, 0.5 * cell);
        let mut g = TriGrid { tris, normals, face, lo, cell, dim, start: Vec::new(), items: Vec::new() };
        let nb = dim[0] * dim[1] * dim[2];
        let mut count = vec![0u32; nb + 1];
        let mut fill: Vec<u32> = Vec::new();
        for pass in 0..2 {
            for (t, tri) in g.tris.iter().enumerate() {
                let lo_t = tri[0].min(tri[1]).min(tri[2]);
                let hi_t = tri[0].max(tri[1]).max(tri[2]);
                let (i0, i1) = (g.idx(lo_t), g.idx(hi_t));
                for k in i0[2]..=i1[2] {
                    for j in i0[1]..=i1[1] {
                        for i in i0[0]..=i1[0] {
                            let b = i + dim[0] * (j + dim[1] * k);
                            if pass == 0 {
                                count[b + 1] += 1;
                            } else {
                                g.items[fill[b] as usize] = t as u32;
                                fill[b] += 1;
                            }
                        }
                    }
                }
            }
            if pass == 0 {
                for b in 0..nb {
                    count[b + 1] += count[b];
                }
                g.items = vec![0; count[nb] as usize];
                g.start = count.clone();
                fill = g.start.clone();
            }
        }
        g
    }

    fn idx(&self, p: Vec3) -> [usize; 3] {
        let q = (p - self.lo) / self.cell;
        let c = |v: f64, n: usize| (v.floor().max(0.0) as usize).min(n - 1);
        [c(q.x, self.dim[0]), c(q.y, self.dim[1]), c(q.z, self.dim[2])]
    }

    fn for_box(&self, lo: Vec3, hi: Vec3, mut f: impl FnMut(usize)) {
        let (i0, i1) = (self.idx(lo), self.idx(hi));
        for k in i0[2]..=i1[2] {
            for j in i0[1]..=i1[1] {
                for i in i0[0]..=i1[0] {
                    let b = i + self.dim[0] * (j + self.dim[1] * k);
                    for &t in &self.items[self.start[b] as usize..self.start[b + 1] as usize] {
                        f(t as usize);
                    }
                }
            }
        }
    }

    /// All parameters `t in [0, 1]` where the segment `a + t (b - a)` crosses a triangle.
    pub fn segment_hits(&self, a: Vec3, b: Vec3) -> Vec<f64> {
        let mut hits = Vec::new();
        let d = b - a;
        let eps = 1e-9;
        self.for_box(a.min(b), a.max(b), |t| {
            let [v0, v1, v2] = self.tris[t];
            let (e1, e2) = (v1 - v0, v2 - v0);
            let pv = d.cross(e2);
            let det = e1.dot(pv);
            if det.abs() <= 1e-13 * d.len() * e1.len() * e2.len() {
                return;
            }
            let inv = 1.0 / det;
            let tv = a - v0;
            let u = tv.dot(pv) * inv;
            if !(-eps..=1.0 + eps).contains(&u) {
                return;
            }
            let qv = tv.cross(e1);
            let v = d.dot(qv) * inv;
            if v < -eps || u + v > 1.0 + eps {
                return;
            }
            let s = e2.dot(qv) * inv;
            if (0.0..=1.0).contains(&s) {
                hits.push(s);
            }
        });
        hits
    }

    /// Closest surface point to `p` within `max_r`: `(point, distance, normal, mesh face index)`.
    /// With `normal = Some(n)`, only triangles whose normal agrees (`dot >= 0.2`) are considered.
    pub fn closest(&self, p: Vec3, max_r: f64, normal: Option<Vec3>) -> Option<(Vec3, f64, Vec3, usize)> {
        let mut r = self.cell;
        loop {
            let rr = r.min(max_r);
            let mut best: Option<(Vec3, f64, Vec3, usize)> = None;
            self.for_box(p - Vec3::new(rr, rr, rr), p + Vec3::new(rr, rr, rr), |t| {
                if let Some(n) = normal {
                    if n.dot(self.normals[t]) < 0.2 {
                        return;
                    }
                }
                let q = closest_point_on_triangle(p, self.tris[t]);
                let dist = (q - p).len();
                if best.is_none_or(|b| dist < b.1) {
                    best = Some((q, dist, self.normals[t], self.face[t] as usize));
                }
            });
            if let Some(b) = best {
                if b.1 <= rr {
                    return Some(b);
                }
            }
            if rr >= max_r {
                return best.filter(|b| b.1 <= max_r);
            }
            r *= 2.0;
        }
    }
}

/// Closest point of triangle `abc` to `p` (Ericson, Real-Time Collision Detection 5.1.5).
pub fn closest_point_on_triangle(p: Vec3, tri: [Vec3; 3]) -> Vec3 {
    let [a, b, c] = tri;
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return a + ab * (d1 / (d1 - d3));
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return a + ac * (d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return b + (c - b) * w;
    }
    let denom = 1.0 / (va + vb + vc);
    a + ab * (vb * denom) + ac * (vc * denom)
}

/// Meshing statistics (also used by tests).
#[derive(Debug, Clone, Default)]
pub struct TetStats {
    pub tets: usize,
    pub nodes: usize,
    pub warped: usize,
    pub cut_edges: usize,
    /// Pulled sub-tets whose orientation disagreed with the outward boundary triangle (non-convex inside part).
    pub inverted: usize,
    /// Cut edges without any numerical surface crossing (nearest endpoint used).
    pub no_hit: usize,
    pub min_vol: f64,
    pub total_vol: f64,
}

/// Linear tetrahedral mesh (corner nodes first; TET10 mid-edge nodes are appended by [`TetMesh::upgrade_tet10`]).
#[derive(Debug, Clone)]
pub struct TetMesh {
    /// Node positions in model units.
    pub nodes: Vec<Vec3>,
    /// Corner node ids of each tet (positively oriented).
    pub tets: Vec<[u32; 4]>,
    /// Number of corner nodes (`nodes[..n_corner]`).
    pub n_corner: usize,
    /// Lattice spacing.
    pub h: f64,
    /// Boundary triangles (corner ids, outward orientation) and the tet owning each.
    pub bfaces: Vec<[u32; 3]>,
    pub bface_tet: Vec<u32>,
    /// TET10 connectivity (empty until [`TetMesh::upgrade_tet10`]): corners 0..3, then mid-edge nodes of edges
    /// (0,1), (1,2), (2,0), (0,3), (1,3), (2,3).
    pub tet10: Vec<[u32; 10]>,
    /// Mid-edge nodes whose projection onto the surface was refused (Jacobian) and which stayed straight.
    pub reverted_mid: usize,
    pub stats: TetStats,
}

/// Local edges of a tet (TET10 mid-node `4 + i` sits on edge `i`).
pub const TET_EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];
/// Local faces (opposite vertex is the 4th entry).
const TET_FACES: [[usize; 4]; 4] = [[0, 1, 2, 3], [0, 1, 3, 2], [0, 2, 3, 1], [1, 2, 3, 0]];

const ALPHA_LONG: f64 = 0.24999;
const ALPHA_SHORT: f64 = 0.41189;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum St {
    In,
    Zero,
    Out,
}

type Key = (u64, u64);

#[derive(Clone, Copy)]
struct Pt {
    key: Key,
    pos: Vec3,
}

fn signed_vol(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> f64 {
    (b - a).cross(c - a).dot(d - a) / 6.0
}

struct Lattice {
    origin: Vec3,
    hh: f64,
    na: usize,
    nb: usize,
    nc: usize,
}

impl Lattice {
    #[inline]
    fn lid(&self, a: usize, b: usize, c: usize) -> usize {
        a + self.na * (b + self.nb * c)
    }
    #[inline]
    fn abc(&self, l: usize) -> (usize, usize, usize) {
        (l % self.na, (l / self.na) % self.nb, l / (self.na * self.nb))
    }
    #[inline]
    fn pos(&self, a: usize, b: usize, c: usize) -> Vec3 {
        self.origin + Vec3::new(a as f64, b as f64, c as f64) * self.hh
    }
}

/// Neighbour offsets in half-steps: 6 axis (length h, "long") and 8 diagonal (length sqrt(3)/2 h, "short").
fn neighbour_offsets() -> Vec<([isize; 3], bool)> {
    let mut v = Vec::new();
    for ax in 0..3 {
        for s in [-2isize, 2] {
            let mut o = [0isize; 3];
            o[ax] = s;
            v.push((o, true));
        }
    }
    for sx in [-1isize, 1] {
        for sy in [-1isize, 1] {
            for sz in [-1isize, 1] {
                v.push(([sx, sy, sz], false));
            }
        }
    }
    v
}

/// Parity scanlines at `y = y0 + b hh`, `z = z0 + c hh` (rows with `b`, `c` of equal parity): sorted x-crossings.
fn scan_rows(mesh: &PolyMesh, lat: &Lattice) -> Vec<Vec<f64>> {
    let (nb, nc, hh) = (lat.nb, lat.nc, lat.hh);
    let ey = 1.371e-7 * hh;
    let ez = 2.713e-7 * hh;
    let mut rows: Vec<Vec<f64>> = vec![Vec::new(); nb * nc];
    let o = lat.origin;
    for fi in 0..mesh.faces.len() {
        for [ia, ib, ic] in mesh.triangulate_face(fi) {
            let (a, b, c) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
            let (ymin, ymax) = (a.y.min(b.y).min(c.y), a.y.max(b.y).max(c.y));
            let (zmin, zmax) = (a.z.min(b.z).min(c.z), a.z.max(b.z).max(c.z));
            let lo = |v: f64, org: f64, e: f64| ((v - org - e) / hh).ceil().max(0.0) as usize;
            let hi = |v: f64, org: f64, e: f64, n: usize| (((v - org - e) / hh).floor().min(n as f64 - 1.0)) as isize;
            let (j0, j1) = (lo(ymin, o.y, ey), hi(ymax, o.y, ey, nb));
            let (k0, k1) = (lo(zmin, o.z, ez), hi(zmax, o.z, ez, nc));
            if j1 < j0 as isize || k1 < k0 as isize {
                continue;
            }
            let (d1y, d1z, d2y, d2z) = (b.y - a.y, b.z - a.z, c.y - a.y, c.z - a.z);
            let det = d1y * d2z - d1z * d2y;
            if det.abs() < 1e-30 {
                continue;
            }
            let inv = 1.0 / det;
            for k in k0..=(k1 as usize) {
                let pz = o.z + k as f64 * hh + ez;
                for j in j0..=(j1 as usize) {
                    if (j + k) % 2 != 0 {
                        continue;
                    }
                    let py = o.y + j as f64 * hh + ey;
                    let (ry, rz) = (py - a.y, pz - a.z);
                    let u = (ry * d2z - rz * d2y) * inv;
                    let v = (d1y * rz - d1z * ry) * inv;
                    if u >= 0.0 && v >= 0.0 && u + v <= 1.0 {
                        rows[k * nb + j].push(a.x + u * (b.x - a.x) + v * (c.x - a.x));
                    }
                }
            }
        }
    }
    for r in rows.iter_mut() {
        r.sort_by(f64::total_cmp);
    }
    rows
}

/// Mesh a watertight part with lattice spacing `h` (model units).
pub fn generate(mesh: &PolyMesh, h: f64) -> Result<TetMesh, String> {
    if !(h.is_finite() && h > 0.0) {
        return Err(format!("tet lattice spacing must be finite and > 0 (got {h})"));
    }
    let bb = mesh.aabb();
    if !bb.is_valid() {
        return Err("mesh is empty".into());
    }
    let size = bb.size();
    let n_of = |s: f64| ((s / h) - 1e-9).ceil().max(1.0) as usize + 2;
    let (nx, ny, nz) = (n_of(size.x), n_of(size.y), n_of(size.z));
    let half = (nx as f64 + 1.0) * (ny as f64 + 1.0) * (nz as f64 + 1.0) * 8.0;
    if half > 60.0e6 {
        return Err(format!("tet lattice {nx}x{ny}x{nz} is too large; increase the spacing"));
    }
    // One cube of margin on every side; the lattice planes pass through the bounding-box faces.
    let origin = bb.min - Vec3::new(h, h, h);
    let lat = Lattice { origin, hh: 0.5 * h, na: 2 * nx + 1, nb: 2 * ny + 1, nc: 2 * nz + 1 };
    let grid = TriGrid::new(mesh, 2.0 * h);
    let rows = scan_rows(mesh, &lat);
    let total = lat.na * lat.nb * lat.nc;
    // Sign of every valid lattice vertex: 1 inside, 2 outside, 0 unused.
    let mut sgn = vec![0u8; total];
    for c in 0..lat.nc {
        for b in 0..lat.nb {
            let row = &rows[c * lat.nb + b];
            for a in 0..lat.na {
                if (a % 2) != (b % 2) || (b % 2) != (c % 2) {
                    continue;
                }
                let x = lat.origin.x + a as f64 * lat.hh;
                let cnt = row.partition_point(|&v| v < x);
                sgn[lat.lid(a, b, c)] = if cnt % 2 == 1 { 1 } else { 2 };
            }
        }
    }
    drop(rows);
    let offs = neighbour_offsets();
    let mut stats = TetStats::default();
    let lpos = |l: usize| {
        let (a, b, c) = lat.abc(l);
        lat.pos(a, b, c)
    };
    // Cut points of sign-changing lattice edges (key: ordered vertex ids).
    let mut cuts: HashMap<(usize, usize), Vec3> = HashMap::new();
    let mut edge_cut = |u: usize, v: usize, stats: &mut TetStats| -> Vec3 {
        let key = if u < v { (u, v) } else { (v, u) };
        if let Some(c) = cuts.get(&key) {
            return *c;
        }
        let (pu, pv) = (lpos(u), lpos(v));
        // Cut point nearest the inside end.
        let (pin, pout) = if sgn[u] == 1 { (pu, pv) } else { (pv, pu) };
        let hits = grid.segment_hits(pin, pout);
        let x = match hits.iter().copied().min_by(f64::total_cmp) {
            Some(t) => pin + (pout - pin) * t,
            None => {
                // No crossing found (edge lying in a surface plane or numerical miss): closer endpoint.
                let du = grid.closest(pu, h, None).map_or(f64::INFINITY, |c| c.1);
                let dv = grid.closest(pv, h, None).map_or(f64::INFINITY, |c| c.1);
                stats.no_hit += 1;
                if du.is_infinite() && dv.is_infinite() {
                    (pu + pv) * 0.5
                } else if du <= dv {
                    pu
                } else {
                    pv
                }
            }
        };
        cuts.insert(key, x);
        x
    };

    // Stage 1: warp vertices that sit within alpha*|e| of the surface along a crossing edge.
    let mut warp: HashMap<usize, Vec3> = HashMap::new();
    for c in 0..lat.nc {
        for b in 0..lat.nb {
            for a in 0..lat.na {
                let l = lat.lid(a, b, c);
                if sgn[l] == 0 {
                    continue;
                }
                let p = lat.pos(a, b, c);
                let mut best: Option<(f64, Vec3)> = None;
                for (o, long) in &offs {
                    let (na_, nb_, nc_) = (a as isize + o[0], b as isize + o[1], c as isize + o[2]);
                    if na_ < 0 || nb_ < 0 || nc_ < 0 || na_ >= lat.na as isize || nb_ >= lat.nb as isize || nc_ >= lat.nc as isize {
                        continue;
                    }
                    let w = lat.lid(na_ as usize, nb_ as usize, nc_ as usize);
                    if sgn[w] == sgn[l] {
                        continue;
                    }
                    let x = edge_cut(l, w, &mut stats);
                    let len = (lpos(w) - p).len();
                    let d = (x - p).len();
                    let alpha = if *long { ALPHA_LONG } else { ALPHA_SHORT };
                    if d <= alpha * len && best.is_none_or(|(bd, _)| d < bd) {
                        best = Some((d, x));
                    }
                }
                if let Some((_, x)) = best {
                    warp.insert(l, x);
                }
            }
        }
    }
    stats.warped = warp.len();

    // Stage 2: stuff every lattice tet that is not entirely outside.
    let mut tets_new: Vec<[Pt; 4]> = Vec::new();
    let state = |l: usize| -> (St, Vec3) {
        match warp.get(&l) {
            Some(&x) => (St::Zero, x),
            None => (if sgn[l] == 1 { St::In } else { St::Out }, lpos(l)),
        }
    };
    let mut cut_used: HashMap<(usize, usize), ()> = HashMap::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let (a, b, c) = (2 * i + 1, 2 * j + 1, 2 * k + 1);
                let c1 = lat.lid(a, b, c);
                for dir in 0..3 {
                    let ok = match dir {
                        0 => i + 1 < nx,
                        1 => j + 1 < ny,
                        _ => k + 1 < nz,
                    };
                    if !ok {
                        continue;
                    }
                    let c2 = match dir {
                        0 => lat.lid(a + 2, b, c),
                        1 => lat.lid(a, b + 2, c),
                        _ => lat.lid(a, b, c + 2),
                    };
                    // Shared face corners in cyclic order.
                    let (u, v) = match dir {
                        0 => (1, 2),
                        1 => (2, 0),
                        _ => (0, 1),
                    };
                    let mut corners = [0usize; 4];
                    for (q, (su, sv)) in [(-1isize, -1isize), (1, -1), (1, 1), (-1, 1)].into_iter().enumerate() {
                        let mut o = [a as isize, b as isize, c as isize];
                        o[dir] += 1;
                        o[u] += su;
                        o[v] += sv;
                        corners[q] = lat.lid(o[0] as usize, o[1] as usize, o[2] as usize);
                    }
                    for q in 0..4 {
                        let vs = [c1, c2, corners[q], corners[(q + 1) % 4]];
                        if vs.iter().all(|&l| sgn[l] == 2 && !warp.contains_key(&l)) {
                            continue;
                        }
                        stuff_tet(&vs, &state, &mut edge_cut, &mut stats, &mut tets_new, &mut cut_used);
                    }
                }
            }
        }
    }
    stats.cut_edges = cut_used.len();
    let mut node_of: HashMap<Key, u32> = HashMap::new();
    let mut nodes: Vec<Vec3> = Vec::new();
    let mut tets: Vec<[u32; 4]> = Vec::with_capacity(tets_new.len());
    for t in &tets_new {
        let mut ids = [0u32; 4];
        for (q, p) in t.iter().enumerate() {
            let next = nodes.len() as u32;
            ids[q] = *node_of.entry(p.key).or_insert_with(|| {
                nodes.push(p.pos);
                next
            });
        }
        tets.push(ids);
    }
    if tets.is_empty() {
        return Err("no tetrahedra generated (part thinner than the lattice spacing?)".into());
    }
    let mut tm = TetMesh {
        n_corner: nodes.len(),
        nodes,
        tets,
        h,
        bfaces: Vec::new(),
        bface_tet: Vec::new(),
        tet10: Vec::new(),
        reverted_mid: 0,
        stats,
    };
    tm.finish()?;
    Ok(tm)
}

/// Tetrahedralise the inside part of one lattice tet and append the sub-tets.
fn stuff_tet(
    vs: &[usize; 4],
    state: &impl Fn(usize) -> (St, Vec3),
    edge_cut: &mut impl FnMut(usize, usize, &mut TetStats) -> Vec3,
    stats: &mut TetStats,
    out: &mut Vec<[Pt; 4]>,
    cut_used: &mut HashMap<(usize, usize), ()>,
) {
    let st: [(St, Vec3); 4] = [state(vs[0]), state(vs[1]), state(vs[2]), state(vs[3])];
    if !st.iter().any(|s| s.0 == St::In) {
        return;
    }
    let vpt = |i: usize| Pt { key: (vs[i] as u64, 0), pos: st[i].1 };
    let crossing =
        |p: usize, q: usize| (st[p].0 == St::In && st[q].0 == St::Out) || (st[p].0 == St::Out && st[q].0 == St::In);

    if st.iter().all(|s| s.0 != St::Out) {
        // Entirely inside (possibly with surface vertices): the tet itself.
        out.push([vpt(0), vpt(1), vpt(2), vpt(3)]);
        return;
    }
    // Cut point on lattice edge (p, q) whose ends are In/Out.
    let mut cut = |p: usize, q: usize| -> Pt {
        let (u, v) = (vs[p], vs[q]);
        let (lo, hi) = if u < v { (u, v) } else { (v, u) };
        cut_used.insert((lo, hi), ());
        Pt { key: (lo as u64, hi as u64), pos: edge_cut(u, v, stats) }
    };
    // Boundary triangles of the inside part P, outward oriented.
    let mut bt: Vec<[Pt; 3]> = Vec::with_capacity(12);
    for f in TET_FACES {
        let (i, j, k, m) = (f[0], f[1], f[2], f[3]);
        let mut poly: Vec<Pt> = Vec::with_capacity(5);
        for (p, q) in [(i, j), (j, k), (k, i)] {
            if st[p].0 != St::Out {
                poly.push(vpt(p));
            }
            if crossing(p, q) {
                poly.push(cut(p, q));
            }
        }
        if poly.len() < 3 {
            continue;
        }
        let ia = (0..poly.len()).min_by_key(|&x| poly[x].key).unwrap_or(0);
        for t in 1..poly.len() - 1 {
            let tri = [poly[ia], poly[(ia + t) % poly.len()], poly[(ia + t + 1) % poly.len()]];
            let n = (tri[1].pos - tri[0].pos).cross(tri[2].pos - tri[0].pos);
            let cen = (tri[0].pos + tri[1].pos + tri[2].pos) / 3.0;
            if n.dot(cen - st[m].1) < 0.0 {
                bt.push([tri[0], tri[2], tri[1]]);
            } else {
                bt.push(tri);
            }
        }
    }
    // Cut surface: surface vertices plus cut points.
    let mut cp: Vec<Pt> = Vec::with_capacity(4);
    let mut minus: Vec<usize> = Vec::new();
    let mut plus: Vec<usize> = Vec::new();
    for (i, s) in st.iter().enumerate() {
        match s.0 {
            St::Zero => cp.push(vpt(i)),
            St::In => minus.push(i),
            St::Out => plus.push(i),
        }
    }
    let mut quad: Option<[Pt; 4]> = None;
    if minus.len() == 2 && plus.len() == 2 {
        let (a, b, d, e) = (minus[0], minus[1], plus[0], plus[1]);
        quad = Some([cut(d, a), cut(d, b), cut(e, b), cut(e, a)]);
    } else {
        for &mi in &minus {
            for &pi in &plus {
                cp.push(cut(mi, pi));
            }
        }
    }
    let mref = minus.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, &i| s + st[i].1) / minus.len() as f64;
    let mut cut_tris: Vec<[Pt; 3]> = Vec::new();
    if let Some(q) = quad {
        let d02 = (q[0].pos - q[2].pos).len_sq();
        let d13 = (q[1].pos - q[3].pos).len_sq();
        if d02 <= d13 {
            cut_tris.push([q[0], q[1], q[2]]);
            cut_tris.push([q[0], q[2], q[3]]);
        } else {
            cut_tris.push([q[1], q[2], q[3]]);
            cut_tris.push([q[1], q[3], q[0]]);
        }
    } else if cp.len() == 3 {
        cut_tris.push([cp[0], cp[1], cp[2]]);
    }
    for tri in cut_tris {
        let n = (tri[1].pos - tri[0].pos).cross(tri[2].pos - tri[0].pos);
        let cen = (tri[0].pos + tri[1].pos + tri[2].pos) / 3.0;
        if n.dot(cen - mref) < 0.0 {
            bt.push([tri[0], tri[2], tri[1]]);
        } else {
            bt.push(tri);
        }
    }
    // Pulling apex: the lowest key among all vertices of P.
    let Some(apex) = bt.iter().flat_map(|t| t.iter()).min_by_key(|p| p.key).copied() else { return };
    for tri in bt {
        if tri.iter().any(|p| p.key == apex.key) {
            continue;
        }
        // Outward triangle (counter-clockwise seen from outside) and an inside apex: the apex lies on the
        // negative side of the triangle's plane, i.e. signed_vol(a, b, c, apex) < 0 for a convex P.
        let v = signed_vol(tri[0].pos, tri[1].pos, tri[2].pos, apex.pos);
        let scale = (tri[0].pos - tri[1].pos).len() * (tri[0].pos - tri[2].pos).len() * (tri[1].pos - tri[2].pos).len();
        if v.abs() <= 1e-12 * scale {
            continue;
        }
        if v > 0.0 {
            stats.inverted += 1;
            out.push([tri[0], tri[1], tri[2], apex]);
        } else {
            out.push([tri[0], tri[2], tri[1], apex]);
        }
    }
}

impl TetMesh {
    /// Boundary extraction, statistics and manifold checks.
    pub(crate) fn finish(&mut self) -> Result<(), String> {
        let mut vol_sum = 0.0;
        let mut min_vol = f64::INFINITY;
        let mut faces: HashMap<[u32; 3], (u32, u32, [u32; 3])> = HashMap::with_capacity(self.tets.len() * 2);
        for ti in 0..self.tets.len() {
            let mut t = self.tets[ti];
            let p = |i: usize| self.nodes[t[i] as usize];
            let v = signed_vol(p(0), p(1), p(2), p(3));
            if v < 0.0 {
                t.swap(2, 3);
                self.tets[ti] = t;
            }
            let v = v.abs();
            vol_sum += v;
            min_vol = min_vol.min(v);
            for f in TET_FACES {
                let (a, b, c, m) = (t[f[0]], t[f[1]], t[f[2]], t[f[3]]);
                // Outward orientation: away from the opposite node.
                let (pa, pb, pc, pm) = (self.nodes[a as usize], self.nodes[b as usize], self.nodes[c as usize], self.nodes[m as usize]);
                let n = (pb - pa).cross(pc - pa);
                let cen = (pa + pb + pc) / 3.0;
                let tri = if n.dot(cen - pm) < 0.0 { [a, c, b] } else { [a, b, c] };
                let mut key = [a, b, c];
                key.sort_unstable();
                let e = faces.entry(key).or_insert((0, ti as u32, tri));
                e.0 += 1;
                if e.0 > 2 {
                    return Err("non-manifold tet mesh (a face is shared by more than two tets)".into());
                }
            }
        }
        let mut bf: Vec<([u32; 3], u32)> = faces.values().filter(|e| e.0 == 1).map(|e| (e.2, e.1)).collect();
        bf.sort_unstable();
        self.bfaces = bf.iter().map(|b| b.0).collect();
        self.bface_tet = bf.iter().map(|b| b.1).collect();
        self.stats.tets = self.tets.len();
        self.stats.nodes = self.nodes.len();
        self.stats.min_vol = min_vol;
        self.stats.total_vol = vol_sum;
        Ok(())
    }

    /// Volume enclosed by the boundary triangles (should equal the sum of tet volumes).
    pub fn boundary_volume(&self) -> f64 {
        let o = self.nodes[self.bfaces[0][0] as usize];
        self.bfaces
            .iter()
            .map(|f| signed_vol(o, self.nodes[f[0] as usize], self.nodes[f[1] as usize], self.nodes[f[2] as usize]))
            .sum::<f64>()
    }

    /// Smallest dihedral angle over all tets (degrees) and the smallest volume / longest-edge^3 ratio.
    pub fn quality(&self) -> (f64, f64) {
        let mut min_dih = 180.0f64;
        let mut min_vr = f64::INFINITY;
        for t in &self.tets {
            let p: [Vec3; 4] = [0, 1, 2, 3].map(|i| self.nodes[t[i] as usize]);
            let vol = signed_vol(p[0], p[1], p[2], p[3]).abs();
            let mut emax = 0.0f64;
            for e in TET_EDGES {
                emax = emax.max((p[e[0]] - p[e[1]]).len());
            }
            min_vr = min_vr.min(vol / emax.powi(3));
            let mut n = [Vec3::new(0.0, 0.0, 0.0); 4];
            for (fi, f) in TET_FACES.iter().enumerate() {
                let (a, b, c, m) = (p[f[0]], p[f[1]], p[f[2]], p[f[3]]);
                let mut nn = (b - a).cross(c - a).normalized();
                if nn.dot((a + b + c) / 3.0 - m) < 0.0 {
                    nn = -nn;
                }
                n[fi] = nn;
            }
            for i in 0..4 {
                for j in i + 1..4 {
                    let ang = (-n[i].dot(n[j])).clamp(-1.0, 1.0).acos().to_degrees();
                    min_dih = min_dih.min(ang);
                }
            }
        }
        (min_dih, min_vr)
    }

    /// Add mid-edge nodes (TET10). Mid-nodes of edges on boundary faces are projected onto the surface
    /// (`grid`), unless that moves them more than a third of the edge or inverts an element.
    pub fn upgrade_tet10(&mut self, grid: &TriGrid) {
        let mut edges: Vec<(u32, u32, u32, u8)> = Vec::with_capacity(self.tets.len() * 6);
        for (ti, t) in self.tets.iter().enumerate() {
            for (ei, e) in TET_EDGES.iter().enumerate() {
                let (a, b) = (t[e[0]], t[e[1]]);
                edges.push((a.min(b), a.max(b), ti as u32, ei as u8));
            }
        }
        edges.sort_unstable();
        self.tet10 = self.tets.iter().map(|t| [t[0], t[1], t[2], t[3], 0, 0, 0, 0, 0, 0]).collect();
        let mut mid_edge: Vec<(u32, u32)> = Vec::new();
        let mut i = 0;
        while i < edges.len() {
            let (a, b) = (edges[i].0, edges[i].1);
            let id = (self.n_corner + mid_edge.len()) as u32;
            mid_edge.push((a, b));
            let mut j = i;
            while j < edges.len() && edges[j].0 == a && edges[j].1 == b {
                self.tet10[edges[j].2 as usize][4 + edges[j].3 as usize] = id;
                j += 1;
            }
            i = j;
        }
        self.nodes.truncate(self.n_corner);
        for &(a, b) in &mid_edge {
            let m = (self.nodes[a as usize] + self.nodes[b as usize]) * 0.5;
            self.nodes.push(m);
        }
        let mut mid_of: HashMap<(u32, u32), u32> = HashMap::with_capacity(mid_edge.len());
        for (k, (a, b)) in mid_edge.iter().enumerate() {
            mid_of.insert((*a, *b), (self.n_corner + k) as u32);
        }
        let mut projected: Vec<(u32, Vec3)> = Vec::new(); // (node, straight position)
        let mut seen: std::collections::HashSet<u32> = std::collections::HashSet::new();
        for f in &self.bfaces {
            for (p, q) in [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])] {
                let Some(&mid) = mid_of.get(&(p.min(q), p.max(q))) else { continue };
                if !seen.insert(mid) {
                    continue;
                }
                let (pa, pb) = (self.nodes[p as usize], self.nodes[q as usize]);
                let m = (pa + pb) * 0.5;
                let elen = (pa - pb).len();
                if let Some((x, d, _, _)) = grid.closest(m, 0.34 * elen, None) {
                    if d > 1e-12 * self.h {
                        projected.push((mid, m));
                        self.nodes[mid as usize] = x;
                    }
                }
            }
        }
        // Reject projections that spoil an element (Jacobian at Gauss points and nodes).
        let mut node_elems: HashMap<u32, Vec<u32>> = HashMap::new();
        for &(mid, _) in &projected {
            node_elems.insert(mid, Vec::new());
        }
        for (ti, el) in self.tet10.iter().enumerate() {
            for &n in &el[4..] {
                if let Some(v) = node_elems.get_mut(&n) {
                    v.push(ti as u32);
                }
            }
        }
        let mut reverted = 0;
        for &(mid, old) in &projected {
            if node_elems[&mid].iter().any(|&ti| !self.element_ok(ti as usize)) {
                self.nodes[mid as usize] = old;
                reverted += 1;
            }
        }
        // The one-by-one check above can leave an element bad when a neighbouring projection was reverted later:
        // straighten the curved mid-nodes of every element that still fails, until none does.
        let straight: HashMap<u32, Vec3> = projected.iter().copied().collect();
        for _ in 0..8 {
            let mut changed = false;
            for ti in 0..self.tet10.len() {
                if self.element_ok(ti) {
                    continue;
                }
                for k in 4..10 {
                    let n = self.tet10[ti][k];
                    if let Some(&old) = straight.get(&n) {
                        if (self.nodes[n as usize] - old).len_sq() > 0.0 {
                            self.nodes[n as usize] = old;
                            reverted += 1;
                            changed = true;
                        }
                    }
                }
            }
            if !changed {
                break;
            }
        }
        self.reverted_mid = reverted;
    }

    /// Positive Jacobian determinant (relative to the straight tet) at all nodes and Gauss points.
    pub fn element_ok(&self, ti: usize) -> bool {
        let el = &self.tet10[ti];
        let x: [[f64; 3]; 10] = std::array::from_fn(|i| self.nodes[el[i] as usize].to_array());
        let v0 = signed_vol(self.nodes[el[0] as usize], self.nodes[el[1] as usize], self.nodes[el[2] as usize], self.nodes[el[3] as usize]).abs() * 6.0;
        crate::tet10::jac_sample_points().iter().all(|&l| crate::tet10::det_j(&x, l) >= 0.1 * v0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use sculta_core::Scene;
    use sculta_lang::{eval_script, Dialect};

    fn mesh_of(src: &str) -> PolyMesh {
        let mut s = Scene::new();
        eval_script(&mut s, Dialect::Pipe, src).expect("script");
        let n = s.part_names();
        s.get_part(&n[0]).expect("part").as_ref().clone()
    }

    fn report(name: &str, m: &PolyMesh, h: f64) -> TetMesh {
        let t0 = std::time::Instant::now();
        let tm = generate(m, h).expect("mesh");
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let vol = m.signed_volume().abs();
        let (dih, vr) = tm.quality();
        eprintln!(
            "[{name}] h={h} tets={} nodes={} vol {:.4} vs mesh {:.4} ({:+.3}%) bvol {:.4} warped={} cuts={} inv={} nohit={} minvol={:.3e} min_dihedral={dih:.1} min_vr={vr:.4} bfaces={} [{ms:.0} ms]",
            tm.tets.len(), tm.nodes.len(), tm.stats.total_vol, vol, 100.0 * (tm.stats.total_vol - vol) / vol,
            tm.boundary_volume(), tm.stats.warped, tm.stats.cut_edges, tm.stats.inverted, tm.stats.no_hit, tm.stats.min_vol, tm.bfaces.len()
        );
        assert!((tm.boundary_volume() - tm.stats.total_vol).abs() < 1e-6 * vol, "boundary volume mismatch");
        tm
    }

    #[test]
    fn meshes_report() {
        let b = mesh_of("units(\"mm\")\nb = box(200, 20, 10)\n");
        report("box h=2.5", &b, 2.5);
        report("box h=3.3 (unaligned)", &b, 3.3);
        let c = mesh_of("units(\"mm\")\nc = cyl(10, 100, segs=64)\n");
        report("cyl h=2.5", &c, 2.5);
        report("cyl h=1.7", &c, 1.7);
        let p = mesh_of("units(\"mm\")\np = pipe(20, 10, 60, segs=96)\n");
        report("pipe h=2.5", &p, 2.5);
        let k = mesh_of("units(\"mm\")\nplate = box(100, 50, 5) | move(50, 25, 0) | cut(cyl(5, 10, z0=-5, segs=96))\n");
        report("kirsch quarter h=1.25", &k, 1.25);
    }
}
