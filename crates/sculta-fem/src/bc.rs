//! Boundary conditions: map Sculta face selectors onto exposed voxel faces.

use crate::voxel::VoxelGrid;
use sculta_core::math::Vec3;
use sculta_core::{FaceSelector, PolyMesh};

/// Face selector: Sculta's [`FaceSelector`] atoms plus FEM-side radial selectors, combined with
/// `a|b` (or), `a&b` (and) and `!a` (not).
pub enum Selector {
    /// Any selector understood by `FaceSelector::parse_simple` (`min_x`, `top`, `tag:x`, …).
    Core(FaceSelector),
    /// `r<V`, `r>V` (distance from the Z axis), `rx<V`, `rx>V`, `ry<V`, `ry>V` (X / Y axis).
    /// A face matches when **all** of its vertices satisfy the bound, so annular end caps never
    /// match a bore selector such as `r<15` on a tube with `ri = 10`, `ro = 20`.
    Radial { axis: char, greater: bool, v: f64 },
    /// `x<V`, `x>V`, `y<V`, `y>V`, `z<V`, `z>V`: a face matches when **all** of its vertices satisfy the
    /// bound (the core selector tests the face centroid, so triangles of a big planar face leak in).
    Coord { axis: usize, greater: bool, v: f64 },
    /// `near(x,y,z,r)`: a face matches when all of its vertices lie within `r` of the point (a sphere patch).
    Sphere { c: Vec3, r: f64 },
    /// `box(x0,y0,z0,x1,y1,z1)`: a face matches when all of its vertices lie inside the box (inclusive).
    Box { lo: Vec3, hi: Vec3 },
    /// `line(x0,y0,z0,x1,y1,z1,tol)`: a face matches when all of its vertices lie within `tol` of the segment
    /// (a strip of faces along an edge or a split line). Face level like every selector: the support spreads over
    /// the nodes of the matched faces (about one cell or element wide), it is not a single node row.
    Line { a: Vec3, b: Vec3, tol: f64 },
    Not(Box<Selector>),
    And(Box<Selector>, Box<Selector>),
    Or(Box<Selector>, Box<Selector>),
}

impl Selector {
    /// Indices of the matching mesh faces.
    pub fn select(&self, mesh: &PolyMesh) -> Vec<usize> {
        self.mask(mesh).iter().enumerate().filter(|(_, &m)| m).map(|(i, _)| i).collect()
    }

    fn mask(&self, mesh: &PolyMesh) -> Vec<bool> {
        let n = mesh.faces.len();
        match self {
            Selector::Core(sel) => {
                let mut m = vec![false; n];
                for fi in sel.select(mesh) {
                    if fi < n {
                        m[fi] = true;
                    }
                }
                m
            }
            Selector::Radial { axis, greater, v } => mesh
                .faces
                .iter()
                .map(|f| {
                    !f.verts.is_empty()
                        && f.verts.iter().all(|&vi| {
                            let p = mesh.verts[vi];
                            let d = match axis {
                                'x' => p.y.hypot(p.z),
                                'y' => p.x.hypot(p.z),
                                _ => p.x.hypot(p.y),
                            };
                            if *greater {
                                d > *v
                            } else {
                                d < *v
                            }
                        })
                })
                .collect(),
            Selector::Coord { axis, greater, v } => mesh
                .faces
                .iter()
                .map(|f| {
                    !f.verts.is_empty()
                        && f.verts.iter().all(|&vi| {
                            let p = mesh.verts[vi].to_array()[*axis];
                            if *greater {
                                p > *v
                            } else {
                                p < *v
                            }
                        })
                })
                .collect(),
            Selector::Sphere { c, r } => mesh
                .faces
                .iter()
                .map(|f| !f.verts.is_empty() && f.verts.iter().all(|&vi| (mesh.verts[vi] - *c).len() <= *r))
                .collect(),
            Selector::Box { lo, hi } => mesh
                .faces
                .iter()
                .map(|f| {
                    !f.verts.is_empty()
                        && f.verts.iter().all(|&vi| {
                            let p = mesh.verts[vi];
                            p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y && p.z >= lo.z && p.z <= hi.z
                        })
                })
                .collect(),
            Selector::Line { a, b, tol } => {
                let ab = *b - *a;
                let l2 = ab.dot(ab).max(1e-300);
                mesh.faces
                    .iter()
                    .map(|f| {
                        !f.verts.is_empty()
                            && f.verts.iter().all(|&vi| {
                                let p = mesh.verts[vi];
                                let t = ((p - *a).dot(ab) / l2).clamp(0.0, 1.0);
                                (p - (*a + ab * t)).len() <= *tol
                            })
                    })
                    .collect()
            }
            Selector::Not(a) => a.mask(mesh).into_iter().map(|b| !b).collect(),
            Selector::And(a, b) => {
                a.mask(mesh).into_iter().zip(b.mask(mesh)).map(|(x, y)| x && y).collect()
            }
            Selector::Or(a, b) => {
                a.mask(mesh).into_iter().zip(b.mask(mesh)).map(|(x, y)| x || y).collect()
            }
        }
    }
}

fn parse_radial(s: &str) -> Result<Option<Selector>, String> {
    let low = s.trim().to_ascii_lowercase();
    for (prefix, axis) in [("rx", 'x'), ("ry", 'y'), ("r", 'z')] {
        let Some(rest) = low.strip_prefix(prefix) else { continue };
        let (greater, num) = if let Some(n) = rest.strip_prefix('<') {
            (false, n)
        } else if let Some(n) = rest.strip_prefix('>') {
            (true, n)
        } else {
            continue;
        };
        let v: f64 = num.trim().parse().map_err(|_| format!("bad radius in selector '{s}'"))?;
        if !v.is_finite() || v < 0.0 {
            return Err(format!("radius must be finite and >= 0 in selector '{s}'"));
        }
        return Ok(Some(Selector::Radial { axis, greater, v }));
    }
    Ok(None)
}

fn parse_coord(s: &str) -> Result<Option<Selector>, String> {
    let low = s.trim().to_ascii_lowercase();
    let mut chars = low.chars();
    let axis = match chars.next() {
        Some('x') => 0,
        Some('y') => 1,
        Some('z') => 2,
        _ => return Ok(None),
    };
    let rest = chars.as_str().trim_start();
    let (greater, num) = if let Some(n) = rest.strip_prefix('<') {
        (false, n)
    } else if let Some(n) = rest.strip_prefix('>') {
        (true, n)
    } else {
        return Ok(None);
    };
    let v: f64 = num.trim().parse().ok().filter(|v: &f64| v.is_finite()).ok_or_else(|| format!("bad coordinate in selector '{s}'"))?;
    Ok(Some(Selector::Coord { axis, greater, v }))
}

/// `near(x,y,z,r)`, `box(x0,y0,z0,x1,y1,z1)` and `line(x0,y0,z0,x1,y1,z1,tol)` (numbers only, any spacing).
fn parse_patch(s: &str) -> Result<Option<Selector>, String> {
    let low = s.trim().to_ascii_lowercase();
    let (name, want) = if low.starts_with("line(") {
        ("line", 7)
    } else if low.starts_with("near(") {
        ("near", 4)
    } else if low.starts_with("box(") {
        ("box", 6)
    } else {
        return Ok(None);
    };
    let inner = low[name.len()..].strip_prefix('(').and_then(|r| r.strip_suffix(')')).ok_or_else(|| format!("selector '{s}' must look like {name}(...)"))?;
    let v: Vec<f64> = inner
        .split(',')
        .map(|t| t.trim().parse::<f64>().ok().filter(|x| x.is_finite()).ok_or_else(|| format!("bad number '{}' in selector '{s}'", t.trim())))
        .collect::<Result<_, _>>()?;
    if v.len() != want {
        return Err(format!("{name}() needs {want} numbers ({}), got {} in '{s}'", match want { 4 => "x,y,z,r", 7 => "x0,y0,z0,x1,y1,z1,tol", _ => "x0,y0,z0,x1,y1,z1" }, v.len()));
    }
    if want == 7 {
        if v[6] <= 0.0 {
            return Err(format!("tolerance must be > 0 in selector '{s}'"));
        }
        return Ok(Some(Selector::Line { a: Vec3::new(v[0], v[1], v[2]), b: Vec3::new(v[3], v[4], v[5]), tol: v[6] }));
    }
    if want == 4 {
        if v[3] <= 0.0 {
            return Err(format!("radius must be > 0 in selector '{s}'"));
        }
        return Ok(Some(Selector::Sphere { c: Vec3::new(v[0], v[1], v[2]), r: v[3] }));
    }
    let lo = Vec3::new(v[0].min(v[3]), v[1].min(v[4]), v[2].min(v[5]));
    let hi = Vec3::new(v[0].max(v[3]), v[1].max(v[4]), v[2].max(v[5]));
    Ok(Some(Selector::Box { lo, hi }))
}

/// Tag carried by every face of part `name` in an assembly's combined mesh (`part:NAME` selects them).
pub fn part_tag(name: &str) -> String {
    format!("part:{name}")
}

fn parse_atom(atom: &str) -> Result<Selector, String> {
    if let Some(name) = atom.strip_prefix("part:") {
        if name.is_empty() {
            return Err("empty part name in 'part:'".into());
        }
        return Ok(Selector::Core(FaceSelector::Tag(part_tag(name))));
    }
    if let Some(p) = parse_patch(atom)? {
        return Ok(p);
    }
    if let Some(r) = parse_radial(atom)? {
        return Ok(r);
    }
    if let Some(c) = parse_coord(atom)? {
        return Ok(c);
    }
    Ok(Selector::Core(FaceSelector::parse_simple(atom)?))
}

/// Parse a selector with simple combinators on top of [`FaceSelector::parse_simple`] and the
/// radial selectors: `a|b` (or), `a&b` (and), `!a` (not). `&` binds tighter than `|`.
pub fn parse_selector(s: &str) -> Result<Selector, String> {
    let s = s.trim();
    if s.is_empty() {
        return Err("empty face selector".into());
    }
    // `part:NAME:REST` restricts the whole selector REST (including its `|` and `&`) to the faces of part NAME.
    if let Some(after) = s.strip_prefix("part:") {
        let end = after.find(|c: char| !(c.is_alphanumeric() || matches!(c, '_' | '-' | '.'))).unwrap_or(after.len());
        if after[end..].starts_with(':') && end > 0 {
            let inner = parse_selector(&after[end + 1..])?;
            let part = Selector::Core(FaceSelector::Tag(part_tag(&after[..end])));
            return Ok(Selector::And(Box::new(part), Box::new(inner)));
        }
    }
    let mut or_terms = Vec::new();
    for or_part in s.split('|') {
        let mut and_terms = Vec::new();
        for atom in or_part.split('&') {
            let atom = atom.trim();
            if atom.is_empty() {
                return Err(format!("empty term in selector '{s}'"));
            }
            let sel = if let Some(rest) = atom.strip_prefix('!') {
                Selector::Not(Box::new(parse_atom(rest)?))
            } else {
                parse_atom(atom)?
            };
            and_terms.push(sel);
        }
        let mut it = and_terms.into_iter();
        let first = it.next().ok_or("empty selector")?;
        or_terms.push(it.fold(first, |acc, t| Selector::And(Box::new(acc), Box::new(t))));
    }
    let mut it = or_terms.into_iter();
    let first = it.next().ok_or("empty selector")?;
    Ok(it.fold(first, |acc, t| Selector::Or(Box::new(acc), Box::new(t))))
}

/// Outward normals of the 6 cell faces: −x, +x, −y, +y, −z, +z.
pub const DIRS: [[isize; 3]; 6] = [[-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1]];

/// Grid nodes `(i, j, k)` of the 4 corners of face `dir` of cell `(i, j, k)`.
pub fn face_nodes(grid: &VoxelGrid, i: usize, j: usize, k: usize, dir: usize) -> [usize; 4] {
    let (a, b, c) = (i, j, k);
    match dir {
        0 => [grid.node_index(a, b, c), grid.node_index(a, b + 1, c), grid.node_index(a, b + 1, c + 1), grid.node_index(a, b, c + 1)],
        1 => [grid.node_index(a + 1, b, c), grid.node_index(a + 1, b + 1, c), grid.node_index(a + 1, b + 1, c + 1), grid.node_index(a + 1, b, c + 1)],
        2 => [grid.node_index(a, b, c), grid.node_index(a + 1, b, c), grid.node_index(a + 1, b, c + 1), grid.node_index(a, b, c + 1)],
        3 => [grid.node_index(a, b + 1, c), grid.node_index(a + 1, b + 1, c), grid.node_index(a + 1, b + 1, c + 1), grid.node_index(a, b + 1, c + 1)],
        4 => [grid.node_index(a, b, c), grid.node_index(a + 1, b, c), grid.node_index(a + 1, b + 1, c), grid.node_index(a, b + 1, c)],
        _ => [grid.node_index(a, b, c + 1), grid.node_index(a + 1, b, c + 1), grid.node_index(a + 1, b + 1, c + 1), grid.node_index(a, b + 1, c + 1)],
    }
}

/// Result of mapping a selector onto the voxel boundary.
pub struct BoundarySelection {
    /// Selected exposed faces as `(cell, dir)`.
    pub faces: Vec<(usize, usize)>,
    /// Number of mesh faces the selector matched.
    pub mesh_faces: usize,
}

/// Select exposed voxel faces lying within `0.9 h` of a selected mesh triangle whose normal
/// roughly agrees with the voxel face normal.
pub fn select_boundary_faces(
    mesh: &PolyMesh,
    grid: &VoxelGrid,
    sel: &Selector,
) -> BoundarySelection {
    let mesh_faces = sel.select(mesh);
    let h = grid.h;
    let tol = 0.9 * h;
    let mut mark = vec![false; grid.solid.len() * 6];
    let mut faces = Vec::new();
    for &fi in &mesh_faces {
        for [ia, ib, ic] in mesh.triangulate_face(fi) {
            let (a, b, c) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
            let n = (b - a).cross(c - a);
            let nl = n.len();
            if nl < 1e-30 {
                continue;
            }
            let n = n / nl;
            let lo = a.min(b).min(c) - Vec3::new(tol, tol, tol);
            let hi = a.max(b).max(c) + Vec3::new(tol, tol, tol);
            let (i0, j0, k0) = grid.cell_coords_of(lo);
            let (i1, j1, k1) = grid.cell_coords_of(hi);
            let clamp = |v: isize, n: usize| v.clamp(0, n as isize - 1) as usize;
            for k in clamp(k0, grid.nz)..=clamp(k1, grid.nz) {
                for j in clamp(j0, grid.ny)..=clamp(j1, grid.ny) {
                    for i in clamp(i0, grid.nx)..=clamp(i1, grid.nx) {
                        let cell = grid.cell_index(i, j, k);
                        if !grid.solid[cell] {
                            continue;
                        }
                        let center = grid.cell_center(cell);
                        for (d, dv) in DIRS.iter().enumerate() {
                            if mark[cell * 6 + d] {
                                continue;
                            }
                            let (ni, nj, nk) = (i as isize + dv[0], j as isize + dv[1], k as isize + dv[2]);
                            if grid.is_solid_signed(ni, nj, nk) {
                                continue;
                            }
                            let fnrm = Vec3::new(dv[0] as f64, dv[1] as f64, dv[2] as f64);
                            if fnrm.dot(n) < 0.3 {
                                continue;
                            }
                            let fc = center + fnrm * (0.5 * h);
                            if point_triangle_distance(fc, a, b, c) <= tol {
                                mark[cell * 6 + d] = true;
                                faces.push((cell, d));
                            }
                        }
                    }
                }
            }
        }
    }
    BoundarySelection { faces, mesh_faces: mesh_faces.len() }
}

/// Euclidean distance from `p` to triangle `abc` (Ericson, Real-Time Collision Detection 5.1.5).
pub fn point_triangle_distance(p: Vec3, a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return (p - a).len();
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return (p - b).len();
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return (p - (a + ab * v)).len();
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return (p - c).len();
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return (p - (a + ac * w)).len();
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return (p - (b + (c - b) * w)).len();
    }
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    (p - (a + ab * v + ac * w)).len()
}

/// True (mesh) outward normal and the signed offset of the voxel face centre from the surface plane
/// (`> 0`: the face lies outside the true surface) for every exposed voxel face that is not in `skip`
/// (`cell * 6 + dir`), taken from the nearest mesh triangle within `1.5 h` of the face centre whose normal agrees with the
/// voxel face normal (`dot >= 0.3`). Faces without such a triangle are left out.
pub fn free_face_normals(
    mesh: &PolyMesh,
    grid: &VoxelGrid,
    skip: &std::collections::HashSet<usize>,
) -> std::collections::HashMap<usize, (Vec3, f64)> {
    use std::collections::HashMap;
    let h = grid.h;
    let tol = 1.5 * h;
    let bin = 2.0 * h;
    let key = |p: Vec3| -> (i64, i64, i64) {
        let q = (p - grid.origin) / bin;
        (q.x.floor() as i64, q.y.floor() as i64, q.z.floor() as i64)
    };
    let mut tris: Vec<(Vec3, Vec3, Vec3, Vec3)> = Vec::new();
    for fi in 0..mesh.faces.len() {
        for [ia, ib, ic] in mesh.triangulate_face(fi) {
            let (a, b, c) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
            let n = (b - a).cross(c - a);
            let nl = n.len();
            if nl > 1e-30 {
                tris.push((a, b, c, n / nl));
            }
        }
    }
    let mut bins: HashMap<(i64, i64, i64), Vec<u32>> = HashMap::new();
    for (t, (a, b, c, _)) in tris.iter().enumerate() {
        let lo = key(a.min(*b).min(*c) - Vec3::new(tol, tol, tol));
        let hi = key(a.max(*b).max(*c) + Vec3::new(tol, tol, tol));
        for k in lo.2..=hi.2 {
            for j in lo.1..=hi.1 {
                for i in lo.0..=hi.0 {
                    bins.entry((i, j, k)).or_default().push(t as u32);
                }
            }
        }
    }
    let mut out = HashMap::new();
    for cell in (0..grid.solid.len()).filter(|&c| grid.solid[c]) {
        let (i, j, k) = grid.cell_ijk(cell);
        let center = grid.cell_center(cell);
        for (d, dv) in DIRS.iter().enumerate() {
            if skip.contains(&(cell * 6 + d))
                || grid.is_solid_signed(i as isize + dv[0], j as isize + dv[1], k as isize + dv[2])
            {
                continue;
            }
            let fnrm = Vec3::new(dv[0] as f64, dv[1] as f64, dv[2] as f64);
            let fc = center + fnrm * (0.5 * h);
            let Some(list) = bins.get(&key(fc)) else { continue };
            let mut best: Option<(f64, Vec3, f64)> = None;
            for &t in list {
                let (a, b, c, n) = tris[t as usize];
                if fnrm.dot(n) < 0.3 {
                    continue;
                }
                let dist = point_triangle_distance(fc, a, b, c);
                if dist <= tol && best.is_none_or(|(bd, _, _)| dist < bd) {
                    // signed offset of the voxel face centre from the true surface plane (> 0: face lies outside)
                    best = Some((dist, n, (fc - a).dot(n)));
                }
            }
            if let Some((_, n, off)) = best {
                out.insert(cell * 6 + d, (n, off));
            }
        }
    }
    out
}

/// [`no_faces_message`] plus the extent of the analysed part, so a wrong coordinate (a part centred on the origin
/// instead of starting at 0, mm vs m) is visible at once.
pub fn no_faces_with_extent(mesh: &PolyMesh, what: &str, sel: &str, mesh_faces: usize, h: f64) -> String {
    let mut s = no_faces_message(what, sel, mesh_faces, h);
    let bb = mesh.aabb();
    if bb.is_valid() {
        let g = |v: f64| crate::fmt_g(v);
        s.push_str(&format!(
            ". Part extent: x {}..{}, y {}..{}, z {}..{} (model units; min_x/max_x/top/bottom are the faces at these ends)",
            g(bb.min.x), g(bb.max.x), g(bb.min.y), g(bb.max.y), g(bb.min.z), g(bb.max.z)
        ));
    }
    s
}

/// Actionable error text for a selector that produced no voxel boundary faces.
pub fn no_faces_message(what: &str, sel: &str, mesh_faces: usize, h: f64) -> String {
    if mesh_faces == 0 {
        format!(
            "{what} selector '{sel}' matched no mesh faces (a selector tests whole faces: x/y/z/r bounds are strict and need EVERY face vertex inside, so a bound exactly on a face edge matches nothing and long faces must be split by profile points; check the bound and the part units; min_x..max_z, top, bottom, tag:NAME also exist)"
        )
    } else {
        format!(
            "{what} selector '{sel}' matched {mesh_faces} mesh faces but none reaches a voxel boundary at h={h}: the faces are thinner than a cell or lie between cells; pass a smaller voxel or widen the selector"
        )
    }
}
