//! Cell-centred occupancy voxelizer for watertight meshes (X-scanline ray parity).

use sculta_core::math::Vec3;
use sculta_core::PolyMesh;

/// Regular grid of cubic cells with edge `h` (model units). A cell is solid when its centre
/// lies inside the mesh.
#[derive(Debug, Clone)]
pub struct VoxelGrid {
    pub origin: Vec3,
    pub h: f64,
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub solid: Vec<bool>,
}

impl VoxelGrid {
    #[inline]
    pub fn cell_index(&self, i: usize, j: usize, k: usize) -> usize {
        i + self.nx * (j + self.ny * k)
    }

    #[inline]
    pub fn cell_ijk(&self, c: usize) -> (usize, usize, usize) {
        (c % self.nx, (c / self.nx) % self.ny, c / (self.nx * self.ny))
    }

    #[inline]
    pub fn node_index(&self, i: usize, j: usize, k: usize) -> usize {
        i + (self.nx + 1) * (j + (self.ny + 1) * k)
    }

    #[inline]
    pub fn node_ijk(&self, n: usize) -> (usize, usize, usize) {
        let sx = self.nx + 1;
        let sy = self.ny + 1;
        (n % sx, (n / sx) % sy, n / (sx * sy))
    }

    pub fn node_count(&self) -> usize {
        (self.nx + 1) * (self.ny + 1) * (self.nz + 1)
    }

    pub fn node_pos(&self, n: usize) -> Vec3 {
        let (i, j, k) = self.node_ijk(n);
        self.origin + Vec3::new(i as f64, j as f64, k as f64) * self.h
    }

    pub fn cell_center(&self, c: usize) -> Vec3 {
        let (i, j, k) = self.cell_ijk(c);
        self.origin + Vec3::new(i as f64 + 0.5, j as f64 + 0.5, k as f64 + 0.5) * self.h
    }

    /// Solid test with signed indices; out-of-grid cells are empty.
    #[inline]
    pub fn is_solid_signed(&self, i: isize, j: isize, k: isize) -> bool {
        if i < 0 || j < 0 || k < 0 {
            return false;
        }
        let (i, j, k) = (i as usize, j as usize, k as usize);
        if i >= self.nx || j >= self.ny || k >= self.nz {
            return false;
        }
        self.solid[self.cell_index(i, j, k)]
    }

    /// Cell coordinates (possibly outside the grid) containing `p`.
    pub fn cell_coords_of(&self, p: Vec3) -> (isize, isize, isize) {
        let q = (p - self.origin) / self.h;
        (q.x.floor() as isize, q.y.floor() as isize, q.z.floor() as isize)
    }

    /// Global node indices of the 8 corners of cell `(i, j, k)` in standard hex order:
    /// bottom face counter-clockwise (−−−, +−−, ++−, −+−), then the top face.
    pub fn cell_nodes(&self, i: usize, j: usize, k: usize) -> [usize; 8] {
        [
            self.node_index(i, j, k),
            self.node_index(i + 1, j, k),
            self.node_index(i + 1, j + 1, k),
            self.node_index(i, j + 1, k),
            self.node_index(i, j, k + 1),
            self.node_index(i + 1, j, k + 1),
            self.node_index(i + 1, j + 1, k + 1),
            self.node_index(i, j + 1, k + 1),
        ]
    }

    pub fn solid_count(&self) -> usize {
        self.solid.iter().filter(|&&s| s).count()
    }
}

/// Voxelize a closed mesh with cubic cells of edge `h`. The grid is centred on the mesh
/// bounding box, so box-like parts whose sizes are multiples of `h` align exactly.
pub fn voxelize(mesh: &PolyMesh, h: f64) -> Result<VoxelGrid, String> {
    if !(h.is_finite() && h > 0.0) {
        return Err(format!("voxel size must be finite and > 0 (got {h})"));
    }
    let (origin, nx, ny, nz) = grid_for(mesh.aabb(), h)?;
    let solid = fill_solid(mesh, origin, h, nx, ny, nz);
    Ok(VoxelGrid { origin, h, nx, ny, nz, solid })
}

/// Voxelize several closed parts onto ONE shared grid (centred on the union bounding box). Returns the grid
/// (`solid` = cell centre inside any part), the owner part index of every cell (`u8::MAX` = empty; where
/// parts overlap the LATER part owns the cell) and the number of cells claimed by more than one part.
pub fn voxelize_parts(meshes: &[&PolyMesh], h: f64) -> Result<(VoxelGrid, Vec<u8>, usize), String> {
    if !(h.is_finite() && h > 0.0) {
        return Err(format!("voxel size must be finite and > 0 (got {h})"));
    }
    if meshes.is_empty() || meshes.len() >= u8::MAX as usize {
        return Err(format!("{} parts: need 1..={}", meshes.len(), u8::MAX - 1));
    }
    let mut bb = sculta_core::math::Aabb::empty();
    for m in meshes {
        let b = m.aabb();
        if !b.is_valid() {
            return Err("a part mesh is empty".into());
        }
        bb.min = bb.min.min(b.min);
        bb.max = bb.max.max(b.max);
    }
    let (origin, nx, ny, nz) = grid_for(bb, h)?;
    let mut owner = vec![u8::MAX; nx * ny * nz];
    let mut overlaps = 0usize;
    for (pi, m) in meshes.iter().enumerate() {
        let solid = fill_solid(m, origin, h, nx, ny, nz);
        for (c, &s) in solid.iter().enumerate() {
            if s {
                if owner[c] != u8::MAX {
                    overlaps += 1;
                }
                owner[c] = pi as u8;
            }
        }
    }
    let solid = owner.iter().map(|&o| o != u8::MAX).collect();
    Ok((VoxelGrid { origin, h, nx, ny, nz, solid }, owner, overlaps))
}

fn grid_for(bb: sculta_core::math::Aabb, h: f64) -> Result<(Vec3, usize, usize, usize), String> {
    if !bb.is_valid() {
        return Err("mesh is empty".into());
    }
    let size = bb.size();
    let center = bb.center();
    let n_of = |s: f64| ((s / h) - 1e-9).ceil().max(1.0) as usize;
    let (nx, ny, nz) = (n_of(size.x), n_of(size.y), n_of(size.z));
    let cells = nx.saturating_mul(ny).saturating_mul(nz);
    if cells > 50_000_000 {
        return Err(format!("voxel grid {nx}x{ny}x{nz} is too large; increase the voxel size"));
    }
    let origin = center - Vec3::new(nx as f64, ny as f64, nz as f64) * (0.5 * h);
    Ok((origin, nx, ny, nz))
}

/// Occupancy of the cells whose centre lies inside `mesh` (X-scanline parity).
fn fill_solid(mesh: &PolyMesh, origin: Vec3, h: f64, nx: usize, ny: usize, nz: usize) -> Vec<bool> {
    // Tiny deterministic jitter so rays never pass exactly through mesh vertices or edges.
    let ey = 1.371e-7 * h;
    let ez = 2.713e-7 * h;
    let mut rows: Vec<Vec<f64>> = vec![Vec::new(); ny * nz];

    for fi in 0..mesh.faces.len() {
        for [ia, ib, ic] in mesh.triangulate_face(fi) {
            let (a, b, c) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
            let ymin = a.y.min(b.y).min(c.y);
            let ymax = a.y.max(b.y).max(c.y);
            let zmin = a.z.min(b.z).min(c.z);
            let zmax = a.z.max(b.z).max(c.z);
            let lo = |v: f64, o: f64, e: f64, n: usize| -> usize {
                (((v - o - e) / h - 0.5).ceil()).clamp(0.0, n as f64) as usize
            };
            let hi = |v: f64, o: f64, e: f64, n: usize| -> isize {
                (((v - o - e) / h - 0.5).floor()).min(n as f64 - 1.0) as isize
            };
            let (j0, j1) = (lo(ymin, origin.y, ey, ny), hi(ymax, origin.y, ey, ny));
            let (k0, k1) = (lo(zmin, origin.z, ez, nz), hi(zmax, origin.z, ez, nz));
            if j1 < j0 as isize || k1 < k0 as isize {
                continue;
            }
            // Barycentric setup in the (y, z) projection.
            let d1y = b.y - a.y;
            let d1z = b.z - a.z;
            let d2y = c.y - a.y;
            let d2z = c.z - a.z;
            let det = d1y * d2z - d1z * d2y;
            if det.abs() < 1e-30 {
                continue;
            }
            let inv = 1.0 / det;
            for k in k0..=(k1 as usize) {
                let pz = origin.z + (k as f64 + 0.5) * h + ez;
                for j in j0..=(j1 as usize) {
                    let py = origin.y + (j as f64 + 0.5) * h + ey;
                    let ry = py - a.y;
                    let rz = pz - a.z;
                    let u = (ry * d2z - rz * d2y) * inv;
                    let v = (d1y * rz - d1z * ry) * inv;
                    if u >= 0.0 && v >= 0.0 && u + v <= 1.0 {
                        let x = a.x + u * (b.x - a.x) + v * (c.x - a.x);
                        rows[k * ny + j].push(x);
                    }
                }
            }
        }
    }

    let mut solid = vec![false; nx * ny * nz];
    for k in 0..nz {
        for j in 0..ny {
            let row = &mut rows[k * ny + j];
            if row.is_empty() {
                continue;
            }
            row.sort_by(f64::total_cmp);
            let mut ptr = 0usize;
            for i in 0..nx {
                let x = origin.x + (i as f64 + 0.5) * h;
                while ptr < row.len() && row[ptr] < x {
                    ptr += 1;
                }
                if ptr % 2 == 1 {
                    solid[i + nx * (j + ny * k)] = true;
                }
            }
        }
    }

    solid
}

/// Cut-cell volume fractions: every cell gets the fraction of its volume inside the mesh, estimated with
/// `sub x sub` X-rays per cell (exact along x). Returns the grid (`solid` = fraction >= `min_frac`; the
/// parity-rule occupancy is replaced) and the fraction per cell (0 for empty cells).
pub fn voxelize_frac(mesh: &PolyMesh, h: f64, sub: usize, min_frac: f64) -> Result<(VoxelGrid, Vec<f32>), String> {
    voxelize_frac_moments(mesh, h, sub, min_frac).map(|(g, f, _)| (g, f))
}

/// [`voxelize_frac`] plus the centroid of the filled part of every cell in the cell's natural coordinates
/// (each axis -1..1; `[0, 0, 0]` for full and empty cells). A wall that ends inside a cell pulls the centroid
/// towards the side where the material is, which tells the solver how to place the cut-cell stiffness.
pub fn voxelize_frac_moments(mesh: &PolyMesh, h: f64, sub: usize, min_frac: f64) -> Result<FracMoments, String> {
    if !(h.is_finite() && h > 0.0) {
        return Err(format!("voxel size must be finite and > 0 (got {h})"));
    }
    let sub = sub.max(1);
    let (origin, nx, ny, nz) = grid_for(mesh.aabb(), h)?;
    let (nys, nzs) = (ny * sub, nz * sub);
    let hs = h / sub as f64;
    let ey = 1.371e-7 * h;
    let ez = 2.713e-7 * h;
    let mut rows: Vec<Vec<f64>> = vec![Vec::new(); nys * nzs];
    for fi in 0..mesh.faces.len() {
        for [ia, ib, ic] in mesh.triangulate_face(fi) {
            let (a, b, c) = (mesh.verts[ia], mesh.verts[ib], mesh.verts[ic]);
            let lo = |v: f64, o: f64, e: f64, n: usize| -> usize { (((v - o - e) / hs - 0.5).ceil()).clamp(0.0, n as f64) as usize };
            let hi = |v: f64, o: f64, e: f64, n: usize| -> isize { (((v - o - e) / hs - 0.5).floor()).min(n as f64 - 1.0) as isize };
            let (j0, j1) = (lo(a.y.min(b.y).min(c.y), origin.y, ey, nys), hi(a.y.max(b.y).max(c.y), origin.y, ey, nys));
            let (k0, k1) = (lo(a.z.min(b.z).min(c.z), origin.z, ez, nzs), hi(a.z.max(b.z).max(c.z), origin.z, ez, nzs));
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
                let pz = origin.z + (k as f64 + 0.5) * hs + ez;
                for j in j0..=(j1 as usize) {
                    let py = origin.y + (j as f64 + 0.5) * hs + ey;
                    let (ry, rz) = (py - a.y, pz - a.z);
                    let u = (ry * d2z - rz * d2y) * inv;
                    let v = (d1y * rz - d1z * ry) * inv;
                    if u >= 0.0 && v >= 0.0 && u + v <= 1.0 {
                        rows[k * nys + j].push(a.x + u * (b.x - a.x) + v * (c.x - a.x));
                    }
                }
            }
        }
    }
    let mut frac = vec![0.0f32; nx * ny * nz];
    let mut mom = vec![[0.0f64; 3]; nx * ny * nz];
    let w = 1.0 / (sub * sub) as f64;
    for kk in 0..nzs {
        for jj in 0..nys {
            let row = &mut rows[kk * nys + jj];
            if row.len() < 2 {
                continue;
            }
            row.sort_by(f64::total_cmp);
            let base = nx * (jj / sub + ny * (kk / sub));
            // Ray position inside its cell in natural coordinates (-1..1).
            let ly = 2.0 * ((jj % sub) as f64 + 0.5) / sub as f64 - 1.0;
            let lz = 2.0 * ((kk % sub) as f64 + 0.5) / sub as f64 - 1.0;
            for pair in row.chunks_exact(2) {
                let (x0, x1) = (pair[0], pair[1]);
                let i0 = (((x0 - origin.x) / h).floor().max(0.0)) as usize;
                let i1 = (((x1 - origin.x) / h).floor().max(0.0) as usize).min(nx - 1);
                for i in i0..=i1 {
                    let xs = origin.x + i as f64 * h;
                    let (a, b) = (x0.max(xs), x1.min(xs + h));
                    let ov = (b - a).max(0.0);
                    let wf = ov / h * w;
                    frac[base + i] += wf as f32;
                    let lx = (a + b - 2.0 * xs) / h - 1.0;
                    let m = &mut mom[base + i];
                    m[0] += wf * lx;
                    m[1] += wf * ly;
                    m[2] += wf * lz;
                }
            }
        }
    }
    let solid: Vec<bool> = frac.iter().map(|&f| f as f64 >= min_frac).collect();
    let cent: Vec<[f32; 3]> = frac
        .iter()
        .zip(&mom)
        .map(|(&f, m)| if f > 1e-6 { [(m[0] / f as f64) as f32, (m[1] / f as f64) as f32, (m[2] / f as f64) as f32] } else { [0.0; 3] })
        .collect();
    for f in frac.iter_mut() {
        *f = f.min(1.0);
    }
    Ok((VoxelGrid { origin, h, nx, ny, nz, solid }, frac, cent))
}

/// Grid, per-cell fill fraction and per-cell fill centroid (natural coordinates; x exact, y and z sampled).
pub type FracMoments = (VoxelGrid, Vec<f32>, Vec<[f32; 3]>);

/// Material of a cut cell modelled as disjoint boxes in natural coordinates (`[-1, 1]³`), and its fill fraction.
pub type CellShape = (Vec<([f64; 3], [f64; 3])>, f32);

/// Largest mismatch between the fill a shape model predicts for a ray pass and the fill that pass measured.
const SHAPE_TOL: f64 = 0.02;
/// Box extents are rounded to multiples of 1/64 of the cell (keeps the element palette small).
const SHAPE_LEVELS: f64 = 64.0;

/// Shape model for the partly filled cells of a cut-cell grid. The X-ray pass of [`voxelize_frac_moments`] is exact
/// along x but samples y and z in steps of `1/sub`, so a wall ending inside a cell across y or z gets a fill that is
/// off by up to `1/(2 sub)` of the cell, and a scaled full cell spreads the material over the whole cell. This casts
/// the same rays along y and along z (by permuting the mesh axes; the grid is centred on the bounding box, so the
/// cells coincide). Along each ray axis the fill centroid then gives the extent of the material exactly for two
/// shapes: a box against the cell's faces (a wall face, an outer edge or corner: extent = 1 − |offset|) and a union
/// of slabs (an inner corner where walls meet: extent = |offset| · fill / (1 − fill)). The model whose predicted fill
/// matches what all three passes measured (within [`SHAPE_TOL`]) is returned and `frac` set to its fill; curved or slanted cuts
/// (bores, chamfers) match neither and keep the scaled full cell (`None`).
pub fn cut_cell_slabs(mesh: &PolyMesh, grid: &VoxelGrid, sub: usize, frac: &mut [f32], cent_x: &[[f32; 3]]) -> Result<Vec<Option<CellShape>>, String> {
    let (nx, ny, nz) = (grid.nx, grid.ny, grid.nz);
    let n = nx * ny * nz;
    let mut out = vec![None; n];
    if frac.len() != n || cent_x.len() != n {
        return Ok(out);
    }
    let partial = |f: f64| f > 1e-3 && f < 0.995;
    let permuted = |map: fn(Vec3) -> Vec3| -> PolyMesh {
        let mut m = mesh.clone();
        for v in m.verts.iter_mut() {
            *v = map(*v);
        }
        m
    };
    // Rays along y: coordinates (y, z, x); rays along z: coordinates (z, x, y).
    let (gy, fy, cy) = voxelize_frac_moments(&permuted(|v| Vec3::new(v.y, v.z, v.x)), grid.h, sub, 0.0)?;
    let (gz, fz, cz) = voxelize_frac_moments(&permuted(|v| Vec3::new(v.z, v.x, v.y)), grid.h, sub, 0.0)?;
    if (gy.nx, gy.ny, gy.nz) != (ny, nz, nx) || (gz.nx, gz.ny, gz.nz) != (nz, nx, ny) {
        return Ok(out);
    }
    let q = |e: f64| ((e * SHAPE_LEVELS).round() / SHAPE_LEVELS).clamp(1.0 / SHAPE_LEVELS, 1.0);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let c = i + nx * (j + ny * k);
                if !grid.solid[c] {
                    continue;
                }
                let iy = j + ny * (k + nz * i);
                let iz = k + nz * (i + nx * j);
                // Each pass is exact only along its own rays: every axis is read from its own pass.
                let f = [frac[c].min(1.0) as f64, fy[iy].min(1.0) as f64, fz[iz].min(1.0) as f64];
                let off = [cent_x[c][0] as f64, cy[iy][0] as f64, cz[iz][0] as f64];
                let fm = (f[0] + f[1] + f[2]) / 3.0;
                if !partial(fm) {
                    continue;
                }
                let axes: Vec<usize> = (0..3).filter(|&a| partial(f[a]) && off[a].abs() > 0.02).collect();
                if axes.is_empty() {
                    continue;
                }
                let high = |a: usize| off[a] > 0.0;
                // Box against the faces: extent 1 - |offset| on every cut axis.
                let e_box: Vec<f64> = axes.iter().map(|&a| q(1.0 - off[a].abs())).collect();
                let fill_box: f64 = e_box.iter().product();
                // Union of slabs: |offset| * f = e (1 - e) * prod(1 - e_other) and 1 - f = prod(1 - e) give e directly.
                let e_uni: Vec<f64> = axes.iter().map(|&a| q(off[a].abs() * f[a] / (1.0 - f[a]))).collect();
                let fill_uni = 1.0 - e_uni.iter().map(|e| 1.0 - e).product::<f64>();
                // Each pass reads its own axis exactly but the other two at `sub` ray positions per cell: predict what
                // every pass would measure for the model and take the worst mismatch.
                let ray = |e: f64| (e * sub as f64).round() / sub as f64;
                let resid = |es: &[f64], union: bool| -> f64 {
                    (0..3)
                        .map(|p| {
                            let mut pred = 1.0f64;
                            for (&a, &e) in axes.iter().zip(es) {
                                let v = if a == p { e } else { ray(e) };
                                pred *= if union { 1.0 - v } else { v };
                            }
                            let pred = if union { 1.0 - pred } else { pred };
                            (pred - f[p]).abs()
                        })
                        .fold(0.0, f64::max)
                };
                let (r_box, r_uni) = (resid(&e_box, false), resid(&e_uni, true));
                let slab = |a: usize, e: f64| if high(a) { [1.0 - 2.0 * e, 1.0] } else { [-1.0, -1.0 + 2.0 * e] };
                // An edge or corner box with a thin extent leaves the cell's far nodes almost unattached (stiffness
                // ~ e³); such cells keep the scaled full cell. A one-axis slab is safe at any thickness.
                let box_ok = axes.len() == 1 || e_box.iter().all(|&e| e >= 0.25);
                let (boxes, fill) = if box_ok && r_box <= r_uni && r_box < SHAPE_TOL {
                    let (mut lo, mut hi) = ([-1.0; 3], [1.0; 3]);
                    for (&a, &e) in axes.iter().zip(&e_box) {
                        [lo[a], hi[a]] = slab(a, e);
                    }
                    (vec![(lo, hi)], fill_box)
                } else if r_uni < SHAPE_TOL && e_uni.iter().all(|&e| e < 1.0) {
                    // Disjoint pieces: the slab of each axis minus the slabs of the axes before it.
                    let mut boxes = Vec::new();
                    for (idx, (&a, &e)) in axes.iter().zip(&e_uni).enumerate() {
                        let (mut lo, mut hi) = ([-1.0; 3], [1.0; 3]);
                        [lo[a], hi[a]] = slab(a, e);
                        for (&b, &eb) in axes.iter().zip(&e_uni).take(idx) {
                            [lo[b], hi[b]] = if high(b) { [-1.0, 1.0 - 2.0 * eb] } else { [-1.0 + 2.0 * eb, 1.0] };
                        }
                        boxes.push((lo, hi));
                    }
                    (boxes, fill_uni)
                } else {
                    continue;
                };
                frac[c] = fill as f32;
                out[c] = Some((boxes, fill as f32));
            }
        }
    }
    Ok(out)
}

/// Surface von Mises of element `e`, confirmed by its neighbours: the second largest value among the element and
/// the boundary elements within 1.5 cells (face and edge neighbours) that share an exposed face direction with it.
/// A lone boundary cell can read 5-20 % high from the staircase (a sliver of material at the wall); a value that no
/// neighbour on the same surface reaches is not reported as the peak. Unlike a patch mean this does not lower a
/// genuine peak on a steep gradient (Kirsch hole: mean -4...-6 points, this value = single-cell peak). Elements
/// without an exposed face, or without such neighbours, return their own value.
pub fn confirmed_surface_vm(grid: &VoxelGrid, cell_elem: &[u32], elem_cell: &[usize], vm_surf: &[f64], e: usize) -> f64 {
    let exposed = |i: isize, j: isize, k: isize| -> [bool; 6] {
        let mut f = [false; 6];
        for (d, o) in [[-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1]].iter().enumerate() {
            f[d] = !grid.is_solid_signed(i + o[0], j + o[1], k + o[2]);
        }
        f
    };
    let (ci, cj, ck) = grid.cell_ijk(elem_cell[e]);
    let (ci, cj, ck) = (ci as isize, cj as isize, ck as isize);
    let mine = exposed(ci, cj, ck);
    if !mine.iter().any(|&b| b) {
        return vm_surf[e];
    }
    let mut vals = vec![vm_surf[e]];
    for dk in -1isize..=1 {
        for dj in -1isize..=1 {
            for di in -1isize..=1 {
                if (di, dj, dk) == (0, 0, 0) || di * di + dj * dj + dk * dk > 2 {
                    continue;
                }
                let (i, j, k) = (ci + di, cj + dj, ck + dk);
                if !grid.is_solid_signed(i, j, k) {
                    continue;
                }
                let ne = cell_elem[grid.cell_index(i as usize, j as usize, k as usize)];
                if ne == u32::MAX {
                    continue;
                }
                let theirs = exposed(i, j, k);
                if (0..6).any(|d| mine[d] && theirs[d]) {
                    vals.push(vm_surf[ne as usize]);
                }
            }
        }
    }
    vals.sort_by(|a, b| b.total_cmp(a));
    vals.get(1).copied().unwrap_or(vals[0])
}
