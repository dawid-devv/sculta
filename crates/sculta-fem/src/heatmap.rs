//! Von Mises heatmap: re-mesh the part surface finely enough to resolve the voxel grid and
//! colour every small triangle by the stress of the nearest solid voxel.
//!
//! The refinement is conforming (Rivara longest-edge bisection with shared vertices), so
//! neighbouring coplanar triangles share indexed edges and the renderer, which only outlines
//! feature edges (dihedral > 22° or boundary), draws no mesh lines inside a flat region.

use crate::{FemError, FemSolution, Result};
use sculta_core::math::Vec3;
use sculta_core::render::render_view_png_bytes;
use sculta_core::{Material, PolyMesh};
use std::collections::HashMap;

/// Number of colour slots between 0 and the scale value.
pub const HEATMAP_SLOTS: usize = 10;
/// Soft cap on the number of coloured surface triangles.
const MAX_TRIANGLES: usize = 400_000;

/// Blue → cyan → green → yellow → red ramp, `t` in `0..=1`.
fn ramp(t: f64) -> [f32; 3] {
    const STOPS: [[f32; 3]; 5] = [
        [0.10, 0.20, 0.85],
        [0.10, 0.75, 0.90],
        [0.20, 0.80, 0.25],
        [0.97, 0.88, 0.15],
        [0.90, 0.12, 0.10],
    ];
    let x = t.clamp(0.0, 1.0) * (STOPS.len() - 1) as f64;
    let i = (x.floor() as usize).min(STOPS.len() - 2);
    let f = (x - i as f64) as f32;
    let (a, b) = (STOPS[i], STOPS[i + 1]);
    [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f]
}

fn slot_materials(scale_mpa: f64) -> Vec<Material> {
    (0..HEATMAP_SLOTS)
        .map(|s| {
            let t = (s as f64 + 0.5) / HEATMAP_SLOTS as f64;
            let c = ramp(t);
            Material {
                name: format!("vm_{:.0}MPa", t * scale_mpa),
                color: [c[0], c[1], c[2], 1.0],
                metallic: 0.05,
                roughness: 0.65,
                ..Default::default()
            }
        })
        .collect()
}

fn edge_key(a: usize, b: usize) -> (usize, usize) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

/// Indexed triangle mesh that is refined by conforming longest-edge bisection.
struct Refiner {
    verts: Vec<Vec3>,
    tris: Vec<[usize; 3]>,
    alive: Vec<bool>,
    edges: HashMap<(usize, usize), Vec<usize>>,
    n_alive: usize,
}

impl Refiner {
    fn new(verts: Vec<Vec3>, tris: &[[usize; 3]]) -> Self {
        let mut r = Self {
            verts,
            tris: Vec::with_capacity(tris.len()),
            alive: Vec::with_capacity(tris.len()),
            edges: HashMap::with_capacity(tris.len() * 2),
            n_alive: 0,
        };
        for &t in tris {
            r.add(t);
        }
        r
    }

    fn add(&mut self, t: [usize; 3]) -> usize {
        let id = self.tris.len();
        self.tris.push(t);
        self.alive.push(true);
        self.n_alive += 1;
        for i in 0..3 {
            self.edges.entry(edge_key(t[i], t[(i + 1) % 3])).or_default().push(id);
        }
        id
    }

    fn kill(&mut self, id: usize) {
        self.alive[id] = false;
        self.n_alive -= 1;
        let t = self.tris[id];
        for i in 0..3 {
            let k = edge_key(t[i], t[(i + 1) % 3]);
            if let Some(v) = self.edges.get_mut(&k) {
                v.retain(|&x| x != id);
                if v.is_empty() {
                    self.edges.remove(&k);
                }
            }
        }
    }

    fn len_sq(&self, a: usize, b: usize) -> f64 {
        (self.verts[a] - self.verts[b]).len_sq()
    }

    /// Longest edge under a total order (length, then vertex ids) shared by all triangles, so
    /// two neighbours always agree on which of their edges is "longest" when it is common.
    fn longest(&self, id: usize) -> (usize, usize) {
        let t = self.tris[id];
        let mut best = (t[0], t[1]);
        for i in 1..3 {
            let e = (t[i], t[(i + 1) % 3]);
            let (kb, ke) = (edge_key(best.0, best.1), edge_key(e.0, e.1));
            let ord = self.len_sq(e.0, e.1).total_cmp(&self.len_sq(best.0, best.1)).then(ke.cmp(&kb));
            if ord.is_gt() {
                best = e;
            }
        }
        best
    }

    fn neighbour(&self, id: usize, a: usize, b: usize) -> Option<usize> {
        self.edges.get(&edge_key(a, b))?.iter().copied().find(|&x| x != id)
    }

    /// Split triangle `id` at edge `(a, b)` with the new vertex `m`; orientation is preserved.
    fn split(&mut self, id: usize, a: usize, b: usize, m: usize) -> [usize; 2] {
        let t = self.tris[id];
        let i = (0..3)
            .find(|&i| edge_key(t[i], t[(i + 1) % 3]) == edge_key(a, b))
            .expect("edge belongs to triangle");
        let (p, q, r) = (t[i], t[(i + 1) % 3], t[(i + 2) % 3]);
        self.kill(id);
        [self.add([p, m, r]), self.add([m, q, r])]
    }

    /// Bisect until every edge is `<= max_edge`. Returns `false` if more than `cap` triangles
    /// would be needed.
    fn refine(&mut self, max_edge: f64, cap: usize) -> bool {
        let max_sq = max_edge * max_edge;
        let mut work: Vec<usize> = (0..self.tris.len()).collect();
        while let Some(t) = work.pop() {
            if !self.alive[t] {
                continue;
            }
            let (a, b) = self.longest(t);
            if self.len_sq(a, b) <= max_sq {
                continue;
            }
            // Rivara propagation: first split the neighbour chain until the shared edge is the
            // longest edge of both triangles, so the split never creates a T-junction.
            let mut stack = vec![t];
            while let Some(&cur) = stack.last() {
                if !self.alive[cur] {
                    stack.pop();
                    continue;
                }
                let (a, b) = self.longest(cur);
                let nb = self.neighbour(cur, a, b);
                if let Some(n) = nb {
                    let (c, d) = self.longest(n);
                    if edge_key(c, d) != edge_key(a, b) {
                        stack.push(n);
                        continue;
                    }
                }
                let m = self.verts.len();
                let mid = (self.verts[a] + self.verts[b]) * 0.5;
                self.verts.push(mid);
                let mut kids = self.split(cur, a, b, m).to_vec();
                if let Some(n) = nb {
                    kids.extend(self.split(n, a, b, m));
                }
                work.extend(kids);
                stack.pop();
                if self.n_alive > cap {
                    return false;
                }
            }
        }
        true
    }
}

/// Von Mises value (MPa) that maps to red: `scale_mpa` if given, else the report's headline p99 (max of cell and surface).
pub fn heatmap_scale_mpa(sol: &FemSolution, scale_mpa: Option<f64>) -> f64 {
    scale_mpa.filter(|s| s.is_finite() && *s > 0.0).unwrap_or_else(|| {
        let p = sol.report.vm_headline_mpa;
        if p > 0.0 {
            p
        } else if sol.report.vm_surf_max_mpa > 0.0 {
            sol.report.vm_surf_max_mpa
        } else {
            1.0
        }
    })
}

/// Build a copy of the part surface whose triangles carry one of [`HEATMAP_SLOTS`] stress
/// colours. `scale_mpa` is the von Mises value mapped to red (default: the report's p99).
pub fn stress_heatmap_mesh(mesh: &PolyMesh, sol: &FemSolution, scale_mpa: Option<f64>) -> PolyMesh {
    let scale = heatmap_scale_mpa(sol, scale_mpa);
    let scale_pa = scale * 1e6;

    let mut tris: Vec<[usize; 3]> = Vec::new();
    for fi in 0..mesh.faces.len() {
        tris.extend(mesh.triangulate_face(fi));
    }

    // Relax the edge threshold until the triangle budget is met.
    let cap = MAX_TRIANGLES.max(tris.len());
    let mut edge = sol.grid.h;
    let fine = loop {
        let mut r = Refiner::new(mesh.verts.clone(), &tris);
        if r.refine(edge, cap) {
            break r;
        }
        edge *= 1.3;
    };

    let mut out = PolyMesh::new();
    out.materials = slot_materials(scale);
    out.verts = fine.verts.clone();
    for (id, t) in fine.tris.iter().enumerate() {
        if !fine.alive[id] {
            continue;
        }
        let centroid = (fine.verts[t[0]] + fine.verts[t[1]] + fine.verts[t[2]]) / 3.0;
        let slot = match sol.vm_near(centroid) {
            Some(vm) => {
                let f = (vm / scale_pa).clamp(0.0, 1.0);
                ((f * HEATMAP_SLOTS as f64) as usize).min(HEATMAP_SLOTS - 1)
            }
            None => 0,
        };
        let fi = out.add_face(t.to_vec(), 0, None);
        out.faces[fi].mat_id = slot as u16;
    }
    out
}

/// Render the stress heatmap as a PNG (`view`: `quad|front|back|right|left|top|iso`).
pub fn render_stress_png(
    mesh: &PolyMesh,
    sol: &FemSolution,
    size: usize,
    view: &str,
    scale_mpa: Option<f64>,
) -> Result<Vec<u8>> {
    if mesh.faces.is_empty() {
        return Err(FemError::Render("cannot render heatmap of empty mesh".into()));
    }
    let hm = stress_heatmap_mesh(mesh, sol, scale_mpa);
    render_view_png_bytes(&hm, size, view).map_err(FemError::Render)
}

/// Render the part displaced by `u * scale`, coloured like the heatmap. The magnification is chosen so the
/// largest displacement is about 5 % of the bounding-box diagonal (1 if there is no displacement); returns
/// the PNG and that factor.
pub fn render_deformed_png(
    mesh: &PolyMesh,
    sol: &FemSolution,
    size: usize,
    view: &str,
    scale_mpa: Option<f64>,
) -> Result<(Vec<u8>, f64)> {
    if mesh.faces.is_empty() {
        return Err(FemError::Render("cannot render deformed shape of empty mesh".into()));
    }
    let mut hm = stress_heatmap_mesh(mesh, sol, scale_mpa);
    let m_per_unit = sol.unit.meters_per_unit();
    let umax_m = sol.report.umax_mm * 1e-3;
    let diag_m = mesh.aabb().size().len() * m_per_unit;
    let factor = if umax_m > 0.0 && umax_m.is_finite() && diag_m > 0.0 { 0.05 * diag_m / umax_m } else { 1.0 };
    for v in hm.verts.iter_mut() {
        let u = sol.displacement_interp(*v);
        *v = *v + Vec3::new(u[0], u[1], u[2]) * (factor / m_per_unit);
    }
    let png = render_view_png_bytes(&hm, size, view).map_err(FemError::Render)?;
    Ok((png, factor))
}
