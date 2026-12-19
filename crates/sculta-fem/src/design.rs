//! Engineering checks on a 3-D solution: the St.-Venant design value (peak outside the zone around load and
//! support patches), Tresca, required safety factor and the mesh rule for the wall at the peak.

use crate::bc::{parse_selector, point_triangle_distance};
use crate::{FemOptions, FemSolution};
use sculta_core::math::Vec3;
use sculta_core::PolyMesh;
use serde::Serialize;

/// Result of [`design_checks`] for one load case.
#[derive(Debug, Clone, Serialize)]
pub struct DesignCheck {
    /// Radius around load / support faces (model units) inside which results are not used for design.
    pub zone_radius: f64,
    /// Peak von Mises (cell or surface value) of the whole model, MPa.
    pub vm_all_mpa: f64,
    /// Peak von Mises / Tresca outside the zone, MPa: the design values.
    pub vm_design_mpa: f64,
    pub tresca_design_mpa: f64,
    /// `von_mises` or `tresca`: which design value drives `sf_design`.
    pub criterion: String,
    pub sf_design: f64,
    pub required_sf: f64,
    /// Cells (voxel) or lattice layers (tet10) through the wall at the design peak; `None` if not measurable.
    pub wall_cells_at_peak: Option<f64>,
    /// `OK` or the failed rules (`SF`, `MESH`, `SINGULAR`).
    pub verdict: String,
    pub notes: Vec<String>,
}

impl DesignCheck {
    pub fn text(&self, unit: &str) -> String {
        let mut s = format!(
            "  design (St.-Venant: zone {}{unit} around load/support patches ignored; point-load/fix peaks are not real): vm all={} outside={} tresca outside={} MPa -> SF_design=Re/{}={} (required {}) {}",
            crate::fmt_g(self.zone_radius),
            crate::fmt_g(self.vm_all_mpa),
            crate::fmt_g(self.vm_design_mpa),
            crate::fmt_g(self.tresca_design_mpa),
            if self.criterion == "tresca" { "tresca" } else { "vm" },
            crate::fmt_g(self.sf_design),
            crate::fmt_g(self.required_sf),
            self.verdict
        );
        for n in &self.notes {
            s.push_str("\n  design note: ");
            s.push_str(n);
        }
        s
    }
}

/// Tresca equivalent stress (largest minus smallest principal stress) of a Voigt stress (xx yy zz xy yz zx).
pub fn tresca(s: &[f64; 6]) -> f64 {
    let p = (s[0] + s[1] + s[2]) / 3.0;
    let (a, b, c) = (s[0] - p, s[1] - p, s[2] - p);
    let (xy, yz, zx) = (s[3], s[4], s[5]);
    let j2 = 0.5 * (a * a + b * b + c * c) + xy * xy + yz * yz + zx * zx;
    if j2 <= 1e-30 {
        return 0.0;
    }
    let j3 = a * (b * c - yz * yz) - xy * (xy * c - yz * zx) + zx * (xy * yz - b * zx);
    let arg = (1.5 * 3f64.sqrt() * j3 / j2.powf(1.5)).clamp(-1.0, 1.0);
    let theta = arg.acos() / 3.0;
    let r = 2.0 * (j2 / 3.0).sqrt();
    let k = 2.0 * std::f64::consts::PI / 3.0;
    let ps = [r * theta.cos(), r * (theta + k).cos(), r * (theta + 2.0 * k).cos()];
    ps.iter().cloned().fold(f64::MIN, f64::max) - ps.iter().cloned().fold(f64::MAX, f64::min)
}

fn ray_hit(o: Vec3, d: Vec3, a: Vec3, b: Vec3, c: Vec3) -> Option<f64> {
    let (e1, e2) = (b - a, c - a);
    let pv = d.cross(e2);
    let det = e1.dot(pv);
    if det.abs() < 1e-14 {
        return None;
    }
    let tv = o - a;
    let u = tv.dot(pv) / det;
    let qv = tv.cross(e1);
    let v = d.dot(qv) / det;
    let t = e2.dot(qv) / det;
    (u >= 0.0 && v >= 0.0 && u + v <= 1.0 && t > 1e-12).then_some(t)
}

/// Run the design checks of every case in `sols` (single part, model `mesh`).
pub fn design_checks(mesh: &PolyMesh, opts: &FemOptions, sols: &mut [FemSolution]) {
    for (ci, sol) in sols.iter_mut().enumerate() {
        let d = one(mesh, opts, ci, sol);
        sol.report.design = Some(d);
    }
}

fn one(mesh: &PolyMesh, opts: &FemOptions, ci: usize, sol: &FemSolution) -> DesignCheck {
    let h = sol.report.h;
    // Patch selectors: supports and the loads of this case.
    let mut sels: Vec<&str> = vec![opts.fix.as_str(), opts.load.as_str()];
    sels.extend(opts.fix_axes.iter().map(|a| a.sel.as_str()));
    for l in &opts.loads {
        sels.extend(l.selector());
    }
    if let Some(c) = opts.cases.get(ci) {
        sels.push(c.load.as_str());
        for l in &c.loads {
            sels.extend(l.selector());
        }
    }
    let mut tris: Vec<[Vec3; 3]> = Vec::new();
    let mut patch = 0.0f64; // characteristic size of the largest patch: sqrt(area)
    for s in sels.iter().filter(|s| !s.trim().is_empty()) {
        let Ok(sel) = parse_selector(s) else { continue };
        let mut area = 0.0;
        for fi in sel.select(mesh) {
            let v = &mesh.faces[fi].verts;
            for k in 1..v.len().saturating_sub(1) {
                let t = [mesh.verts[v[0]], mesh.verts[v[k]], mesh.verts[v[k + 1]]];
                area += 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).len();
                tris.push(t);
            }
        }
        patch = patch.max(area.sqrt());
    }
    let zone = (2.0 * h).max(patch);
    let n_el = sol.vm.len();
    let centre = |e: usize| -> Vec3 {
        if let Some(t) = &sol.tet {
            let q = t.mesh.tets[e];
            q.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &n| a + t.mesh.nodes[n as usize]) * 0.25
        } else {
            sol.grid.cell_center(sol.elem_cell[e])
        }
    };
    let in_zone = |p: Vec3| tris.iter().any(|t| point_triangle_distance(p, t[0], t[1], t[2]) <= zone);
    let (mut vm_all, mut vm_des, mut tr_des, mut peak) = (0.0f64, 0.0f64, 0.0f64, None::<usize>);
    // Design value on the neighbour-confirmed surface value (robust against single-cell spikes); not for tet meshes,
    // assemblies, or with SCULTA_PEAK=raw.
    let patch_mean = sol.tet.is_none()
        && sol.report.parts.is_empty()
        && std::env::var("SCULTA_PEAK").map_or(true, |v| v != "raw");
    for e in 0..n_el {
        let vs = if patch_mean {
            crate::voxel::confirmed_surface_vm(&sol.grid, &sol.cell_elem, &sol.elem_cell, &sol.vm_surf, e)
        } else {
            sol.vm_surf[e]
        };
        let v = sol.vm[e].max(vs);
        vm_all = vm_all.max(v);
        // the Tresca surface value follows the same confirmed/raw ratio as the von Mises one
        let surf_scale = if sol.vm_surf[e] > 0.0 { vs / sol.vm_surf[e] } else { 1.0 };
        let (tr_v, p) = (tresca(&sol.stress[e]).max(tresca(&sol.stress_surf[e]) * surf_scale), centre(e));
        if v <= vm_des && tr_v <= tr_des {
            continue;
        }
        if in_zone(p) {
            continue;
        }
        if v > vm_des {
            vm_des = v;
            peak = Some(e);
        }
        tr_des = tr_des.max(tr_v);
    }
    let mut notes = Vec::new();
    if peak.is_none() {
        vm_des = vm_all;
        tr_des = vm_all;
        notes.push("every element lies inside the load/support zone: the design value equals the overall peak (refine or enlarge the patches)".into());
    }
    let crit = if opts.tresca { "tresca" } else { "von_mises" };
    let eq = if opts.tresca { tr_des } else { vm_des };
    let sf = if eq > 0.0 { sol.report.yield_mpa / (eq * 1e-6) } else { f64::INFINITY };
    let wall = peak.and_then(|e| wall_cells(sol, e, centre(e)));
    let mut failed = Vec::new();
    if sf < opts.required_sf {
        failed.push("SF");
    }
    let (min_cells, what) = if sol.tet.is_some() { (2.0, "lattice layers") } else { (3.0, "voxels") };
    if let Some(w) = wall {
        if w < min_cells {
            failed.push("MESH");
            notes.push(format!("only {w:.1} {what} through the wall at the peak (< {min_cells}): the stress there is not resolved, refine"));
        }
    }
    if sol.report.convergence.as_ref().is_some_and(|c| c.verdict == "singular?") {
        failed.push("SINGULAR");
        notes.push("convergence check says singular?: the peak grows with refinement (sharp corner / point load), judge by a fillet or the nominal stress".into());
    } else if let Some(c) = sol.report.convergence.as_ref().filter(|c| c.verdict == "check") {
        notes.push(format!("convergence verdict 'check' (peak {:+.1} % h vs 1.5h)", c.vm_max_change_pct));
    }
    DesignCheck {
        zone_radius: zone,
        vm_all_mpa: vm_all * 1e-6,
        vm_design_mpa: vm_des * 1e-6,
        tresca_design_mpa: tr_des * 1e-6,
        criterion: crit.into(),
        sf_design: sf,
        required_sf: opts.required_sf,
        wall_cells_at_peak: wall,
        verdict: if failed.is_empty() { "OK".into() } else { format!("FAILED: {}", failed.join(", ")) },
        notes,
    }
}

/// Cells (voxel) or lattice layers (tet10) through the thinnest direction at element `e`.
fn wall_cells(sol: &FemSolution, e: usize, p: Vec3) -> Option<f64> {
    if let Some(t) = &sol.tet {
        let m = &t.mesh;
        let mut best = f64::INFINITY;
        for axis in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)] {
            let (mut fwd, mut back) = (f64::INFINITY, f64::INFINITY);
            for f in &m.bfaces {
                let (a, b, c) = (m.nodes[f[0] as usize], m.nodes[f[1] as usize], m.nodes[f[2] as usize]);
                if let Some(t) = ray_hit(p, axis, a, b, c) {
                    fwd = fwd.min(t);
                }
                if let Some(t) = ray_hit(p, -axis, a, b, c) {
                    back = back.min(t);
                }
            }
            if fwd.is_finite() && back.is_finite() {
                best = best.min(fwd + back);
            }
        }
        return best.is_finite().then(|| best / m.h);
    }
    let g = &sol.grid;
    let (i, j, k) = g.cell_ijk(sol.elem_cell[e]);
    let mut best = usize::MAX;
    for dir in 0..3 {
        let mut run = 1;
        for sgn in [-1isize, 1] {
            let mut c = [i as isize, j as isize, k as isize];
            loop {
                c[dir] += sgn;
                if !g.is_solid_signed(c[0], c[1], c[2]) {
                    break;
                }
                run += 1;
            }
        }
        best = best.min(run);
    }
    Some(best as f64)
}
