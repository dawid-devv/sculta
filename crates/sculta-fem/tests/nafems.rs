//! NAFEMS-style validation suite: LE1 (elliptic membrane), LE10 (thick plate under pressure) with the voxel and
//! tet10 solids, plus shell benchmarks (MacNeal-Harder hemisphere with 18 deg hole, twisted beam) with the shell
//! module. Each test prints `ROW|...` lines that are transcribed into `VALIDATION.md`.
//!
//! Run: `cargo test -p sculta-fem --release --test nafems -- --nocapture --test-threads=1`
//! LE11 (thermal stress) is not covered: sculta-fem has no thermal-expansion load (see VALIDATION.md).

#![allow(clippy::unwrap_used, clippy::too_many_arguments, clippy::needless_range_loop, reason = "test code")]

use sculta_core::math::Vec3;
use sculta_fem::shell::{solve_shell, ShellInput};
use sculta_fem::{analyze_script, AxisFix, ElemKind, FemOptions, FemSolution, Load};
use serde_json::{json, Value};
use std::f64::consts::PI;
use std::time::Instant;

fn row(case: &str, elem: &str, mesh: &str, quantity: &str, reference: f64, got: f64, tol_pct: f64, secs: f64) -> f64 {
    let err = 100.0 * (got - reference) / reference.abs();
    eprintln!("ROW|{case}|{elem}|{mesh}|{quantity}|{reference:.5}|{got:.5}|{err:+.2}|{tol_pct}|{secs:.2}");
    err
}

fn mesh_label(sol: &FemSolution) -> String {
    format!("{} h={} {} el/{} dof", sol.report.elem, sol.report.h, sol.report.cells, sol.report.dofs)
}

// ---------------------------------------------------------------------------------------------------------------
// LE1 / LE10: quarter of the elliptic annulus (outer 3.25 x 2.75, inner 2.0 x 1.0), metres.

fn quadrant_script(z0: f64, z1: f64) -> String {
    // Extra vertex (0, 2.6) on the x = 0 edge gives a small cap face used to pin rigid z motion (LE1).
    format!(
        "n = 64\n\
         outer = [(3.25*cos(0.5*pi*i/n), 2.75*sin(0.5*pi*i/n)) for i in range(n+1)]\n\
         inner = [(2.0*cos(0.5*pi*i/n), 1.0*sin(0.5*pi*i/n)) for i in range(n, -1, -1)]\n\
         plate = extrude2d(outer + [(0.0, 2.6)] + inner, {z0}, {z1})\n"
    )
}

/// Stress tensor next to point `d` (on the hole boundary, solid towards +x / +y / -z from there).
/// Tet10 returns the nearest mesh node (<= 1.5 h); voxel returns the first solid cell found on a short search.
fn probe(sol: &FemSolution, d: Vec3, h: f64, zdir: f64) -> [f64; 6] {
    if let Some(t) = &sol.tet {
        // inverse-distance-squared mean over all mesh nodes within one (actual) spacing of D
        let hh = sol.report.h;
        let (mut acc, mut wsum, mut near) = ([0.0; 6], 0.0, (f64::MAX, 0usize));
        for (i, p) in t.mesh.nodes.iter().enumerate() {
            let dist = (*p - d).len();
            if dist < near.0 {
                near = (dist, i);
            }
            if dist <= hh {
                let w = 1.0 / (dist * dist + (0.05 * hh).powi(2));
                for k in 0..6 {
                    acc[k] += w * t.node_stress[i][k];
                }
                wsum += w;
            }
        }
        if wsum == 0.0 {
            return t.node_stress[near.1];
        }
        return acc.map(|v| v / wsum);
    }
    for k in [0.2, 0.5, 0.8, 1.2, 1.6, 2.0, 2.5] {
        let p = Vec3::new(d.x + k * h, d.y + 0.3 * h, d.z + zdir * 0.5 * h);
        let (i, j, kk) = sol.grid.cell_coords_of(p);
        if sol.grid.is_solid_signed(i, j, kk) {
            // stress extrapolated to the true wall (cut-cell aware surface recovery), not the cell-centre value
            let c = sol.grid.cell_index(i as usize, j as usize, kk as usize);
            return sol.stress_surf[sol.cell_elem[c] as usize];
        }
    }
    panic!("no solid voxel next to point D");
}

fn custom(mut o: FemOptions) -> FemOptions {
    o.material = "custom".into();
    o.e_gpa = Some(210.0);
    o.poisson = Some(0.3);
    o.yield_mpa = Some(1e6);
    o
}

fn solid_le1(elem: ElemKind, h: f64) -> (f64, FemSolution, f64) {
    let t0 = Instant::now();
    let o = custom(FemOptions {
        fix: String::new(),
        fix_axes: vec![
            AxisFix::parse("min_x:x").unwrap(),
            AxisFix::parse("min_y:y").unwrap(),
            AxisFix::parse("box(-0.01,2.55,-1,0.01,2.8,1):z").unwrap(),
        ],
        loads: vec![Load::parse_pressure("sides&r>2.65:-10").unwrap()], // outward 10 MPa on the outer ellipse
        voxel: Some(h),
        elem,
        max_cells: 400_000,
        ..FemOptions::default()
    });
    let (_, sol) = analyze_script(&quadrant_script(0.0, 0.1), None, &o).expect("LE1 analysis");
    let s = probe(&sol, Vec3::new(2.0, 0.0, 0.05), h, 0.0);
    (s[1] / 1e6, sol, t0.elapsed().as_secs_f64())
}

fn solid_le10(elem: ElemKind, h: f64) -> (f64, FemSolution, f64) {
    let t0 = Instant::now();
    // Reference BCs (NAFEMS LE10 / Abaqus deck): ux = 0 on x = 0, uy = 0 on y = 0, ux = uy = 0 on the outer arc,
    // uz = 0 only on the mid-thickness line of the outer arc (z = 0.3). The plate is built from three layers so the
    // outer wall has a thin strip of faces at mid-thickness; `uz` is pinned on that strip only (a band of about one
    // cell/element around the line, see `Selector::Line` in bc.rs for the same idea on straight edges).
    let o = custom(FemOptions {
        fix: String::new(),
        fix_axes: vec![
            AxisFix::parse("min_x:x").expect("axis fix"),
            AxisFix::parse("min_y:y").expect("axis fix"),
            AxisFix::parse("sides&r>2.65:xy").expect("axis fix"),
            AxisFix::parse("sides&r>2.65&z>0.28&z<0.32:z").expect("axis fix"),
        ],
        loads: vec![Load::parse_pressure("top:1").expect("pressure")],
        voxel: Some(h),
        elem,
        max_cells: 400_000,
        ..FemOptions::default()
    });
    let script = format!(
        "{}plate = plate | add(extrude2d(outer + [(0.0, 2.6)] + inner, 0.0, 0.285)) | add(extrude2d(outer + [(0.0, 2.6)] + inner, 0.315, 0.6))\n",
        quadrant_script(0.285, 0.315)
    );
    let (_, sol) = analyze_script(&script, None, &o).expect("LE10 analysis");
    let s = probe(&sol, Vec3::new(2.0, 0.0, 0.6), h, -1.0);
    (s[1] / 1e6, sol, t0.elapsed().as_secs_f64())
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn le1_elliptic_membrane_voxel() {
    // Cut cells + wall recovery + pressure integrated on the CAD surface: -3.1 / -0.6 / -2.3 % (single-cell probe,
    // neighbouring boundary cells scatter by about +-3 %); cell-centre occupancy gave -16.7 / -12.4 / -8.5 %.
    for (h, tol) in [(0.05, 4.0), (0.025, 2.0), (0.0125, 3.0)] {
        let (s, sol, secs) = solid_le1(ElemKind::Voxel, h);
        let last = row("LE1", "voxel", &mesh_label(&sol), "sigma_yy at D [MPa]", 92.7, s, tol, secs);
        assert!(secs < 60.0);
        let (rep, raw) = (sol.report.vm_surf_max_mpa, sculta_fem::peak_raw_mpa(&sol));
        eprintln!(
            "[LE1 voxel h={h}] reported surface peak {rep:.2} MPa ({:+.1} %), peak_raw {raw:.2} MPa ({:+.1} %)",
            100.0 * (rep - 92.7) / 92.7,
            100.0 * (raw - 92.7) / 92.7
        );
        let rep_err = 100.0 * (rep - 92.7) / 92.7;
        // The reported surface peak (neighbour-confirmed) and the single-cell maximum, both against D. The global
        // maximum sits where the hole wall meets the plate faces (edge cells) and reads higher than the mid-plane
        // value at D at the finest size, so it gets a wider guard than the probe at D.
        assert!(rep_err.abs() < 7.0, "LE1 voxel h={h}: reported peak {rep} ({rep_err:+.1} %)");
        assert!(last.abs() < tol, "LE1 voxel h={h} error {last}%");
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn le1_elliptic_membrane_tet10() {
    let mut last = 0.0;
    for h in [0.1, 0.06, 0.045] {
        let (s, sol, secs) = solid_le1(ElemKind::Tet10, h);
        last = row("LE1", "tet10", &mesh_label(&sol), "sigma_yy at D [MPa]", 92.7, s, 5.0, secs);
        assert!(secs < 30.0);
    }
    assert!(last.abs() < 5.0, "LE1 tet10 error {last}%");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn le10_thick_plate_voxel() {
    let mut last = 0.0;
    for h in [0.1, 0.05, 0.025] {
        let (s, sol, secs) = solid_le10(ElemKind::Voxel, h);
        last = row("LE10", "voxel", &mesh_label(&sol), "sigma_yy at D top [MPa]", -5.38, s, 4.0, secs);
        assert!(secs < 60.0);
    }
    // D is a 90 degree corner (stress ill-defined there); h = 0.1 gives -19.7 %, then +2.7 / -0.8 %
    assert!(last.abs() < 4.0, "LE10 voxel error {last}%");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn le10_thick_plate_tet10() {
    let mut last = 0.0;
    for h in [0.15, 0.1, 0.08] {
        let (s, sol, secs) = solid_le10(ElemKind::Tet10, h);
        last = row("LE10", "tet10", &mesh_label(&sol), "sigma_yy at D top [MPa]", -5.38, s, 25.0, secs);
        assert!(secs < 60.0);
    }
    assert!(last.abs() < 25.0, "LE10 tet10 error {last}%");
}

// ---------------------------------------------------------------------------------------------------------------
// Shell benchmarks (shell module, JSON API)

fn shell(v: &Value) -> sculta_fem::shell::ShellResult {
    solve_shell(&ShellInput::from_json(&v.to_string()).unwrap()).unwrap()
}

fn sup(node: usize, fixed: [bool; 6]) -> Value {
    json!({"node": node, "fixed": fixed})
}

/// MacNeal-Harder hemisphere with an 18 degree hole, four alternating radial point loads (F = 1), quarter model.
/// Reference radial displacement under the load: 0.0924.
#[test]
fn hemisphere_with_hole_shell() {
    let (rad, t, e, nu) = (10.0, 0.04, 6.825e7, 0.3);
    let mut rows = Vec::new();
    for n in [8usize, 16, 24] {
        let t0 = Instant::now();
        // nodes: i along phi (0..90 deg), j along polar angle theta (18..90 deg)
        let id = |i: usize, j: usize| j * (n + 1) + i;
        let mut nodes = Vec::new();
        for j in 0..=n {
            for i in 0..=n {
                let th = (18.0 + 72.0 * j as f64 / n as f64) * PI / 180.0;
                let ph = 0.5 * PI * i as f64 / n as f64;
                nodes.push([rad * th.sin() * ph.cos(), rad * th.sin() * ph.sin(), rad * th.cos()]);
            }
        }
        let mut quads = Vec::new();
        for j in 0..n {
            for i in 0..n {
                quads.push(json!({"n": [id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)], "t": t}));
            }
        }
        let mut supports = Vec::new();
        for j in 0..=n {
            supports.push(sup(id(0, j), [false, true, false, true, false, true])); // plane y = 0
            supports.push(sup(id(n, j), [true, false, false, false, true, true])); // plane x = 0
        }
        supports.push(sup(id(0, n), [false, false, true, false, false, false])); // rigid z
        let loads = json!([
            {"node": id(0, n), "force": [1.0, 0.0, 0.0]},
            {"node": id(n, n), "force": [0.0, -1.0, 0.0]}
        ]);
        let v = json!({"e_gpa": e / 1e9, "nu": nu, "nodes": nodes, "quads": quads, "supports": supports, "loads": loads});
        let r = shell(&v);
        let ux = r.displacements[id(0, n)][0];
        let secs = t0.elapsed().as_secs_f64();
        let err = row("MH hemisphere 18deg", "shell MITC4", &format!("{n}x{n} quarter, {} dof", r.dofs), "ux under load", 0.0924, ux, 3.0, secs);
        rows.push(err);
        assert!(secs < 60.0);
    }
    assert!(rows.last().unwrap().abs() < 3.0, "hemisphere error {:?}", rows);
}

/// Cantilever strip of the MacNeal-Harder twisted-beam size (L = 12, w = 1.1, t = 0.32) with `twist_deg` of
/// twist over its length and a unit tip load along `dir`; returns the mean tip displacement along `dir`.
fn twisted_tip(nx: usize, ny: usize, twist_deg: f64, dir: usize) -> (f64, usize, f64) {
    let (l, w, t, e, nu) = (12.0, 1.1, 0.32, 29e6, 0.22);
    let t0 = Instant::now();
    let id = |i: usize, j: usize| j * (nx + 1) + i;
    let mut nodes = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            let x = l * i as f64 / nx as f64;
            let a = twist_deg.to_radians() * i as f64 / nx as f64;
            let y0 = w * (j as f64 / ny as f64 - 0.5);
            nodes.push([x, y0 * a.cos(), y0 * a.sin()]);
        }
    }
    let mut quads = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            quads.push(json!({"n": [id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)], "t": t}));
        }
    }
    let mut supports = Vec::new();
    let mut loads = Vec::new();
    for j in 0..=ny {
        supports.push(sup(id(0, j), [true; 6]));
        let share = if j == 0 || j == ny { 0.5 } else { 1.0 } / ny as f64;
        let mut f = [0.0; 3];
        f[dir] = share;
        loads.push(json!({"node": id(nx, j), "force": f}));
    }
    let v = json!({"e_gpa": e / 1e9, "nu": nu, "nodes": nodes, "quads": quads, "supports": supports, "loads": loads});
    let r = shell(&v);
    let tip: f64 = (0..=ny).map(|j| r.displacements[id(nx, j)][dir]).sum::<f64>() / (ny + 1) as f64;
    (tip, r.dofs, t0.elapsed().as_secs_f64())
}

/// Straight (untwisted) control strip against Euler-Bernoulli + shear beam theory.
#[test]
fn straight_strip_control() {
    let (l, w, t, e, nu): (f64, f64, f64, f64, f64) = (12.0, 1.1, 0.32, 29e6, 0.22);
    let g = e / (2.0 * (1.0 + nu));
    for (dir, inertia, depth, label) in [(2usize, w * t.powi(3) / 12.0, t, "z (thin direction)"), (1usize, t * w.powi(3) / 12.0, w, "y (width direction)")] {
        let beam = l.powi(3) / (3.0 * e * inertia) + l / (5.0 / 6.0 * g * w * t);
        let _ = depth;
        let (tip, dofs, secs) = twisted_tip(24, 4, 0.0, dir);
        row("straight strip control", "shell MITC4", &format!("24x4, {dofs} dof"), &format!("tip load along {label}"), beam, tip, 3.0, secs);
    }
}

/// MacNeal-Harder twisted beam (90 degree twist), unit tip load. Reference tip displacement: 5.424e-3 for the
/// load along the root thickness direction (z) and 1.754e-3 along the root width direction (y); an
/// Euler-Bernoulli integral over the twisting section gives 5.426e-3 / 1.746e-3.
#[test]
fn twisted_beam_shell() {
    let mut worst: f64 = 0.0;
    for (dir, refv, label) in [(2usize, 5.424e-3, "tip load along z (root thickness dir.)"), (1usize, 1.754e-3, "tip load along y (root width dir.)")] {
        for (nx, ny) in [(12usize, 2usize), (24, 4), (48, 6)] {
            let (tip, dofs, secs) = twisted_tip(nx, ny, 90.0, dir);
            let err = row("MH twisted beam", "shell MITC4", &format!("{nx}x{ny}, {dofs} dof"), label, refv, tip, 2.0, secs);
            assert!(secs < 60.0);
            if (nx, ny) == (48, 6) {
                worst = worst.max(err.abs());
            }
        }
    }
    assert!(worst < 2.0, "twisted beam worst error {worst}%");
}
