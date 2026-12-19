//! Validation of the load types (torque, pressure, gravity) and radial selectors against
//! closed-form solutions. Run in release: `cargo test -p sculta-fem --release -- --nocapture`.
//! The large models are skipped in debug builds (`cargo test` without `--release`).

use sculta_core::math::Vec3;
use sculta_fem::bc::parse_selector;
use sculta_fem::{analyze_script, FemOptions, FemSolution, Load};

const E: f64 = 210e9;
const NU: f64 = 0.3;

fn opts(fix: &str, loads: Vec<Load>, voxel: f64) -> FemOptions {
    FemOptions { fix: fix.into(), loads, voxel: Some(voxel), ..FemOptions::default() }
}

fn pct(measured: f64, expected: f64) -> f64 {
    100.0 * (measured - expected) / expected
}

/// `(cell centre in model units, Voigt stress in Pa)` of every solid cell.
fn cells(sol: &FemSolution) -> Vec<(Vec3, [f64; 6])> {
    (0..sol.grid.solid.len())
        .filter(|&c| sol.grid.solid[c])
        .map(|c| (sol.grid.cell_center(c), sol.stress[sol.cell_elem[c] as usize]))
        .collect()
}

fn log(name: &str, sol: &FemSolution) {
    let r = &sol.report;
    eprintln!(
        "[{name}] h={} cells={} dofs={} cg_it={} res={:.1e} eq_err={:.1e} solve={:.0}ms",
        r.h, r.cells, r.dofs, r.iterations, r.rel_residual, r.equilibrium_error, r.solve_ms
    );
}

#[test]
fn radial_selectors_pick_the_bore_only() {
    let (mesh, _) = analyze_script(
        "units(\"mm\")\ntube = pipe(20, 10, 120)\n",
        None,
        &opts("bottom", vec![Load::parse_pressure("r<15:10").unwrap()], 2.5),
    )
    .unwrap();
    let bore = parse_selector("r<15").unwrap().select(&mesh);
    let outer = parse_selector("r>15").unwrap().select(&mesh);
    let rest = parse_selector("!r<15&!r>15").unwrap().select(&mesh);
    eprintln!("[selectors] bore={} outer={} caps/other={}", bore.len(), outer.len(), rest.len());
    assert!(!bore.is_empty() && !outer.is_empty());
    for &fi in &bore {
        for &vi in &mesh.faces[fi].verts {
            let p = mesh.verts[vi];
            assert!((p.x.hypot(p.y) - 10.0).abs() < 1e-6, "bore face vertex off the bore: {p:?}");
        }
    }
    assert_eq!(bore.len() + outer.len() + rest.len(), mesh.faces.len());
    assert!(parse_selector("rx>3&top").is_ok() && parse_selector("ry<2|min_x").is_ok());
    assert!(parse_selector("r<abc").is_err() && parse_selector("r<-1").is_err());
}

#[test]
fn coordinate_selectors_need_every_vertex_inside() {
    // A plate with batch-cut holes: its big planar faces are split, so a centroid test would let slivers of the top
    // and bottom faces into `x>28&x<42`; the all-vertices rule must select the hole walls only.
    let (mesh, _) = analyze_script(
        "units(\"mm\")\nflange = box(100, 60, 8) | cut(cyl(5, 20), at=[(-35,0,0),(35,0,0)])\n",
        None,
        &opts("min_x", vec![Load::parse_pressure("r>0:1").unwrap()], 2.0),
    )
    .unwrap();
    for (src, axis, lo, hi) in [("x>28&x<42", 0, 28.0, 42.0), ("x>-42&x<-28", 0, -42.0, -28.0), ("y<-2", 1, f64::NEG_INFINITY, -2.0)] {
        let sel = parse_selector(src).unwrap().select(&mesh);
        assert!(!sel.is_empty(), "{src} matched nothing");
        for &fi in &sel {
            for &vi in &mesh.faces[fi].verts {
                let p = mesh.verts[vi].to_array()[axis];
                assert!(p > lo && p < hi, "{src}: face {fi} has a vertex at {p}");
            }
        }
    }
    // Strict bound exactly on a feature edge matches nothing; whitespace and case are tolerated; garbage stays an error.
    assert!(parse_selector("z>4").unwrap().select(&mesh).is_empty());
    assert!(!parse_selector(" Z > 3.9 ").unwrap().select(&mesh).is_empty());
    assert!(parse_selector("x>abc").is_err() && parse_selector("x>nan").is_err());
}

#[test]
fn bad_numeric_options_are_rejected_and_unbalanced_torque_is_flagged() {
    let code = "units(\"mm\")\nbar = cyl(10, 50, segs=24)\n";
    let base = FemOptions { fix: "bottom".into(), load: "top".into(), force: [0.0, 0.0, -10.0], voxel: Some(2.5), ..FemOptions::default() };
    for (o, what) in [
        (FemOptions { tol: 0.0, ..base.clone() }, "tol"),
        (FemOptions { tol: f64::NAN, ..base.clone() }, "tol"),
        (FemOptions { max_iter: 0, ..base.clone() }, "max_iter"),
        (FemOptions { max_cells: 0, ..base.clone() }, "max_cells"),
        (FemOptions { density: Some(-1.0), ..base.clone() }, "density"),
    ] {
        let e = analyze_script(code, None, &o).err().expect("must fail").to_string();
        assert!(e.contains(what), "{what}: {e}");
    }
    // Radial-only supports leave the rotation about Z free: a lone torque has no equilibrium and must be flagged.
    let o = FemOptions {
        fix: String::new(),
        fix_axes: vec![sculta_fem::AxisFix::parse("r>9&z>3&z<11:r").unwrap(), sculta_fem::AxisFix::parse("r<2.5&z<1:z").unwrap()],
        loads: vec![Load::parse_torque("r<11&z>49:0,0,10").unwrap()],
        load: String::new(),
        force: [0.0; 3],
        ..base
    };
    let bar = "units(\"mm\")\nbar = revolve([(0,0), (2,0), (10,0), (10,4), (10,10), (10,40), (10,50), (2,50), (0,50)], segs=24)\n";
    let (_, sol) = analyze_script(bar, None, &o).unwrap();
    assert!(sol.report.warnings.iter().any(|w| w.contains("net moment about Z")), "{:?}", sol.report.warnings);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn shaft_torsion_matches_saint_venant() {
    let t = 10.0; // N*m
    let (mesh, sol) = analyze_script(
        "units(\"mm\")\nshaft = cyl(10, 100, segs=64)\n",
        None,
        &opts("bottom", vec![Load::parse_torque("top:0,0,10").unwrap()], 1.0),
    )
    .unwrap();
    log("torsion", &sol);
    assert!(sol.report.converged);

    // The applied moment equals T and the net force vanishes.
    let l = &sol.report.loads[0];
    eprintln!("[torsion] applied M={:?} N*m, F={:?} N", l.moment_nm, l.force_n);
    assert!((l.moment_nm[2] - t).abs() < 1e-3 * t, "Mz {}", l.moment_nm[2]);
    assert!(l.moment_nm[0].abs() < 1e-3 && l.moment_nm[1].abs() < 1e-3);
    assert!(l.force_n.iter().all(|f| f.abs() < 1e-6), "net force {:?}", l.force_n);

    let bb = mesh.aabb();
    let (z_top, z_mid) = (bb.max.z, 0.5 * (bb.min.z + bb.max.z));
    let len_m = (bb.max.z - bb.min.z) * 1e-3;
    let g = E / (2.0 * (1.0 + NU));
    let j = std::f64::consts::PI * (10e-3f64).powi(4) / 2.0;

    // Twist from the tangential displacement of top-face nodes at r = 5 mm.
    let phi_exp = t * len_m / (g * j);
    let pts = [(5.0, 0.0), (-5.0, 0.0), (0.0, 5.0), (0.0, -5.0), (3.0, 4.0), (-3.0, 4.0), (3.0, -4.0), (-3.0, -4.0)];
    let mut phi = 0.0;
    for (x, y) in pts {
        let u = sol.displacement_at(Vec3::new(x, y, z_top)).expect("node");
        let r: f64 = (x * x + y * y).sqrt();
        let ut = (u[0] * -y + u[1] * x) / r;
        phi += ut / (r * 1e-3) / pts.len() as f64;
    }
    eprintln!("[torsion] twist {phi:.6e} rad vs {phi_exp:.6e} ({:+.2}%)", pct(phi, phi_exp));
    assert!((phi - phi_exp).abs() <= 0.05 * phi_exp, "twist {phi} vs {phi_exp}");

    // Shear stress in the band r = 4..6 mm at mid-height: tau = T r / J.
    let (mut num, mut den, mut n) = (0.0, 0.0, 0);
    for (c, s) in cells(&sol) {
        let r = c.x.hypot(c.y);
        if (c.z - z_mid).abs() <= 1.0 && (4.0..=6.0).contains(&r) {
            num += s[4].hypot(s[5]);
            den += t * r * 1e-3 / j;
            n += 1;
        }
    }
    let ratio = num / den;
    let tau_exp = t * 5e-3 / j / 1e6;
    eprintln!(
        "[torsion] tau(r=5) {:.4} MPa vs {tau_exp:.4} ({:+.2}%) from {n} cells",
        ratio * tau_exp,
        pct(ratio, 1.0)
    );
    assert!(n > 20 && (ratio - 1.0).abs() <= 0.08, "shear stress ratio {ratio}");
}

/// Solves the pressurised tube at voxel size `vox` and returns (hoop ratio at r=15, u_r(ro) ratio),
/// both numerical / analytic (Lame, plane stress, open ends, evaluated at mid-height).
fn lame_ratios(vox: f64) -> (f64, f64) {
    let (p, ri, ro) = (10.0, 10.0, 20.0); // MPa, mm
    let (mesh, sol) = analyze_script(
        "units(\"mm\")\ntube = pipe(20, 10, 120)\n",
        None,
        &opts("bottom", vec![Load::parse_pressure("r<15:10").expect("valid load spec")], vox),
    )
    .expect("analysis succeeds");
    log("lame", &sol);
    assert!(sol.report.converged);

    // Net force of a closed bore under uniform pressure is ~0 (relative to the total radial load).
    let l = &sol.report.loads[0];
    let radial_total = p * 1e6 * 2.0 * std::f64::consts::PI * ri * 1e-3 * 0.12;
    let f_net = Vec3::new(l.force_n[0], l.force_n[1], l.force_n[2]).len();
    eprintln!("[lame] net force {f_net:.3} N vs total radial load {radial_total:.0} N");
    assert!(f_net < 0.03 * radial_total, "net force {f_net}");

    let bb = mesh.aabb();
    let z_mid = 0.5 * (bb.min.z + bb.max.z);
    let h = sol.report.h;
    let a = p * ri * ri / (ro * ro - ri * ri); // MPa
    let hoop = |r: f64| a * (1.0 + ro * ro / (r * r));

    // Hoop stress in the band r = 13.5..16.5 mm at mid-height.
    let (mut num, mut den, mut n) = (0.0, 0.0, 0);
    for (c, s) in cells(&sol) {
        let r = c.x.hypot(c.y);
        if (c.z - z_mid).abs() <= 1.5 * h && (13.5..=16.5).contains(&r) {
            let (sn, cs) = (c.y / r, c.x / r);
            let sigma_t = s[0] * sn * sn + s[1] * cs * cs - 2.0 * s[3] * sn * cs;
            num += sigma_t / 1e6;
            den += hoop(r);
            n += 1;
        }
    }
    let ratio = num / den;
    eprintln!(
        "[lame] hoop(r=15) {:.4} MPa vs {:.4} ({:+.2}%) from {n} cells",
        ratio * hoop(15.0),
        hoop(15.0),
        pct(ratio, 1.0)
    );
    assert!(n > 50, "only {n} hoop cells");
    let hoop_ratio = ratio;

    // Radial displacement of the outer wall at mid-height (plane stress, open ends).
    let e_mpa = E / 1e6;
    let u_exp = (1.0 - NU) / e_mpa * a * ro + (1.0 + NU) / e_mpa * a * ro * ro / ro;
    let mut u_num = 0.0;
    for (x, y) in [(20.0, 0.0), (-20.0, 0.0), (0.0, 20.0), (0.0, -20.0)] {
        let u = sol.displacement_at(Vec3::new(x, y, z_mid)).expect("outer node");
        u_num += (u[0] * x + u[1] * y) / 20.0 * 1e3 / 4.0; // m -> mm
    }
    eprintln!("[lame] u_r(ro) {u_num:.6e} mm vs {u_exp:.6e} ({:+.2}%)", pct(u_num, u_exp));
    (hoop_ratio, u_num / u_exp)
}

/// Voxel (stair-step) discretisation error of a curved bore is not monotone in h: measured u_r(ro)
/// error is +6.0 % (h=2.5), +8.8 % (1.25), +5.3 % (1.0), +3.3 % (0.8). The 8 % tolerance is asserted
/// at h = 1.0 (10 cells through the wall); the coarser h = 1.25 run is held to 10 % and its
/// +8.3 % hoop / +8.8 % displacement miss of 8 % is documented in contribute/sculta-fem.md.
#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn thick_tube_under_internal_pressure_matches_lame() {
    let (hoop, ur) = lame_ratios(1.0);
    assert!((hoop - 1.0).abs() <= 0.08, "h=1.0 hoop ratio {hoop}");
    assert!((ur - 1.0).abs() <= 0.08, "h=1.0 radial displacement ratio {ur}");
    let (hoop, ur) = lame_ratios(1.25);
    assert!((hoop - 1.0).abs() <= 0.10, "h=1.25 hoop ratio {hoop}");
    assert!((ur - 1.0).abs() <= 0.10, "h=1.25 radial displacement ratio {ur}");
}

#[test]
fn self_weight_cantilever_matches_beam_theory() {
    let (_, sol) = analyze_script(
        "units(\"mm\")\nbeam = box(200, 20, 10)\n",
        None,
        &opts("min_x", vec![Load::parse_gravity("0,0,-9.81").unwrap()], 2.5),
    )
    .unwrap();
    log("self-weight", &sol);
    assert!(sol.report.converged);

    let (rho, g) = (7850.0, 9.81);
    let a = 20e-3 * 10e-3;
    let i = 20e-3 * (10e-3f64).powi(3) / 12.0;
    let q = rho * g * a;
    let l: f64 = 0.2;
    let expected_mm = q * l.powi(4) / (8.0 * E * i) * 1e3;
    let u = sol.displacement_at(Vec3::new(100.0, 0.0, 0.0)).expect("tip node");
    let got_mm = u[2].abs() * 1e3;
    eprintln!("[self-weight] tip |u_z| {got_mm:.6} mm vs {expected_mm:.6} ({:+.2}%)", pct(got_mm, expected_mm));
    assert!((got_mm - expected_mm).abs() <= 0.05 * expected_mm, "tip deflection {got_mm} vs {expected_mm}");

    // Total applied weight (clamped column excluded) is within one cell layer of m*g.
    let w_total = rho * g * a * l;
    let fz = sol.report.force_n[2];
    eprintln!("[self-weight] applied Fz {fz:.4} N vs weight {w_total:.4} N");
    assert!((fz + w_total).abs() < 0.02 * w_total);
}

/// Peak axial stress next to the hole of a plate in tension, as a multiple of the net-section stress.
fn kirsch_kt(voxel: f64) -> (f64, f64) {
    let script = "units(\"mm\")\nplate = box(200, 100, 5) | cut(cyl(5, 10, z0=-5))\n";
    let f = 5000.0; // N -> 10 MPa gross, 11.11 MPa net
    let o = FemOptions {
        fix: "min_x".into(),
        load: "max_x".into(),
        force: [f, 0.0, 0.0],
        voxel: Some(voxel),
        ..FemOptions::default()
    };
    let (mesh, sol) = analyze_script(script, None, &o).expect("analysis succeeds");
    log(&format!("kirsch h={voxel}"), &sol);
    let vol = mesh.signed_volume().abs();
    assert!((vol - (100_000.0 - std::f64::consts::PI * 25.0 * 5.0)).abs() < 100.0, "hole not through: vol {vol}");
    assert!(sol.report.converged);

    let sigma_net = f / (90.0 * 5.0); // MPa
    let sigma_gross = f / (100.0 * 5.0);
    let near_hole = 5.0 + 1.5 * voxel;
    let peak = cells(&sol)
        .into_iter()
        .filter(|(c, _)| c.x.hypot(c.y) < near_hole)
        .map(|(_, s)| s[0] / 1e6)
        .fold(0.0, f64::max);
    let kt_net = peak / sigma_net;
    // Surface-recovered values (linear extrapolation of the cell stress to the hole wall).
    let (mut peak_s, mut peak_vm_s) = (0.0f64, 0.0f64);
    for c in (0..sol.grid.solid.len()).filter(|&c| sol.grid.solid[c]) {
        let p = sol.grid.cell_center(c);
        if p.x.hypot(p.y) < near_hole {
            let e = sol.cell_elem[c] as usize;
            peak_s = peak_s.max(sol.stress_surf[e][0] / 1e6);
            peak_vm_s = peak_vm_s.max(sol.vm_surf[e] / 1e6);
        }
    }
    eprintln!(
        "[kirsch h={voxel}] SURFACE peak sigma_xx {peak_s:.3} MPa, vm {peak_vm_s:.3} MPa: Kt_net={:.3} (vm {:.3}), vs Peterson 2.72 ({:+.1}%)",
        peak_s / sigma_net,
        peak_vm_s / sigma_net,
        pct(peak_s / sigma_net, 2.72)
    );
    eprintln!(
        "[kirsch h={voxel}] peak sigma_xx {peak:.3} MPa; Kt_net={kt_net:.3} (net {sigma_net:.2} MPa), Kt_gross={:.3} (gross {sigma_gross:.2} MPa); Peterson Kt_net(d/W=0.1)=2.72",
        peak / sigma_gross
    );
    (kt_net, peak_vm_s / sigma_net)
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn plate_with_hole_stress_concentration() {
    let coarse = kirsch_kt(1.25);
    let fine = kirsch_kt(1.0);
    for (kt, kt_surf) in [coarse, fine] {
        assert!((2.0..=3.6).contains(&kt), "Kt {kt} outside the plausible range");
        // Surface von Mises with the free-surface (true-normal) correction: Peterson 2.72, measured 2.53 / 2.58.
        assert!((2.4..=3.1).contains(&kt_surf), "surface vm Kt {kt_surf} outside the expected range");
    }
}
