//! Analytic validation of the voxel FEM. Run in release:
//! `cargo test -p sculta-fem --release -- --nocapture`

use sculta_core::math::Vec3;
use sculta_fem::{analyze_script, render_stress_png, FemError, FemOptions, FemSolution};
use std::time::Instant;

const BAR: &str = "units(\"mm\")\nbar = box(100, 10, 10)\n";
const BEAM: &str = "units(\"mm\")\nbeam = box(200, 20, 10)\n";

fn opts(fix: &str, load: &str, force: [f64; 3], voxel: Option<f64>) -> FemOptions {
    FemOptions {
        fix: fix.into(),
        load: load.into(),
        force,
        material: "steel".into(),
        voxel,
        ..FemOptions::default()
    }
}

fn pct(measured: f64, expected: f64) -> f64 {
    100.0 * (measured - expected) / expected
}

fn log(name: &str, sol: &FemSolution) {
    let r = &sol.report;
    eprintln!(
        "[{name}] h={} cells={} dofs={} cg_it={} res={:.1e} eq_err={:.1e} solve={:.0}ms",
        r.h, r.cells, r.dofs, r.iterations, r.rel_residual, r.equilibrium_error, r.solve_ms
    );
}

fn assert_equilibrium(sol: &FemSolution, force: [f64; 3]) {
    let r = sol.report.reaction_n;
    let f_norm = (force[0].powi(2) + force[1].powi(2) + force[2].powi(2)).sqrt();
    for c in 0..3 {
        assert!(
            (r[c] + force[c]).abs() <= 1e-4 * f_norm,
            "reaction {r:?} does not balance force {force:?}"
        );
    }
}

#[test]
fn axial_bar_matches_hooke() {
    let force = [1000.0, 0.0, 0.0];
    let (_, sol) = analyze_script(BAR, None, &opts("min_x", "max_x", force, Some(2.5))).unwrap();
    log("bar", &sol);
    assert!(sol.report.converged);

    // u = F L / (E A) = 1000 * 0.1 / (210e9 * 1e-4) = 4.7619e-6 m
    let expected_mm = 1000.0 * 0.1 / (210e9 * 1e-4) * 1e3;
    let u = sol.displacement_at(Vec3::new(50.0, 0.0, 0.0)).expect("tip node");
    let got_mm = u[0] * 1e3;
    eprintln!("[bar] u_x tip {got_mm:.6} mm vs {expected_mm:.6} mm ({:+.3}%)", pct(got_mm, expected_mm));
    assert!(
        (got_mm - expected_mm).abs() <= 0.02 * expected_mm,
        "tip displacement {got_mm} vs {expected_mm}"
    );

    let p50 = sol.report.vm_p50_mpa;
    eprintln!("[bar] median vm {p50:.4} MPa vs 10 ({:+.3}%)", pct(p50, 10.0));
    assert!((p50 - 10.0).abs() <= 0.2, "median von Mises {p50}");

    assert_equilibrium(&sol, force);
}

fn cantilever(voxel: f64) -> (sculta_core::PolyMesh, FemSolution) {
    analyze_script(BEAM, None, &opts("min_x", "max_x", [0.0, 0.0, -100.0], Some(voxel))).expect("analysis succeeds")
}

#[test]
fn cantilever_deflection_and_bending_stress() {
    let (_, sol) = cantilever(2.5);
    log("cantilever h=2.5", &sol);
    assert!(sol.report.converged);

    let e = 210e9;
    let i = 20e-3 * (10e-3f64).powi(3) / 12.0;
    let expected_mm = 100.0 * 0.2f64.powi(3) / (3.0 * e * i) * 1e3;
    assert!((expected_mm - 0.7619).abs() < 1e-3);
    let u = sol.displacement_at(Vec3::new(100.0, 0.0, 0.0)).expect("tip node");
    let got_mm = u[2].abs() * 1e3;
    eprintln!("[cantilever] tip |u_z| {got_mm:.5} mm vs {expected_mm:.5} mm ({:+.2}%)", pct(got_mm, expected_mm));
    assert!(
        (got_mm - expected_mm).abs() <= 0.05 * expected_mm,
        "tip deflection {got_mm} vs {expected_mm}"
    );

    // Mid-span (x = 0, box is centred): M = 100 N * 0.1 m, z = 3.75 mm.
    let expected_mpa = 100.0 * 0.1 * 3.75e-3 / i / 1e6;
    assert!((expected_mpa - 22.5).abs() < 1e-6);
    let s = sol.stress_at(Vec3::new(0.0, 0.0, 3.75)).expect("solid cell");
    let got_mpa = s[0] / 1e6;
    eprintln!("[cantilever] sigma_xx(0,0,3.75) {got_mpa:.4} MPa vs {expected_mpa:.4} ({:+.2}%)", pct(got_mpa, expected_mpa));
    assert!(
        (got_mpa - expected_mpa).abs() <= 0.05 * expected_mpa,
        "bending stress {got_mpa} vs {expected_mpa}"
    );

    // Surface recovery: the top fibre (c = 5 mm) carries M*c/I = 30 MPa.
    let surf_expected = 100.0 * 0.1 * 5e-3 / i / 1e6;
    let c = {
        let (ci, cj, ck) = sol.grid.cell_coords_of(Vec3::new(0.0, 0.0, 3.75));
        sol.grid.cell_index(ci as usize, cj as usize, ck as usize)
    };
    let surf = sol.stress_surf[sol.cell_elem[c] as usize][0] / 1e6;
    eprintln!("[cantilever] surface sigma_xx(0,0,top) {surf:.4} MPa vs {surf_expected:.4} ({:+.2}%)", pct(surf, surf_expected));
    assert!(
        (surf - surf_expected).abs() <= 0.05 * surf_expected,
        "surface bending stress {surf} vs {surf_expected}"
    );

    assert_equilibrium(&sol, [0.0, 0.0, -100.0]);
}

#[test]
fn cantilever_coarse_does_not_shear_lock() {
    // Two cells through the thickness: plain H8 would be ~2-4x too stiff.
    let (_, sol) = cantilever(5.0);
    log("cantilever h=5", &sol);
    let expected_mm = 0.7619;
    let u = sol.displacement_at(Vec3::new(100.0, 0.0, 0.0)).expect("tip node");
    let got_mm = u[2].abs() * 1e3;
    eprintln!("[cantilever h=5] tip |u_z| {got_mm:.5} mm vs {expected_mm} mm ({:+.2}%)", pct(got_mm, expected_mm));
    assert!(
        (got_mm - expected_mm).abs() <= 0.15 * expected_mm,
        "coarse tip deflection {got_mm} vs {expected_mm}"
    );
    assert_equilibrium(&sol, [0.0, 0.0, -100.0]);
}

#[test]
fn error_cases_fail_fast() {
    let t0 = Instant::now();

    // Selector that matches nothing.
    let err = analyze_script(BAR, None, &opts("tag:nope", "max_x", [1000.0, 0.0, 0.0], Some(2.5)))
        .err()
        .expect("must fail");
    assert!(matches!(err, FemError::Model(_)), "unexpected: {err:?}");
    let err = analyze_script(BAR, None, &opts("min_x", "tag:nope", [1000.0, 0.0, 0.0], Some(2.5)))
        .err()
        .expect("must fail");
    assert!(matches!(err, FemError::Model(_)), "unexpected: {err:?}");

    // Two separate boxes in one part, only the left one fixed.
    let two = "units(\"mm\")\nboth = box(10, 10, 10) | add(box(10, 10, 10), at=(30, 0, 0))\n";
    let err = analyze_script(two, None, &opts("min_x", "max_x", [100.0, 0.0, 0.0], Some(2.5)))
        .err()
        .expect("floating body must fail");
    match &err {
        FemError::Model(m) => eprintln!("[floating] {m}"),
        other => panic!("expected Model error, got {other:?}"),
    }

    // Zero force.
    let err = analyze_script(BAR, None, &opts("min_x", "max_x", [0.0, 0.0, 0.0], Some(2.5)))
        .err()
        .expect("zero force must fail");
    assert!(matches!(err, FemError::Input(_)), "unexpected: {err:?}");

    let dt = t0.elapsed().as_secs_f64();
    eprintln!("[errors] all error cases in {dt:.3}s");
    assert!(dt < 10.0, "error paths too slow: {dt}s");
}

#[test]
fn heatmap_png_smoke() {
    let (mesh, sol) = cantilever(2.5);
    let png = render_stress_png(&mesh, &sol, 512, "iso", None).unwrap();
    assert!(png.len() > 1000, "png too small: {}", png.len());
    assert_eq!(&png[..8], &[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]);
    let quad = render_stress_png(&mesh, &sol, 512, "quad", Some(30.0)).unwrap();
    assert!(quad.len() > 1000);
}
