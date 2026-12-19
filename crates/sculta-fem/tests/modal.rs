//! Modal analysis validation: cantilever beam frequencies against Euler-Bernoulli / Saint-Venant, free-free
//! rigid-body modes, radial-only supports. Run in release: `cargo test -p sculta-fem --release --test modal`.

use sculta_fem::{analyze_script_full_with_roots, FemOptions};

const E: f64 = 210e9;
const RHO: f64 = 7850.0;

fn cantilever(voxel: f64, modes: usize) -> sculta_fem::ModalSolution {
    let opts = FemOptions { fix: "min_x".into(), voxel: Some(voxel), modes, ..FemOptions::default() };
    let (_, a) = analyze_script_full_with_roots("units(\"mm\")\nbeam = box(200, 20, 10)\n", None, &opts, &[]).expect("analysis succeeds");
    assert!(a.cases.is_empty());
    a.modal.expect("modal result")
}

fn pct(measured: f64, expected: f64) -> f64 {
    100.0 * (measured - expected) / expected
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn cantilever_frequencies_match_beam_theory() {
    let m = cantilever(1.0, 6);
    let r = &m.report;
    eprintln!("{}", r.summary());
    assert!(r.converged, "eigensolver did not converge");
    let (l, b, h) = (0.2f64, 0.02f64, 0.01f64);
    let beam = |inertia: f64, lam: f64| lam * lam / (2.0 * std::f64::consts::PI) * (E * inertia / (RHO * b * h * l.powi(4))).sqrt();
    let f_z1 = beam(b * h.powi(3) / 12.0, 1.8751041);
    let f_y1 = beam(h * b.powi(3) / 12.0, 1.8751041);
    let f_z2 = beam(b * h.powi(3) / 12.0, 4.6940911);
    // Saint-Venant torsion of the 20 x 10 rectangle: J = beta b h^3 (beta = 0.2287 for b/h = 2).
    let j = 0.2287 * b * h.powi(3);
    let ip = (b * h.powi(3) + h * b.powi(3)) / 12.0; // polar second moment of area
    let g = E / (2.0 * 1.3);
    let f_t = (g * j / (RHO * ip)).sqrt() / (4.0 * l);
    let f: Vec<f64> = r.modes.iter().map(|m| m.freq_hz).collect();
    eprintln!("[modal] FEM {f:?}\n[modal] beam theory z1={f_z1:.1} y1={f_y1:.1} z2={f_z2:.1} torsion1={f_t:.1}");
    assert!(pct(f[0], f_z1).abs() < 3.0, "bending about the thin axis: {} vs {f_z1}", f[0]);
    assert!(pct(f[1], f_y1).abs() < 3.0, "bending about the wide axis: {} vs {f_y1}", f[1]);
    assert_eq!(r.modes[0].dir, 'z');
    assert_eq!(r.modes[1].dir, 'y');
    assert_eq!(r.modes[0].kind, "bending");
    // The effective mass of the first cantilever mode is ~61 % of the total, in its own direction only.
    assert!((r.modes[0].eff_mass[2] - 0.613).abs() < 0.04, "{:?}", r.modes[0].eff_mass);
    assert!(r.modes[0].eff_mass[0] < 0.01 && r.modes[0].eff_mass[1] < 0.01);
    let z2 = f.iter().find(|&&x| (x / f_z2 - 1.0).abs() < 0.06);
    assert!(z2.is_some(), "second bending mode near {f_z2} not found in {f:?}");
    let tors = r.modes.iter().find(|m| m.kind.starts_with("twist about X")).expect("a torsion mode");
    assert!(pct(tors.freq_hz, f_t).abs() < 8.0, "torsion {} vs {f_t}", tors.freq_hz);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn free_free_beam_reports_six_rigid_modes() {
    // No supports at all: 6 rigid-body modes (f ~ 0) are reported, then the free-free bending modes.
    let opts = FemOptions { fix: String::new(), voxel: Some(2.0), modes: 3, ..FemOptions::default() };
    let (_, a) = analyze_script_full_with_roots("units(\"mm\")\nbeam = box(200, 20, 10)\n", None, &opts, &[]).unwrap();
    let r = a.modal.unwrap().report;
    eprintln!("{}", r.summary());
    assert!(r.converged);
    assert_eq!(r.modes.iter().filter(|m| m.rigid).count(), 6, "{:?}", r.modes.iter().map(|m| m.freq_hz).collect::<Vec<_>>());
    let elastic: Vec<f64> = r.modes.iter().filter(|m| !m.rigid).map(|m| m.freq_hz).collect();
    assert_eq!(elastic.len(), 3);
    // Free-free first bending mode: beta L = 4.7300 (about the thin axis).
    let (l, b, h) = (0.2f64, 0.02f64, 0.01f64);
    let f1 = 4.7300407f64.powi(2) / (2.0 * std::f64::consts::PI) * (E * b * h.powi(3) / 12.0 / (RHO * b * h * l.powi(4))).sqrt();
    assert!(pct(elastic[0], f1).abs() < 4.0, "free-free bending {} vs {f1}", elastic[0]);
    assert!(a.cases.is_empty());
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn radial_only_supports_leave_one_rigid_rotation() {
    let code = "units(\"mm\")\nbar = revolve([(0,0), (2,0), (10,0), (10,4), (10,10), (10,24), (10,36), (10,40), (10,46), (10,50), (2,50), (0,50)], segs=32)\n";
    let opts = FemOptions {
        fix: String::new(),
        fix_axes: vec![sculta_fem::AxisFix::parse("r>9&z>3&z<11:r").unwrap(), sculta_fem::AxisFix::parse("r<2.5&z<1:z").unwrap()],
        voxel: Some(1.5),
        modes: 3,
        ..FemOptions::default()
    };
    let (_, a) = analyze_script_full_with_roots(code, None, &opts, &[]).unwrap();
    let r = a.modal.unwrap().report;
    eprintln!("{}", r.summary());
    assert!(r.converged);
    assert_eq!(r.modes.iter().filter(|m| m.rigid).count(), 1);
    assert_eq!(r.modes.iter().filter(|m| !m.rigid).count(), 3);
    assert!(r.modes.iter().filter(|m| !m.rigid).all(|m| m.freq_hz > 100.0));
}
