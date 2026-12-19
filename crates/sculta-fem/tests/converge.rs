//! `converge`: h vs 1.5 h comparison with a verdict. Run in release.

#![expect(clippy::unwrap_used, reason = "test helpers")]

use sculta_fem::{analyze_script, ElemKind, FemOptions};

const BEAM: &str = "units(\"mm\")\nbeam = box(200, 20, 10)\n";
const L_BRACKET: &str = "units(\"mm\")\nbracket = box(60, 20, 5, z0=0) | add(box(5, 20, 40, z0=0) | move(-27.5, 0, 0))\n";

fn run(code: &str, fix: &str, load: &str, force: [f64; 3], h: f64, elem: ElemKind) -> sculta_fem::FemReport {
    let o = FemOptions { fix: fix.into(), load: load.into(), force, voxel: Some(h), elem, converge: true, ..FemOptions::default() };
    let (_, sol) = analyze_script(code, None, &o).unwrap();
    eprintln!("{}", sol.report.summary());
    sol.report
}

#[test]
fn smooth_cantilever_is_stable() {
    // 240 x 24 x 12 aligns with both h = 2 and 1.5 h = 3 (cut cells make misaligned sizes legitimately differ; the peak at the clamp is singular)
    let r = run("units(\"mm\")\nbeam = box(240, 24, 12)\n", "min_x", "max_x", [0.0, 0.0, -100.0], 2.0, ElemKind::Voxel);
    let c = r.convergence.expect("convergence report");
    assert_eq!(c.verdict, "stable", "{c:?}");
}

#[test]
fn sharp_inner_corner_is_flagged() {
    let r = run(L_BRACKET, "min_x", "max_x", [0.0, 0.0, -200.0], 1.0, ElemKind::Voxel);
    let c = r.convergence.expect("convergence report");
    assert_ne!(c.verdict, "stable", "{c:?}");
}

#[test]
fn tet10_reports_convergence() {
    let r = run(BEAM, "min_x", "max_x", [0.0, 0.0, -100.0], 2.5, ElemKind::Tet10);
    let c = r.convergence.expect("convergence report");
    assert!(c.umax_change_pct.abs() < 5.0 && c.verdict != "singular?", "{c:?}");
}
