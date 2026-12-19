//! Engineering checks: St.-Venant design value, Tresca, required SF, mesh rule.

#![expect(clippy::unwrap_used, reason = "test helpers")]

use sculta_fem::design::tresca;
use sculta_fem::{analyze_script, ElemKind, FemOptions, FemReport};

const BEAM: &str = "units(\"mm\")\nbeam = box(200, 20, 10)\n";

fn run(code: &str, o: FemOptions) -> FemReport {
    let (_, sol) = analyze_script(code, None, &o).unwrap();
    eprintln!("{}", sol.report.summary());
    sol.report
}

fn beam_opts(h: f64) -> FemOptions {
    FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [0.0, 0.0, -100.0], voxel: Some(h), ..FemOptions::default() }
}

#[test]
fn tresca_closed_form() {
    assert!((tresca(&[100.0, 0.0, 0.0, 0.0, 0.0, 0.0]) - 100.0).abs() < 1e-9);
    assert!((tresca(&[0.0, 0.0, 0.0, 50.0, 0.0, 0.0]) - 100.0).abs() < 1e-9); // pure shear: 2 tau (von Mises 86.6)
    assert!((tresca(&[0.0, 0.0, 0.0, 0.0, 30.0, 0.0]) - 60.0).abs() < 1e-9);
    assert!(tresca(&[70.0, 70.0, 70.0, 0.0, 0.0, 0.0]).abs() < 1e-9); // hydrostatic
    assert!((tresca(&[100.0, -40.0, 0.0, 0.0, 0.0, 0.0]) - 140.0).abs() < 1e-9);
}

#[test]
fn st_venant_design_value_ignores_the_clamp_zone() {
    let r = run(BEAM, beam_opts(2.0));
    let d = r.design.expect("design check");
    // The stress grows linearly toward the clamp (60 MPa at the root); outside the zone sqrt(200) = 14.1 mm of the
    // clamp and load patches the beam value M c / I = 100 N * 185.9 mm / 333.3 mm3 = 55.8 MPa remains.
    assert!(d.vm_design_mpa <= d.vm_all_mpa);
    assert!(d.vm_design_mpa > 50.0 && d.vm_design_mpa < 58.0, "{}", d.vm_design_mpa);
    assert!(d.sf_design > 4.0 && d.verdict == "OK", "{d:?}");
    assert!((d.zone_radius - 200f64.sqrt()).abs() < 1e-9, "zone = sqrt(patch area)");
}

#[test]
fn required_sf_and_tresca_drive_the_verdict() {
    let vm = run(BEAM, beam_opts(2.0)).design.unwrap();
    let tr = run(BEAM, FemOptions { tresca: true, ..beam_opts(2.0) }).design.unwrap();
    assert_eq!(tr.criterion, "tresca");
    assert!(tr.sf_design <= vm.sf_design * 1.0001);
    let strict = run(BEAM, FemOptions { required_sf: 100.0, ..beam_opts(2.0) }).design.unwrap();
    assert!(strict.verdict.contains("SF"), "{strict:?}");
}

#[test]
fn mesh_rule_flags_thin_walls_at_the_peak() {
    let plate = "units(\"mm\")\nplate = box(100, 40, 2)\n";
    let thin = run(plate, FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [0.0, 0.0, -5.0], voxel: Some(1.0), ..FemOptions::default() }).design.unwrap();
    assert!(thin.wall_cells_at_peak.unwrap() < 3.0 && thin.verdict.contains("MESH"), "{thin:?}");
    let ok = run(BEAM, beam_opts(2.0)).design.unwrap();
    assert!(ok.wall_cells_at_peak.unwrap() >= 3.0, "{ok:?}");
}

#[test]
fn singular_convergence_verdict_enters_the_design_verdict() {
    let l = "units(\"mm\")\nbracket = box(60, 20, 5, z0=0) | add(box(5, 20, 40, z0=0) | move(-27.5, 0, 0))\n";
    let o = FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [0.0, 0.0, -200.0], voxel: Some(1.0), converge: true, ..FemOptions::default() };
    let d = run(l, o).design.unwrap();
    assert!(d.verdict.contains("SINGULAR"), "{d:?}");
}

#[test]
fn tet10_has_design_check_with_layers() {
    let o = FemOptions { elem: ElemKind::Tet10, ..beam_opts(2.5) };
    let d = run(BEAM, o).design.unwrap();
    let layers = d.wall_cells_at_peak.expect("layers");
    assert!((layers - 4.0).abs() < 0.6, "10 mm wall / 2.5 = 4 layers, got {layers}"); // 10/2.5
    assert!(d.vm_design_mpa > 20.0 && d.vm_design_mpa <= d.vm_all_mpa);
}
