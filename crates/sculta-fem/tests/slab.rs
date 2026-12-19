//! Cut cells of walls that are not a whole number of cells thick. Scaling the full cell by its fill fraction keeps
//! the volume but moves the material of a partly filled boundary cell outwards, which stiffened a 5 mm plate at
//! h = 2 mm (2.5 cells) by 31 % (-24 % deflection, stress up to -24 %, unsafe). The slab cut cell
//! (`HexElement::slab`) integrates only the filled part. `SCULTA_SLAB=off` restores the old cut cells for
//! comparison (numbers in the comments). Run in release.

use sculta_fem::element::HexElement;
use sculta_fem::{analyze_script, FemOptions};

fn pct(got: f64, want: f64) -> f64 {
    100.0 * (got - want) / want
}

/// Strain energy u·K·u of a uniform strain field `eps` (Voigt, engineering shear) on the unit cube nodes.
fn energy(k: &[f64], eps: [f64; 6]) -> f64 {
    let nodes = [
        [-0.5, -0.5, -0.5],
        [0.5, -0.5, -0.5],
        [0.5, 0.5, -0.5],
        [-0.5, 0.5, -0.5],
        [-0.5, -0.5, 0.5],
        [0.5, -0.5, 0.5],
        [0.5, 0.5, 0.5],
        [-0.5, 0.5, 0.5],
    ];
    let [xx, yy, zz, xy, yz, zx] = eps;
    let mut u = [0.0f64; 24];
    for (n, p) in nodes.iter().enumerate() {
        u[3 * n] = xx * p[0] + 0.5 * xy * p[1] + 0.5 * zx * p[2];
        u[3 * n + 1] = 0.5 * xy * p[0] + yy * p[1] + 0.5 * yz * p[2];
        u[3 * n + 2] = 0.5 * zx * p[0] + 0.5 * yz * p[1] + zz * p[2];
    }
    (0..24).map(|i| u[i] * (0..24).map(|j| k[i * 24 + j] * u[j]).sum::<f64>()).sum()
}

#[test]
fn slab_element_passes_the_patch_test_and_matches_the_full_cell() {
    let full = HexElement::new(0.3).expect("element");
    for axis in 0..3 {
        for high in [false, true] {
            let one = HexElement::slab(0.3, axis, high, 1.0).expect("slab");
            for (a, b) in full.k.iter().zip(&one.k) {
                assert!((a - b).abs() < 1e-12, "slab with fill 1 differs from the full cell");
            }
        }
    }
    // Constant strain: a slab's energy is exactly its fill times the full cell's (Taylor-corrected bubbles).
    let strains = [
        [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.2, -0.3, 0.5, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.4, -0.2, 0.3],
        [0.1, 0.2, -0.1, 0.3, 0.1, -0.2],
    ];
    for axis in 0..3 {
        for high in [false, true] {
            for f in [0.1, 0.4, 0.75] {
                let el = HexElement::slab(0.3, axis, high, f).expect("slab");
                for eps in strains {
                    let (es, ef) = (energy(&el.k, eps), energy(&full.k, eps));
                    assert!((es - f * ef).abs() < 1e-9 * ef.abs().max(1e-12), "axis {axis} high {high} f {f}: {es} vs {}", f * ef);
                }
            }
        }
    }
}

fn plate(h: f64) -> (f64, f64) {
    let script = "units(\"mm\")\nb = box(200, 20, 5, at=(100, 0, 0))\n";
    let o = FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [0.0, 0.0, -100.0], voxel: Some(h), ..FemOptions::default() };
    let (_, sol) = analyze_script(script, None, &o).expect("analysis");
    assert!(sol.report.converged);
    (sol.report.umax_mm, sol.report.design.as_ref().expect("design").vm_design_mpa)
}

#[test]
#[cfg_attr(debug_assertions, ignore = "several solves; run with --release")]
fn thin_plate_off_grid_keeps_its_bending_stiffness() {
    // Reference: 4 cells through the 5 mm wall (aligned): 6.049 mm, 228.9 MPa outside the clamp zone.
    let (u_ref, s_ref) = plate(1.25);
    // Old cut cells: h = 2.0 -> 4.610 mm / 174.0 MPa (-24 %), h = 1.5 -> 5.352 mm (-12 %).
    for h in [2.0, 1.7, 1.5] {
        let (u, s) = plate(h);
        let (eu, es) = (pct(u, u_ref), pct(s, s_ref));
        eprintln!("[slab plate h={h}] u_max {u:.4} mm ({eu:+.2}%), design vm {s:.1} MPa ({es:+.2}%)");
        assert!(eu.abs() < 3.0, "h={h}: deflection {u} vs {u_ref} ({eu:+.1}%)");
        assert!(es.abs() < 3.0, "h={h}: design stress {s} vs {s_ref} ({es:+.1}%)");
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "several solves; run with --release")]
fn angle_bracket_deflection_no_longer_depends_on_grid_alignment() {
    // 6 mm walls, aluminium, 800 N at the bore. TET10 h = 1.5: 0.5959 mm; voxel h = 0.5: 0.5940 mm.
    // Old cut cells: h = 3 / 2.5 / 1.5 -> 0.4296 / 0.4387 / 0.4910 mm (-28 / -26 / -17 %); --converge jumped 36 %.
    let script = "units(\"mm\")\nhalter = box(60, 40, 6, z0=0)\n  | add(box(6, 40, 50, at=(-27, 0, 25)))\n  | cut(cyl(4, 20, at=(15, 0, 3)))\n";
    let u_ref = 0.595;
    // At least 3 cells through the walls (mesh rule): within 3 %; below it (2-2.4 cells) within 10 %.
    // h = 2.4: a corner node of the bore's cut cell hangs on a small box; when the force went to the voxel-face
    // corners it took a full share and moved 1.125 mm (+89 %, 1319 MPa). The force now follows the CAD surface.
    for (h, tol) in [(2.0, 3.0), (1.75, 3.0), (1.5, 3.0), (1.25, 3.0), (3.0, 10.0), (2.5, 10.0), (2.4, 10.0)] {
        let o = FemOptions {
            fix: "min_x".into(),
            load: "near(15,0,3,5.5)".into(),
            force: [0.0, 0.0, -800.0],
            material: "aluminium".into(),
            voxel: Some(h),
            ..FemOptions::default()
        };
        let (_, sol) = analyze_script(script, None, &o).expect("analysis");
        let e = pct(sol.report.umax_mm, u_ref);
        eprintln!("[slab bracket h={h}] u_max {:.4} mm ({e:+.2}%), surf p99 {:.1} MPa", sol.report.umax_mm, sol.report.vm_surf_p99_mpa);
        assert!(e.abs() < tol, "h={h}: u_max {} ({e:+.1}%)", sol.report.umax_mm);
        // Nominal bending stress at the wall root is about 110 MPa: no spurious peaks from the slab cells.
        assert!(sol.report.vm_surf_p99_mpa < 130.0, "h={h}: surface p99 {}", sol.report.vm_surf_p99_mpa);
    }
}

const BRACKET: &str = "units(\"mm\")\nhalter = box(60, 40, 6, z0=0)\n  | add(box(6, 40, 50, at=(-27, 0, 25)))\n  | cut(cyl(4, 20, at=(15, 0, 3)))\n";

fn bracket_opts(voxel: Option<f64>) -> FemOptions {
    FemOptions {
        fix: "min_x".into(),
        load: "near(15,0,3,5.5)".into(),
        force: [0.0, 0.0, -800.0],
        material: "aluminium".into(),
        voxel,
        ..FemOptions::default()
    }
}

#[test]
fn walls_under_two_and_a_half_cells_are_flagged_with_the_voxel_to_use() {
    // 6 mm walls: h = 2.5 is 2.4 cells (bracket -9 %), h = 2.3 is 2.6 cells (within 2 %).
    let (_, sol) = analyze_script(BRACKET, None, &bracket_opts(Some(2.5))).expect("analysis");
    let w = sol.report.warnings.iter().find(|w| w.starts_with("thin walls:")).expect("thin-wall warning");
    eprintln!("[slab warn] {w}");
    assert!(w.contains("~6.000 thick") && w.contains("2.4 cells"), "{w}");
    assert!(w.contains("Recommended voxel 2.000") && w.contains("max_cells"), "{w}");
    let (_, sol) = analyze_script(BRACKET, None, &bracket_opts(Some(2.3))).expect("analysis");
    assert!(!sol.report.warnings.iter().any(|w| w.starts_with("thin walls:")), "{:?}", sol.report.warnings);
}

#[test]
fn converge_says_when_the_coarse_grid_does_not_resolve_the_walls() {
    // Automatic h = 2 (3 cells), coarse h = 3 (2 cells): the u_max change is partly wall resolution.
    let o = FemOptions { converge: true, ..bracket_opts(None) };
    let (_, sol) = analyze_script(BRACKET, None, &o).expect("analysis");
    assert!(
        sol.report.warnings.iter().any(|w| w.starts_with("converge:") && w.contains("wall resolution")),
        "{:?}",
        sol.report.warnings
    );
}

#[test]
fn end_force_on_a_cut_face_loads_the_cells_by_their_material() {
    // Plate with a hole in tension, 20 kN on the end face x = 100 that the grid cuts. Reference h = 0.6: 0.0562 mm.
    // Voxel-face corners loaded the outer corner node of the end face's edge cells like a surface node:
    // h = 2.35 read 0.0971 mm (+73 %), 642 MPa; h = 2.2 +40 %.
    let script = "units(\"mm\")\np = box(100, 40, 5, at=(50,0,2.5)) | cut(cyl(8, 20, at=(50,0,2.5)))\n";
    for h in [2.35, 2.2, 2.05, 1.9] {
        let o = FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [20000.0, 0.0, 0.0], voxel: Some(h), ..FemOptions::default() };
        let (_, sol) = analyze_script(script, None, &o).expect("analysis");
        let e = pct(sol.report.umax_mm, 0.0562);
        eprintln!("[slab tension h={h}] u_max {:.4} mm ({e:+.1}%)", sol.report.umax_mm);
        assert!(e.abs() < 5.0, "h={h}: u_max {} ({e:+.1}%)", sol.report.umax_mm);
    }
}
