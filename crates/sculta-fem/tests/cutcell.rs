//! Cut cells (finite-cell fill fractions) + surface recovery along the true wall: accuracy of the default voxel
//! path at curved notches and at box sizes that do not align with the grid. Run in release.
//! `SCULTA_FC=off` restores the cell-centre occupancy (compare the numbers in the comments).

use sculta_fem::{analyze_script, FemOptions};

fn pct(got: f64, want: f64) -> f64 {
    100.0 * (got - want) / want
}

/// Peak recovered surface sigma_xx at the hole of a plate in tension, as a multiple of the net-section stress.
fn kirsch_kt(h: f64) -> (f64, f64, f64) {
    let script = "units(\"mm\")\nplate = box(200, 100, 5) | cut(cyl(5, 10, z0=-5))\n";
    let o = FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [5000.0, 0.0, 0.0], voxel: Some(h), ..FemOptions::default() };
    let (_, sol) = analyze_script(script, None, &o).expect("analysis");
    assert!(sol.report.converged);
    let net = 5000.0 / (90.0 * 5.0);
    let mut peak = 0.0f64;
    for c in (0..sol.grid.solid.len()).filter(|&c| sol.grid.solid[c]) {
        let p = sol.grid.cell_center(c);
        if p.x.hypot(p.y) < 5.0 + 1.5 * h {
            peak = peak.max(sol.stress_surf[sol.cell_elem[c] as usize][0] / 1e6);
        }
    }
    // The report's surface peak is the neighbour-confirmed peak; `peak_raw` is the single-cell maximum.
    (peak / net, sol.report.vm_surf_max_mpa / net, sculta_fem::peak_raw_mpa(&sol) / net)
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn kirsch_hole_peak_is_within_a_few_percent() {
    // Peterson Kt_net = 2.72. Cell-centre occupancy gave -1.9 / -1.7 / +2.8 / +16.1 % at these sizes only by the
    // luck of the staircase; the peak was not monotone in h.
    let mut worst_fine = 0.0f64;
    for (h, tol) in [(1.25, 8.0), (1.0, 5.0), (0.8, 3.0), (0.625, 3.0)] {
        let (kt, kt_rep, kt_raw) = kirsch_kt(h);
        let e = pct(kt, 2.72);
        eprintln!(
            "[cutcell kirsch h={h}] Kt_net {kt:.3} ({e:+.1}%); report confirmed-peak vm {kt_rep:.3} ({:+.1}%), peak_raw vm {kt_raw:.3} ({:+.1}%)",
            pct(kt_rep, 2.72),
            pct(kt_raw, 2.72)
        );
        assert!(e.abs() < tol, "h={h}: Kt {kt} ({e:+.1}%)");
        // the headline surface peak (confirmed by a neighbour) must not fall below the raw single-cell peak by more
        // than 1 point: a genuine notch peak is not averaged away
        assert!(pct(kt_rep, 2.72) > pct(kt_raw, 2.72) - 1.0, "h={h}: confirmed {kt_rep} vs raw {kt_raw}");
        assert!(pct(kt_rep, 2.72).abs() < tol, "h={h}: reported peak {kt_rep}");
        if h < 0.9 {
            worst_fine = worst_fine.max(e.abs());
        }
    }
    assert!(worst_fine <= 3.0);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn box_sizes_off_the_grid_keep_volume_and_stiffness() {
    // 200 x 20 x 10 cantilever, tip load 100 N: Bernoulli 0.7619 mm (+ shear 0.76 %).
    // Without cut cells h = 3 gave 0.423 mm (volume +26.6 %) and h = 1.5 gave 0.631 mm (volume +10.8 %).
    for (h, tol) in [(3.0, 18.0), (1.5, 6.0), (2.0, 1.0)] {
        let o = FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [0.0, 0.0, -100.0], voxel: Some(h), ..FemOptions::default() };
        let (_, sol) = analyze_script("units(\"mm\")\nbeam = box(200, 20, 10)\n", None, &o).expect("analysis");
        let r = &sol.report;
        let e = pct(r.umax_mm, 0.7619);
        eprintln!("[cutcell beam h={h}] tip {:.4} mm ({e:+.1}%), volume ratio {:.3}", r.umax_mm, r.voxel_volume_ratio);
        assert!(e.abs() < tol, "h={h}: tip {} ({e:+.1}%)", r.umax_mm);
        assert!((r.voxel_volume_ratio - 1.0).abs() < 0.02, "volume ratio {}", r.voxel_volume_ratio);
    }
}
