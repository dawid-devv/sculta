//! First bending frequency / critical speed of the stepped shaft example against an Euler-Bernoulli
//! beam model of the same profile. Run: `cargo test -p sculta-fem --release --test shaft_modal -- --nocapture`.
//!
//! Hand model (assumptions, see contribute/sculta-fem.md §4.7): circular sections taken from the revolve profile
//! (fillets and chamfers included), E = 210 GPa and rho = 7850 kg/m3 (C45), simple (pinned) supports at the
//! bearing-ring centres z = 8.5 and 151.5 mm, free overhangs, Euler-Bernoulli bending with consistent mass,
//! no shear deformation or rotary inertia, no gear mass beyond the shaft's own steel.

use sculta_fem::modal::sym_eig;
use sculta_fem::{analyze_script_full_with_roots, AxisFix, FemOptions};

const SRC: &str = include_str!("../examples/shaft.sculta");

fn profile() -> Vec<(f64, f64)> {
    let a = SRC.find("revolve([").expect("revolve call") + "revolve([".len();
    let b = a + SRC[a..].find("],").expect("end of profile");
    let nums: Vec<f64> = SRC[a..b]
        .split(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .filter(|t| !t.is_empty() && *t != "-" && *t != ".")
        .map(|t| t.parse().expect("numeric token in the profile"))
        .collect();
    nums.chunks(2).map(|c| (c[0], c[1])).collect() // (r, z)
}

/// Radius at height z by linear interpolation of the profile (a vertical step takes the larger radius).
fn radius(p: &[(f64, f64)], z: f64) -> f64 {
    let mut r = 0.0f64;
    for w in p.windows(2) {
        let ((r0, z0), (r1, z1)) = (w[0], w[1]);
        let (lo, hi) = (z0.min(z1), z0.max(z1));
        if z >= lo && z <= hi && hi > lo {
            r = r.max(r0 + (r1 - r0) * (z - z0) / (z1 - z0));
        }
    }
    r
}

/// Lowest pinned-free Euler-Bernoulli frequency (Hz) of the stepped shaft with consistent mass matrices.
fn beam_f1(p: &[(f64, f64)], e: f64, rho: f64) -> f64 {
    let (z_min, z_max, dz) = (0.0f64, 190.0f64, 1.0f64);
    let ne = ((z_max - z_min) / dz) as usize;
    let nd = 2 * (ne + 1);
    let mut k = vec![0.0; nd * nd];
    let mut m = vec![0.0; nd * nd];
    for el in 0..ne {
        let zc = z_min + (el as f64 + 0.5) * dz;
        let r = radius(p, zc) * 1e-3;
        let (ei, rho_a) = (e * std::f64::consts::PI * r.powi(4) / 4.0, rho * std::f64::consts::PI * r * r);
        let l = dz * 1e-3;
        let ke = [
            [12.0, 6.0 * l, -12.0, 6.0 * l],
            [6.0 * l, 4.0 * l * l, -6.0 * l, 2.0 * l * l],
            [-12.0, -6.0 * l, 12.0, -6.0 * l],
            [6.0 * l, 2.0 * l * l, -6.0 * l, 4.0 * l * l],
        ];
        let me = [
            [156.0, 22.0 * l, 54.0, -13.0 * l],
            [22.0 * l, 4.0 * l * l, 13.0 * l, -3.0 * l * l],
            [54.0, 13.0 * l, 156.0, -22.0 * l],
            [-13.0 * l, -3.0 * l * l, -22.0 * l, 4.0 * l * l],
        ];
        for a in 0..4 {
            for b in 0..4 {
                k[(2 * el + a) * nd + 2 * el + b] += ei / l.powi(3) * ke[a][b];
                m[(2 * el + a) * nd + 2 * el + b] += rho_a * l / 420.0 * me[a][b];
            }
        }
    }
    // Pinned at z = 8.5 and 151.5: remove those two deflection DOFs (nodes 8.5/1.0 is mid-element: use the
    // nearest nodes 8 and 9 -> interpolate by pinning the node at 8.5 as the average; simpler: shift the grid).
    let pins = [8usize, 151usize];
    let keep: Vec<usize> = (0..nd).filter(|&d| !(d % 2 == 0 && pins.contains(&(d / 2)))).collect();
    let n = keep.len();
    let sub = |a: &[f64]| -> Vec<f64> {
        let mut s = vec![0.0; n * n];
        for (i, &gi) in keep.iter().enumerate() {
            for (j, &gj) in keep.iter().enumerate() {
                s[i * n + j] = a[gi * nd + gj];
            }
        }
        s
    };
    let (ks, ms) = (sub(&k), sub(&m));
    // Standard form: L^-1 K L^-T with M = L L^T.
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = ms[i * n + j];
            for q in 0..j {
                s -= l[i * n + q] * l[j * n + q];
            }
            l[i * n + j] = if i == j { s.sqrt() } else { s / l[j * n + j] };
        }
    }
    let solve_l = |b: &[f64]| -> Vec<f64> {
        let mut x = vec![0.0; n];
        for i in 0..n {
            let mut s = b[i];
            for q in 0..i {
                s -= l[i * n + q] * x[q];
            }
            x[i] = s / l[i * n + i];
        }
        x
    };
    // A = L^-1 K L^-T: columns of K L^-T, then L^-1.
    let mut a = vec![0.0; n * n];
    let mut tmp = vec![0.0; n * n]; // tmp = L^-1 K
    for j in 0..n {
        let col: Vec<f64> = (0..n).map(|i| ks[i * n + j]).collect();
        let x = solve_l(&col);
        for i in 0..n {
            tmp[i * n + j] = x[i];
        }
    }
    for i in 0..n {
        let row: Vec<f64> = (0..n).map(|j| tmp[i * n + j]).collect();
        let x = solve_l(&row); // (L^-1 tmp^T) = (tmp L^-T)^T
        for j in 0..n {
            a[j * n + i] = x[j];
        }
    }
    for i in 0..n {
        for j in 0..i {
            let s = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = s;
            a[j * n + i] = s;
        }
    }
    let (vals, _) = sym_eig(&a, n);
    vals[0].sqrt() / (2.0 * std::f64::consts::PI)
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn shaft_first_bending_mode_matches_beam_model() {
    let p = profile();
    let f_beam = beam_f1(&p, 210e9, 7850.0);
    let opts = FemOptions {
        fix: String::new(),
        fix_axes: vec![
            AxisFix::parse("r>11&z>7&z<10:r").unwrap(),
            AxisFix::parse("r>11&z>150&z<153:r").unwrap(),
            AxisFix::parse("r<3&z<1:z").unwrap(),
        ],
        material: "c45".into(),
        voxel: Some(1.0),
        modes: 4,
        ..FemOptions::default()
    };
    let t = std::time::Instant::now();
    let (_, a) = analyze_script_full_with_roots(SRC, None, &opts, &[]).unwrap();
    let ms = t.elapsed().as_secs_f64() * 1e3;
    let r = a.modal.unwrap().report;
    eprintln!("{}\n[shaft modal] {ms:.0} ms; beam-model f1 = {f_beam:.1} Hz", r.summary());
    assert!(r.converged);
    let el: Vec<&sculta_fem::modal::ModeInfo> = r.modes.iter().filter(|m| !m.rigid).collect();
    assert_eq!(r.modes.iter().filter(|m| m.rigid).count(), 1, "rotation about Z is free");
    let f1 = el[0].freq_hz;
    let err = 100.0 * (f1 - f_beam) / f_beam;
    eprintln!("[shaft modal] FEM f1 = {f1:.1} Hz (x/y pair {:.1}/{:.1}), beam {f_beam:.1} Hz ({err:+.1} %), n_crit = 60 f1 = {:.0} rpm", el[0].freq_hz, el[1].freq_hz, 60.0 * f1);
    assert!(err.abs() < 5.0, "FEM {f1} vs beam {f_beam} ({err:+.1} %)");
    // The shaft is axisymmetric: the first two bending modes (x and y) are a degenerate pair.
    assert!((el[0].freq_hz - el[1].freq_hz).abs() / f1 < 0.01);
    assert_eq!(el[0].kind, "bending");
}

/// Regression: `--modes 2 --voxel 2` on the shaft used to stop at 500 iterations (26 s, residual 1) because the
/// free rotation about Z (an exact zero eigenvalue) never met the relative residual target and was not recognised
/// as rigid. It must converge, report the rigid rotation and finish in reasonable time.
#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn shaft_modes_two_coarse_converges_and_reports_rigid_rotation() {
    let opts = FemOptions {
        fix: String::new(),
        fix_axes: vec![
            AxisFix::parse("r>11&z>7&z<10:r").unwrap(),
            AxisFix::parse("r>11&z>150&z<153:r").unwrap(),
            AxisFix::parse("r<3&z<1:z").unwrap(),
        ],
        material: "c45".into(),
        voxel: Some(2.0),
        modes: 2,
        ..FemOptions::default()
    };
    let t = std::time::Instant::now();
    let (_, a) = analyze_script_full_with_roots(SRC, None, &opts, &[]).unwrap();
    let secs = t.elapsed().as_secs_f64();
    let r = a.modal.unwrap().report;
    eprintln!("[shaft modal h=2] {secs:.1} s, {} it, residual {:.1e}", r.iterations, r.residual);
    assert!(r.converged, "residual {:.1e} after {} it", r.residual, r.iterations);
    assert!(r.iterations < 400, "{} iterations", r.iterations);
    assert!(secs < 40.0, "{secs:.0} s");
    assert_eq!(r.modes.iter().filter(|m| m.rigid).count(), 1, "the free rotation about Z is listed as rigid");
    let el: Vec<_> = r.modes.iter().filter(|m| !m.rigid).collect();
    assert_eq!(el.len(), 2);
    assert!((el[0].freq_hz - 3488.0).abs() / 3488.0 < 0.02, "{}", el[0].freq_hz);
}
