//! Gate tests of the tet10 element form (body-fitted quadratic tetrahedra). Run in release:
//! `cargo test -p sculta-fem --release --test tet -- --nocapture`. Large models are skipped in debug builds.

use sculta_core::math::Vec3;
use sculta_fem::{analyze_script, ElemKind, FemOptions, FemSolution, Load};

const BEAM: &str = "units(\"mm\")\nbeam = box(200, 20, 10)\n";

fn pct(measured: f64, expected: f64) -> f64 {
    100.0 * (measured - expected) / expected
}

fn log(name: &str, sol: &FemSolution) {
    let r = &sol.report;
    eprintln!(
        "[{name}] {} h={} elems={} nodes={} dofs={} cg_it={} res={:.1e} eq_err={:.1e} solve={:.0}ms",
        r.elem, r.h, r.cells, r.nodes, r.dofs, r.iterations, r.rel_residual, r.equilibrium_error, r.solve_ms
    );
}

fn tet_opts(fix: &str, load: &str, force: [f64; 3], h: f64) -> FemOptions {
    FemOptions { fix: fix.into(), load: load.into(), force, voxel: Some(h), elem: ElemKind::Tet10, ..FemOptions::default() }
}

#[test]
fn cantilever_tet10() {
    let (_, sol) = analyze_script(BEAM, None, &tet_opts("min_x", "max_x", [0.0, 0.0, -100.0], 2.5)).unwrap();
    log("cantilever tet10", &sol);
    let e = 210e9;
    let i = 20e-3 * (10e-3f64).powi(3) / 12.0;
    let expected_mm = 100.0 * 0.2f64.powi(3) / (3.0 * e * i) * 1e3;
    let u = sol.displacement_at(Vec3::new(100.0, 0.0, 0.0)).expect("tip node");
    let got_mm = u[2].abs() * 1e3;
    eprintln!("[cantilever tet10] tip |u_z| {got_mm:.5} mm vs {expected_mm:.5} ({:+.2}%)", pct(got_mm, expected_mm));
    let top = sol.stress_at(Vec3::new(0.0, 0.0, 5.0)).expect("top node");
    eprintln!("[cantilever tet10] sigma_xx top fibre {:.3} MPa vs 30 ({:+.2}%)", top[0] / 1e6, pct(top[0] / 1e6, 30.0));
    eprintln!("{}", sol.report.summary());
    assert!(sol.report.converged && sol.report.equilibrium_error < 1e-6);
    assert!((got_mm - expected_mm).abs() <= 0.02 * expected_mm, "tip deflection {got_mm} vs {expected_mm}");
    assert!((top[0] / 1e6 - 30.0).abs() <= 0.6, "top-fibre stress {}", top[0] / 1e6);
}

fn node_pos_disp(sol: &FemSolution) -> impl Iterator<Item = (Vec3, [f64; 3], [f64; 6], bool)> + '_ {
    let t = sol.tet.as_ref().expect("tet solution");
    (0..t.mesh.nodes.len()).map(move |n| {
        (t.mesh.nodes[n], [sol.disp[3 * n], sol.disp[3 * n + 1], sol.disp[3 * n + 2]], t.node_stress[n], t.on_boundary[n])
    })
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn torsion_tet10() {
    let tq = 10.0;
    let o = FemOptions {
        fix: "bottom".into(),
        loads: vec![Load::parse_torque("top:0,0,10").unwrap()],
        voxel: Some(2.5),
        elem: ElemKind::Tet10,
        ..FemOptions::default()
    };
    let (mesh, sol) = analyze_script("units(\"mm\")\nshaft = cyl(10, 100, segs=64)\n", None, &o).unwrap();
    log("torsion tet10", &sol);
    let l = &sol.report.loads[0];
    eprintln!("[torsion tet10] applied M={:?} N*m F={:?}", l.moment_nm, l.force_n);
    assert!((l.moment_nm[2] - tq).abs() < 1e-3 * tq);
    let bb = mesh.aabb();
    let (z_top, z_mid) = (bb.max.z, 0.5 * (bb.min.z + bb.max.z));
    let len_m = (bb.max.z - bb.min.z) * 1e-3;
    let g = 210e9 / (2.0 * 1.3);
    let j = std::f64::consts::PI * (10e-3f64).powi(4) / 2.0;
    let phi_exp = tq * len_m / (g * j);
    let (mut phi, mut n) = (0.0, 0);
    for (p, u, _, _) in node_pos_disp(&sol) {
        let r = p.x.hypot(p.y);
        if (p.z - z_top).abs() < 1e-6 && r > 2.0 {
            phi += (u[0] * -p.y + u[1] * p.x) / r / (r * 1e-3);
            n += 1;
        }
    }
    phi /= n as f64;
    eprintln!("[torsion tet10] twist {phi:.6e} vs {phi_exp:.6e} ({:+.2}%) from {n} nodes", pct(phi, phi_exp));
    // Surface shear at mid-height: tau = T r / J at r = 10.
    let tau_exp = tq * 10e-3 / j / 1e6;
    let (mut tau, mut m) = (0.0, 0);
    for (p, _, s, b) in node_pos_disp(&sol) {
        if b && (p.z - z_mid).abs() < 8.0 && p.x.hypot(p.y) > 9.9 {
            tau += s[4].hypot(s[5]) / 1e6;
            m += 1;
        }
    }
    tau /= m as f64;
    eprintln!("[torsion tet10] surface tau {tau:.4} MPa vs {tau_exp:.4} ({:+.2}%) from {m} nodes", pct(tau, tau_exp));
    assert!((phi - phi_exp).abs() <= 0.02 * phi_exp, "twist {phi} vs {phi_exp}");
    assert!((tau - tau_exp).abs() <= 0.02 * tau_exp, "tau {tau} vs {tau_exp}");
}

#[test]
fn self_weight_tet10() {
    let o = FemOptions {
        fix: "min_x".into(),
        loads: vec![Load::parse_gravity("0,0,-9.81").unwrap()],
        voxel: Some(2.5),
        elem: ElemKind::Tet10,
        ..FemOptions::default()
    };
    let (_, sol) = analyze_script(BEAM, None, &o).unwrap();
    log("self-weight tet10", &sol);
    let (rho, g, e) = (7850.0, 9.81, 210e9);
    let a = 20e-3 * 10e-3;
    let i = 20e-3 * (10e-3f64).powi(3) / 12.0;
    let l: f64 = 0.2;
    let expected_mm = rho * g * a * l.powi(4) / (8.0 * e * i) * 1e3;
    let u = sol.displacement_at(Vec3::new(100.0, 0.0, 0.0)).expect("tip node");
    let got_mm = u[2].abs() * 1e3;
    eprintln!("[self-weight tet10] tip {got_mm:.6} mm vs {expected_mm:.6} ({:+.2}%)", pct(got_mm, expected_mm));
    let w = rho * g * a * l;
    eprintln!("[self-weight tet10] Fz {:.4} vs weight {w:.4}", sol.report.force_n[2]);
    assert!((got_mm - expected_mm).abs() <= 0.02 * expected_mm);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn lame_tet10() {
    // One quarter of the tube (symmetry planes x = 0 and y = 0), clamped at the bottom, bore pressure.
    let script = "units(\"mm\")\ntube = pipe(20, 10, 60, segs=96) | cut(box(30, 60, 80) | move(-15, 0, 0)) | cut(box(60, 30, 80) | move(0, -15, 0))\n";
    let (p, ri, ro, e, nu) = (10.0e6, 10e-3, 20e-3, 210e9, 0.3);
    let hoop_ri = p * (ro * ro + ri * ri) / (ro * ro - ri * ri) / 1e6;
    let ur = |r: f64| ((1.0 - nu) / e * p * ri * ri / (ro * ro - ri * ri) * r + (1.0 + nu) / e * p * ri * ri * ro * ro / ((ro * ro - ri * ri) * r)) * 1e3;
    let (ur_ro, ur_ri) = (ur(ro), ur(ri));
    for h in [2.5, 2.0] {
        let o = FemOptions {
            fix: String::new(),
            fix_axes: vec![
                sculta_fem::AxisFix::parse("x<0.01:x").unwrap(),
                sculta_fem::AxisFix::parse("y<0.01:y").unwrap(),
                sculta_fem::AxisFix::parse("z<-29.99:z").unwrap(),
            ],
            loads: vec![Load::parse_pressure("r<15:10").unwrap()],
            voxel: Some(h),
            elem: ElemKind::Tet10,
            ..FemOptions::default()
        };
        let (mesh, sol) = analyze_script(script, None, &o).unwrap();
        log(&format!("lame tet10 h={h}"), &sol);
        for w in &sol.report.warnings {
            eprintln!("[lame tet10 h={h}] warn: {w}");
        }
        eprintln!("[lame tet10 h={h}] pressure resultant {:?} N (exact 6000, 6000)", sol.report.loads[0].force_n);
        let bb = mesh.aabb();
        eprintln!("[lame tet10] bbox {:?} .. {:?} vol ratio {:.4}", bb.min, bb.max, sol.report.voxel_volume_ratio);
        for (zlo, zhi) in [(-25.0, -15.0), (-15.0, 0.0), (0.0, 15.0), (15.0, 30.0)] {
            let (mut hoop, mut n, mut u_o, mut no, mut u_i, mut ni) = (0.0, 0, 0.0, 0, 0.0, 0);
            for (q, u, s, b) in node_pos_disp(&sol) {
                if q.z < zlo || q.z > zhi {
                    continue;
                }
                let r = q.x.hypot(q.y);
                let (c, sn) = (q.x / r, q.y / r);
                if b && (r - 10.0).abs() < 0.05 {
                    hoop += (sn * sn * s[0] - 2.0 * c * sn * s[3] + c * c * s[1]) / 1e6;
                    n += 1;
                    u_i += (u[0] * c + u[1] * sn) * 1e3;
                    ni += 1;
                }
                if b && (r - 20.0).abs() < 0.05 {
                    u_o += (u[0] * c + u[1] * sn) * 1e3;
                    no += 1;
                }
            }
            let (dh, di, d_o) = (pct(hoop / n as f64, hoop_ri), pct(u_i / ni as f64, ur_ri), pct(u_o / no as f64, ur_ro));
            eprintln!("[lame tet10 h={h}] z {zlo:.0}..{zhi:.0}: hoop(ri) {:.4} vs {hoop_ri:.4} ({dh:+.2}%) n={n} | u_r(ri) {di:+.2}% | u_r(ro) {d_o:+.2}%", hoop / n as f64);
            // The bands near the clamp (-25..-15, z-symmetry plane) and the free rim (15..30) are disturbed by the
            // rounded rim edges of the stuffed mesh; the middle bands are the Lame gate.
            if zlo == -15.0 || zlo == 0.0 {
                assert!(dh.abs() < 2.0 && di.abs() < 2.0 && d_o.abs() < 2.0, "Lame h={h} band {zlo}: hoop {dh:+.2}% u_ri {di:+.2}% u_ro {d_o:+.2}%");
            }
        }
    }
}

/// Plate with a hole under tension, one eighth with three symmetry planes.
#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn kirsch_tet10() {
    let script = "units(\"mm\")\nplate = box(100, 50, 2.5) | move(50, 25, 1.25) | cut(cyl(5, 10, z0=-5, segs=96))\n";
    let sigma_net = 5000.0 / (90.0 * 5.0);
    for h in [2.5, 1.25] {
        let o = FemOptions {
            fix: String::new(),
            fix_axes: vec![
                sculta_fem::AxisFix::parse("x<0.01:x").unwrap(),
                sculta_fem::AxisFix::parse("y<0.01:y").unwrap(),
                sculta_fem::AxisFix::parse("z<0.01:z").unwrap(),
            ],
            load: "x>99.99".into(),
            force: [1250.0, 0.0, 0.0],
            voxel: Some(h),
            elem: ElemKind::Tet10,
            ..FemOptions::default()
        };
        let (_, sol) = analyze_script(script, None, &o).unwrap();
        log(&format!("kirsch tet10 h={h}"), &sol);
        let mut peak = 0.0f64;
        let mut peak_sxx = 0.0f64;
        for (q, _, s, b) in node_pos_disp(&sol) {
            if b && q.x.hypot(q.y) < 5.0 + 0.5 * h {
                let vm = sculta_fem::element::von_mises(&s) / 1e6;
                peak = peak.max(vm);
                peak_sxx = peak_sxx.max(s[0] / 1e6);
            }
        }
        eprintln!("[kirsch tet10 h={h}] surface vm Kt_net {:.3} (sxx {:.3}) vs 2.72 ({:+.1}%)", peak / sigma_net, peak_sxx / sigma_net, pct(peak / sigma_net, 2.72));
        if h < 2.0 {
            assert!((peak / sigma_net - 2.72).abs() <= 0.03 * 2.72, "Kirsch Kt {}", peak / sigma_net);
        } else {
            // Coarse (2 elements through the half thickness, 4 per hole radius): ~4 % low, documented, not a gate.
            assert!((peak / sigma_net - 2.72).abs() <= 0.08 * 2.72, "coarse Kirsch Kt {}", peak / sigma_net);
        }
    }
}


/// Modal analysis stays voxel-only: tet10 must say so instead of silently ignoring `modes`.
#[test]
fn tet10_rejects_modes() {
    let mut o = tet_opts("min_x", "max_x", [0.0, 0.0, -100.0], 4.0);
    o.modes = 3;
    let err = sculta_fem::analyze_script_full_with_roots(BEAM, None, &o, &[]).err().expect("modes with tet10 must fail").to_string();
    assert!(err.contains("voxel"), "{err}");
}

/// Assemblies stay voxel-only too.
#[test]
fn tet10_rejects_parts() {
    let mut o = tet_opts("min_x", "max_x", [0.0, 0.0, -100.0], 4.0);
    o.parts = vec![sculta_fem::PartSpec { name: "beam".into(), mat: Some("steel".into()) }];
    let err = sculta_fem::analyze_script_full_with_roots(BEAM, None, &o, &[]).err().expect("parts with tet10 must fail").to_string();
    assert!(err.contains("voxel"), "{err}");
}
