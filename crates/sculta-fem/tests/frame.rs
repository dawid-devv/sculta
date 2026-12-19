//! Gate tests of the 1-D beam / frame solver against closed-form beam theory and a hand calculation.

#![expect(clippy::unwrap_used, reason = "test helpers")]

use sculta_fem::frame::analyze_frame_json;
use serde_json::json;

fn pct(m: f64, e: f64) -> f64 {
    100.0 * (m - e) / e
}

/// Cantilever 200 mm, rect 20 x 10 mm steel (E = 210 GPa), F = 100 N at the tip.
#[test]
fn cantilever_matches_euler_bernoulli() {
    // Strong axis: the 20 mm side along the load (z): rect(b = 10 (y), h = 20 (z)); then the weak orientation.
    for (b, h, i_mm4, w_mm3) in [(10.0, 20.0, 10.0 * 8000.0 / 12.0, 666.6666666667), (20.0, 10.0, 20.0 * 1000.0 / 12.0, 333.3333333333)] {
        let rep = analyze_frame_json(&json!({
            "unit": "mm", "shear": false,
            "material": "steel",
            "section": {"type": "rect", "b": b, "h": h},
            "points": [[0, 0, 0], [200, 0, 0]],
            "supports": [{"at": [0, 0, 0], "type": "fixed"}],
            "loads": [{"at": [200, 0, 0], "force": [0, 0, -100]}],
            "probes": [[100, 0, 0], [0, 0, 0]]
        }))
        .unwrap();
        let e = 210e9;
        let delta_mm = 100.0 * 0.2f64.powi(3) / (3.0 * e * i_mm4 * 1e-12) * 1e3;
        let sigma = 100.0 * 200.0 / w_mm3;
        eprintln!("[frame cantilever {b}x{h}] u {:.5} vs {delta_mm:.5} ({:+.3}%) | sigma_max {:.4} vs {sigma:.4} ({:+.3}%)", rep.umax_mm, pct(rep.umax_mm, delta_mm), rep.sigma_max_mpa, pct(rep.sigma_max_mpa, sigma));
        assert!((rep.umax_mm - delta_mm).abs() <= 1e-6 * delta_mm, "deflection {} vs {delta_mm}", rep.umax_mm);
        assert!((rep.sigma_max_mpa - sigma).abs() <= 1e-6 * sigma, "stress {} vs {sigma}", rep.sigma_max_mpa);
        assert!((rep.sigma_min_mpa + sigma).abs() <= 1e-6 * sigma);
        assert!(rep.equilibrium_error < 1e-9, "eq {}", rep.equilibrium_error);
        // top fibre is in tension at the clamp for a downward tip load
        let p = &rep.probes[1];
        assert!(p.sigma_top_mpa > 0.0 && p.sigma_bottom_mpa < 0.0);
        assert!((rep.reactions[0].force_n[2] - 100.0).abs() < 1e-6);
    }
    // The specified case: 30 MPa and 0.1905 mm for the strong axis.
    let rep = analyze_frame_json(&json!({
        "unit": "mm", "shear": false, "material": "steel", "section": {"type": "rect", "b": 10, "h": 20},
        "points": [[0, 0, 0], [200, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [200, 0, 0], "force": [0, 0, -100]}]
    }))
    .unwrap();
    eprintln!("{}", rep.summary());
    assert!((rep.sigma_max_mpa - 30.0).abs() <= 0.15 && (rep.umax_mm - 0.1905).abs() <= 0.001);
}

/// Bent tube, hand-calculated section forces: at x = 80 mm N = -875 N, M = 257 523 N*mm.
#[test]
fn bent_tube_matches_hand_calculation() {
    let (c30, s30) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
    let rep = analyze_frame_json(&json!({
        "unit": "mm", "shear": false,
        "e_gpa": 200.0, "nu": 0.3, "yield_mpa": 355.0, "material": "custom",
        "section": {"type": "tube", "da": 30, "di": 24},
        "points": [[0, 0, 0], [154, 0, 0], [154.0 + 150.0 * c30, 0, -150.0 * s30]],
        "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [225.95, 0, -41.52], "force": [-875, 0, -1515.54]}],
        "probes": [[80, 0, 0]]
    }))
    .unwrap();
    eprintln!("{}", rep.summary());
    let p = &rep.probes[0];
    eprintln!("[bent tube] top {:.3} vs 161.11 ({:+.3}%), bottom {:.3} vs -167.99 ({:+.3}%), N {:.2} My {:.2} N*m", p.sigma_top_mpa, pct(p.sigma_top_mpa, 161.11), p.sigma_bottom_mpa, pct(p.sigma_bottom_mpa, -167.99), p.forces.n, p.forces.my);
    assert!((p.sigma_top_mpa - 161.11).abs() <= 0.005 * 161.11, "top {}", p.sigma_top_mpa);
    assert!((p.sigma_bottom_mpa + 167.99).abs() <= 0.005 * 167.99, "bottom {}", p.sigma_bottom_mpa);
    assert!((p.forces.n + 875.0).abs() < 1.0);
    assert!(rep.equilibrium_error < 1e-9);
    // the load point was ~0.04 mm off the leg: snapped with a note
    assert!(rep.warnings.iter().any(|w| w.contains("snapped")), "{:?}", rep.warnings);
}

#[test]
fn bad_inputs_fail_cleanly() {
    let base = json!({
        "unit": "mm", "shear": false, "material": "steel", "section": {"type": "rod", "d": 10},
        "points": [[0, 0, 0], [100, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "pinned"}],
        "loads": [{"at": [100, 0, 0], "force": [0, 0, -10]}]
    });
    // pinned only at one end: a mechanism
    assert!(analyze_frame_json(&base).unwrap_err().to_string().contains("free to move"));
    let mut off = base.clone();
    off["loads"][0]["at"] = json!([50, 40, 0]);
    assert!(analyze_frame_json(&off).unwrap_err().to_string().contains("off the polyline"));
    let mut none = base.clone();
    none["supports"] = json!([]);
    assert!(analyze_frame_json(&none).is_err());
    let mut sec = base;
    sec["section"] = json!({"type": "tube", "da": 10, "di": 12});
    assert!(analyze_frame_json(&sec).is_err());
}

fn rel(m: f64, e: f64) -> f64 {
    ((m - e) / e).abs()
}

/// Point-load cases where the Hermite beam element is exact: tip deflection and root moment to 1e-6.
#[test]
fn exact_cantilever_and_simply_supported() {
    let (d, l, p) = (12.0f64, 300.0f64, 250.0f64);
    let i = std::f64::consts::PI * d.powi(4) / 64.0 * 1e-12;
    let e = 210e9;
    let rep = analyze_frame_json(&json!({
        "unit": "mm", "shear": false, "material": "steel", "section": {"type": "rod", "d": d},
        "points": [[0, 0, 0], [l, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [l, 0, 0], "force": [0, p, 0]}]
    }))
    .unwrap();
    let tip = p * (l * 1e-3).powi(3) / (3.0 * e * i) * 1e3;
    eprintln!("[exact cantilever] tip {:.8} vs {tip:.8}, root M {:.6} vs {:.6}", rep.umax_mm, rep.reactions[0].moment_nm[2], p * l * 1e-3);
    assert!(rel(rep.umax_mm, tip) < 1e-6);
    assert!(rel(rep.reactions[0].moment_nm[2].abs(), p * l * 1e-3) < 1e-6);
    // simply supported, central load: delta = P L^3 / (48 E I), M = P L / 4
    let rep = analyze_frame_json(&json!({
        "unit": "mm", "shear": false, "material": "steel", "section": {"type": "rod", "d": d},
        "points": [[0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz"}],
        "loads": [{"at": [l / 2.0, 0, 0], "force": [0, 0, -p]}],
        "probes": [[l / 2.0, 0, 0]]
    }))
    .unwrap();
    let mid = p * (l * 1e-3).powi(3) / (48.0 * e * i) * 1e3;
    eprintln!("[simply supported] mid {:.8} vs {mid:.8}, M {:.6}", rep.umax_mm, rep.probes[0].forces.my);
    assert!(rel(rep.umax_mm, mid) < 1e-6);
    assert!(rel(rep.probes[0].forces.my.abs(), p * l * 1e-3 / 4.0) < 1e-6);
    assert!((rep.reactions[0].force_n[2] - p / 2.0).abs() < 1e-6);
}

/// L-frame (column + beam), fixed base, vertical tip load: unit-load-method hand solution.
#[test]
fn two_member_frame_matches_hand_solution() {
    let (d, h, l, p) = (20.0f64, 400.0f64, 300.0f64, 500.0f64);
    let (a, i) = (std::f64::consts::PI * d * d / 4.0 * 1e-6, std::f64::consts::PI * d.powi(4) / 64.0 * 1e-12);
    let e = 210e9;
    let (hm, lm) = (h * 1e-3, l * 1e-3);
    let rep = analyze_frame_json(&json!({
        "unit": "mm", "shear": false, "material": "steel", "section": {"type": "rod", "d": d},
        "points": [[0, 0, 0], [0, 0, h], [l, 0, h]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [l, 0, h], "force": [0, 0, -p]}]
    }))
    .unwrap();
    // vertical: beam bending + rotation of the column head + column shortening; horizontal: column head sway
    let dz = p * lm.powi(3) / (3.0 * e * i) + p * lm * lm * hm / (e * i) + p * hm / (e * a);
    let dx = p * lm * hm * hm / (2.0 * e * i);
    let tip = rep.umax_mm;
    let expect = (dx * dx + dz * dz).sqrt() * 1e3;
    eprintln!("[L-frame] |u| {tip:.6} vs {expect:.6} (dz {:.6} dx {:.6} mm)", dz * 1e3, dx * 1e3);
    assert!(rel(tip, expect) < 1e-6);
    assert!(rel(rep.reactions[0].moment_nm[1].abs(), p * lm) < 1e-6);
    assert!(rep.equilibrium_error < 1e-9);
}

/// Torsion of a round shaft: T = const, tau = 16 T / (pi d^3).
#[test]
fn shaft_torsion() {
    let (d, l, t) = (25.0f64, 500.0f64, 120.0f64);
    let rep = analyze_frame_json(&json!({
        "unit": "mm", "shear": false, "material": "steel", "section": {"type": "rod", "d": d},
        "points": [[0, 0, 0], [l, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [l, 0, 0], "moment": [t, 0, 0]}], "probes": [[l / 2.0, 0, 0]]
    }))
    .unwrap();
    let tau = 16.0 * t / (std::f64::consts::PI * (d * 1e-3).powi(3)) / 1e6;
    let p = &rep.probes[0];
    eprintln!("[torsion] T {:.6} tau {:.6} vs {tau:.6} MPa", p.forces.t, p.tau_max_mpa);
    assert!(rel(p.forces.t.abs(), t) < 1e-9);
    assert!(rel(p.tau_max_mpa, tau) < 1e-9);
    assert!(p.forces.my.abs() < 1e-9 && p.sigma_max_mpa.abs() < 1e-9);
}

/// Line loads: simply supported beam under uniform q (5 q L^4 / 384 E I, M = q L^2 / 8), local and global frames.
#[test]
fn uniform_line_load_simply_supported() {
    let (d, l, q) = (12.0f64, 300.0f64, 800.0f64); // q in N/m
    let i = std::f64::consts::PI * d.powi(4) / 64.0 * 1e-12;
    let e = 210e9;
    let lm = l * 1e-3;
    for frame in ["global", "local"] {
        let rep = analyze_frame_json(&json!({
            "unit": "mm", "shear": false, "material": "steel", "section": {"type": "rod", "d": d},
            "points": [[0, 0, 0], [l, 0, 0]],
            "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz"}],
            "line_loads": [{"q": [0, 0, -q], "frame": frame}],
            "probes": [[l / 2.0, 0, 0], [l / 4.0, 0, 0]]
        }))
        .unwrap();
        let delta = 5.0 * q * lm.powi(4) / (384.0 * e * i) * 1e3;
        let m = q * lm * lm / 8.0;
        let m_quarter = q * lm * (lm / 4.0) / 2.0 * (1.0 - 0.25); // q x (L-x)/2 at x = L/4
        eprintln!("[q {frame}] mid {:.8} vs {delta:.8} mm, M {:.6} vs {m:.6}, M(L/4) {:.6} vs {m_quarter:.6}", rep.umax_mm, rep.probes[0].forces.my, rep.probes[1].forces.my);
        assert!(rel(rep.umax_mm, delta) < 1e-6);
        assert!(rel(rep.probes[0].forces.my.abs(), m) < 1e-6);
        assert!(rel(rep.probes[1].forces.my.abs(), m_quarter) < 1e-6);
        assert!(rel(rep.reactions[0].force_n[2], q * lm / 2.0) < 1e-6);
        assert!(rep.equilibrium_error < 1e-9);
    }
}

/// Self-weight of a horizontal cantilever: tip = rho A g L^4 / (8 E I), root moment q L^2 / 2.
#[test]
fn self_weight_cantilever() {
    let (d, l) = (20.0f64, 400.0f64);
    let a = std::f64::consts::PI * d * d / 4.0 * 1e-6;
    let i = std::f64::consts::PI * d.powi(4) / 64.0 * 1e-12;
    let (e, rho, g) = (210e9, 7850.0, 9.81);
    let rep = analyze_frame_json(&json!({
        "unit": "mm", "shear": false, "material": "steel", "section": {"type": "rod", "d": d},
        "points": [[0, 0, 0], [l, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}], "self_weight": true
    }))
    .unwrap();
    let q = rho * a * g;
    let lm = l * 1e-3;
    let tip = q * lm.powi(4) / (8.0 * e * i) * 1e3;
    eprintln!("[self weight] tip {:.8} vs {tip:.8} mm, root M {:.6} vs {:.6}", rep.umax_mm, rep.reactions[0].moment_nm[1], q * lm * lm / 2.0);
    assert!(rel(rep.umax_mm, tip) < 1e-6);
    assert!(rel(rep.reactions[0].moment_nm[1].abs(), q * lm * lm / 2.0) < 1e-6);
    assert!(rel(rep.reactions[0].force_n[2], q * lm) < 1e-6);
}

/// Timoshenko cantilever: tip = P L^3 / (3 E I) + P L / (kappa G A), kappa = 5/6 for a rectangle.
#[test]
fn timoshenko_shear_deformation() {
    let (b, h, l, p) = (10.0f64, 20.0f64, 100.0f64, 1000.0f64); // short and deep: shear matters
    let (e, nu) = (210e9, 0.3);
    let (a, i) = (b * h * 1e-6, b * h.powi(3) / 12.0 * 1e-12);
    let g = e / (2.0 * (1.0 + nu));
    let lm = l * 1e-3;
    let spec = |shear: bool| {
        analyze_frame_json(&json!({
            "unit": "mm", "shear": shear, "material": "steel", "section": {"type": "rect", "b": b, "h": h},
            "points": [[0, 0, 0], [l, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
            "loads": [{"at": [l, 0, 0], "force": [0, 0, -p]}]
        }))
        .unwrap()
    };
    let bend = p * lm.powi(3) / (3.0 * e * i) * 1e3;
    let tip = bend + p * lm / (5.0 / 6.0 * g * a) * 1e3;
    let (eb, ti) = (spec(false), spec(true));
    eprintln!("[timoshenko] EB {:.8} vs {bend:.8}; Timoshenko {:.8} vs {tip:.8} mm (+{:.2} %)", eb.umax_mm, ti.umax_mm, 100.0 * (tip / bend - 1.0));
    assert!(rel(eb.umax_mm, bend) < 1e-6);
    assert!(rel(ti.umax_mm, tip) < 1e-6);
}

const E: f64 = 210e9;

/// Timoshenko is the default; `shear: false` gives Euler-Bernoulli. Short-beam warning at L/h < 10.
#[test]
fn timoshenko_default_and_short_beam_warning() {
    let spec = |extra: serde_json::Value| {
        let mut v = json!({"unit": "mm", "material": "steel", "section": {"type": "rect", "b": 10, "h": 20},
            "points": [[0, 0, 0], [100, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
            "loads": [{"at": [100, 0, 0], "force": [0, 0, -1000]}]});
        v.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
        analyze_frame_json(&v).unwrap()
    };
    let (dflt, eb) = (spec(json!({})), spec(json!({"shear": false})));
    assert!(dflt.umax_mm > eb.umax_mm * 1.03 && !eb.warnings.is_empty());
    assert!(dflt.warnings.iter().any(|w| w.contains("L/h < 10")), "{:?}", dflt.warnings);
    let slender = analyze_frame_json(&json!({"unit": "mm", "material": "steel", "section": {"type": "rect", "b": 10, "h": 20},
        "points": [[0, 0, 0], [400, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [400, 0, 0], "force": [0, 0, -100]}]})).unwrap();
    assert!(!slender.warnings.iter().any(|w| w.contains("L/h")));
}

fn column(d: f64, l: f64, f: f64, extra: serde_json::Value) -> sculta_fem::frame::FrameReport {
    let mut v = json!({"unit": "mm", "material": "steel", "section": {"type": "rod", "d": d},
        "points": [[0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz"}],
        "loads": [{"at": [l, 0, 0], "force": [-f, 0, 0]}]});
    v.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
    analyze_frame_json(&v).unwrap()
}

/// Buckling: Euler for slender columns, Johnson parabola below the transition slenderness.
#[test]
fn buckling_euler_and_johnson() {
    let (a, i2) = (std::f64::consts::PI * 400.0 / 4.0 * 1e-6, 5e-3f64.powi(2)); // d = 20 mm: i = 5 mm
    let re = 235e6;
    // slender: L = 1000 mm, lambda = 200 > pi sqrt(E/Re) = 93.9
    let r = column(20.0, 1000.0, 10_000.0, json!({}));
    let b = r.buckling.expect("buckling check");
    let lam = 1.0 / i2.sqrt();
    let sig = std::f64::consts::PI.powi(2) * E / (lam * lam);
    eprintln!("[euler] lambda {} vs {lam}, sigma_cr {:.4} MPa, S {:.5} vs {:.5}", b.slenderness, b.sigma_cr_mpa, b.safety, sig * a / 10_000.0);
    assert_eq!(b.method, "euler");
    assert!(rel(b.slenderness, lam) < 1e-9 && rel(b.safety, sig * a / 10_000.0) < 1e-9);
    assert!(b.ok && !r.verdict.contains("BUCKLING"));
    assert!(column(20.0, 1000.0, 12_000.0, json!({})).verdict.contains("BUCKLING")); // S = 1.36 < 1.5
    // short: L = 300 mm, lambda = 60 -> Johnson
    let r = column(20.0, 300.0, 20_000.0, json!({}));
    let b = r.buckling.unwrap();
    let lam = 0.3 / i2.sqrt();
    let sig = re - re * re / (4.0 * std::f64::consts::PI.powi(2) * E) * lam * lam;
    assert_eq!(b.method, "johnson");
    assert!(rel(b.safety, sig * a / 20_000.0) < 1e-9, "{} vs {}", b.safety, sig * a / 20_000.0);
    // k_eff 0.5 halves the slenderness
    let b2 = column(20.0, 1000.0, 10_000.0, json!({"k_eff": 0.5})).buckling.unwrap();
    assert!(rel(b2.slenderness, 100.0) < 1e-9);
}

/// Yield SF with required_sf, Tresca vs von Mises, deflection limit.
#[test]
fn sf_tresca_and_deflection_checks() {
    let base = |extra: serde_json::Value| {
        let mut v = json!({"unit": "mm", "shear": false, "material": "steel", "section": {"type": "rod", "d": 20},
            "points": [[0, 0, 0], [300, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
            "loads": [{"at": [300, 0, 0], "force": [0, 0, -400], "moment": [60, 0, 0]}]});
        v.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
        analyze_frame_json(&v).unwrap()
    };
    let vm = base(json!({}));
    let tr = base(json!({"criterion": "tresca"}));
    // sigma = 32 M/(pi d^3) = 32*120/(pi*8e-6) Pa, tau = 16 T/(pi d^3) + shear
    let w = std::f64::consts::PI * 8e-6 / 32.0;
    let sigma = 400.0 * 0.3 / w / 1e6;
    let tau_t = 60.0 / (2.0 * w) / 1e6;
    let tau_v = (4.0 / 3.0) * 400.0 / (std::f64::consts::PI * 1e-4) / 1e6;
    let tau = tau_t + tau_v;
    assert!(rel(vm.vm_max_mpa, (sigma * sigma + 3.0 * tau * tau).sqrt()) < 1e-9, "{} vs {}", vm.vm_max_mpa, (sigma * sigma + 3.0 * tau * tau).sqrt());
    assert!(rel(tr.vm_max_mpa, (sigma * sigma + 4.0 * tau * tau).sqrt()) < 1e-9);
    assert!(tr.safety_factor < vm.safety_factor && tr.criterion == "tresca");
    // required SF drives the verdict
    assert_eq!(vm.verdict.contains("SF"), vm.safety_factor < 1.5);
    let strict = base(json!({"required_sf": vm.safety_factor * 1.01}));
    assert!(strict.verdict.contains("SF"));
    let ok = base(json!({"required_sf": vm.safety_factor * 0.99}));
    assert!(!ok.verdict.contains("SF"));
    // deflection: limit given absolute and as L/x
    let u = vm.umax_mm;
    let d = base(json!({"max_deflection": u * 0.9})).deflection.unwrap();
    assert!(!d.ok && rel(d.limit_mm, u * 0.9) < 1e-12);
    let d = base(json!({"max_deflection": "L/300"})).deflection.unwrap();
    assert!(rel(d.limit_mm, 1.0) < 1e-12 && d.ok == (u <= 1.0));
    assert!(analyze_frame_json(&json!({"max_deflection": "x"})).is_err());
}

#[test]
fn short_beam_warning_refers_to_the_straight_member_not_the_polygon_segments() {
    // slender beam (3 m, h = 200 mm: L/h = 15) split in the middle by a load vertex: no warning
    let spec = |l: f64, pts: serde_json::Value| {
        sculta_fem::frame::analyze_frame_json(&serde_json::json!({"unit": "mm", "material": "steel",
            "section": {"type": "i", "h": 200.0, "b": 100.0, "tw": 5.6, "tf": 8.5}, "points": pts,
            "supports": [{"at": [0, 0, 0], "type": "fixed"}], "loads": [{"at": [l, 0, 0], "force": [0, 0, -100]}]}))
        .unwrap()
    };
    let split = spec(3000.0, serde_json::json!([[0, 0, 0], [1500, 0, 0], [3000, 0, 0]]));
    assert!(!split.warnings.iter().any(|w| w.contains("L/h")), "{:?}", split.warnings);
    // a genuinely stocky member (1.2 m x 200 mm: L/h = 6), also split: one warning naming the chain 0-1
    let stocky = spec(1200.0, serde_json::json!([[0, 0, 0], [600, 0, 0], [1200, 0, 0]]));
    let w = stocky.warnings.iter().find(|w| w.contains("L/h")).expect("stocky beam warns");
    assert!(w.contains("0-1"), "{w}");
}
