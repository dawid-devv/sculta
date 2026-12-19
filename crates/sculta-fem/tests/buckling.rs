//! Gate tests of the linear (eigenvalue) buckling of frames against Euler's closed forms, the alignment-chart
//! equation of a portal frame and the Engesser shear correction.

#![expect(clippy::unwrap_used, reason = "test helpers")]

use sculta_fem::frame::{analyze_frame_json, FrameReport};
use serde_json::{json, Value};
use std::f64::consts::PI;

const E: f64 = 210e9;

fn pct(m: f64, e: f64) -> f64 {
    100.0 * (m - e) / e
}

fn run(v: Value) -> FrameReport {
    analyze_frame_json(&v).unwrap()
}

fn lambda1(r: &FrameReport) -> f64 {
    r.linear_buckling.as_ref().expect("linear buckling").modes[0].load_factor
}

/// Round bar of diameter `d` mm and length `l` mm along x, reference load `p` N at x = l.
fn bar(d: f64, l: f64, p: f64, a: &str, b: &str, shear: bool, modes: u32) -> FrameReport {
    run(json!({"unit": "mm", "material": "steel", "shear": shear, "buckling": modes, "max_element": l / 10.0,
        "section": {"type": "rod", "d": d}, "points": [[0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": a}, {"at": [l, 0, 0], "dofs": b}],
        "loads": [{"at": [l, 0, 0], "force": [-p, 0, 0]}]}))
}

#[test]
fn euler_cases_1_to_4() {
    let (d, l, p) = (20.0, 1000.0, 1000.0);
    let ei = E * PI * (d * 1e-3f64).powi(4) / 64.0;
    let lm = l * 1e-3;
    // (name, dofs at x = 0, dofs at x = L, Pcr factor on EI/L^2)
    let cases = [
        ("1 cantilever", "xyz rx ry rz", "", PI * PI / 4.0),
        ("2 pinned-pinned", "xyz rx", "yz", PI * PI),
        ("3 clamped-pinned", "xyz rx ry rz", "yz", 20.190_728_556_426_6),
        ("4 clamped-clamped", "xyz rx ry rz", "yz rx ry rz", 4.0 * PI * PI),
    ];
    for (name, a, b, c) in cases {
        let rep = if b.is_empty() {
            run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 2, "max_element": l / 10.0,
                "section": {"type": "rod", "d": d}, "points": [[0, 0, 0], [l, 0, 0]],
                "supports": [{"at": [0, 0, 0], "dofs": a}],
                "loads": [{"at": [l, 0, 0], "force": [-p, 0, 0]}]}))
        } else {
            bar(d, l, p, a, b, false, 2)
        };
        let exact = c * ei / (lm * lm) / p;
        let got = lambda1(&rep);
        eprintln!("[euler {name}] lambda {got:.5} vs {exact:.5} ({:+.3}%) 10 elements", pct(got, exact));
        assert!((got - exact).abs() <= 0.005 * exact, "{name}: {got} vs {exact}");
        // 3-D round bar: the two lateral planes are degenerate
        let m = &rep.linear_buckling.as_ref().unwrap().modes;
        assert!(m.len() == 2 && (m[1].load_factor - got).abs() <= 1e-6 * got, "{name}: double mode");
        assert!(rep.linear_buckling.as_ref().unwrap().converged);
    }
}

/// Portal frame, fixed bases, beam as stiff as the columns (G_A = 0, G_B = 1): sway load from the alignment-chart
/// equation `x / tan x = -6 / G_B`, `P_cr = x^2 EI / h^2` per column.
#[test]
fn portal_frame_sway() {
    let (h, w, p) = (1000.0f64, 1000.0f64, 1000.0f64);
    let (b, t) = (40.0f64, 10.0f64); // in-plane (x-z) bending is the weak axis
    let i = E * b * t.powi(3) / 12.0 * 1e-12;
    let (mut lo, mut hi) = (PI / 2.0 + 1e-9, PI - 1e-9);
    for _ in 0..200 {
        let x: f64 = 0.5 * (lo + hi);
        if x / x.tan() + 6.0 > 0.0 {
            lo = x;
        } else {
            hi = x;
        }
    }
    let x = 0.5 * (lo + hi);
    let exact = x * x * i / (h * 1e-3).powi(2) / p;
    let rep = run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 3, "max_element": h / 10.0,
        "section": {"type": "rect", "b": b, "h": t},
        "points": [[0, 0, 0], [0, 0, h], [w, 0, h], [w, 0, 0]],
        "supports": [{"at": [0, 0, 0], "type": "fixed"}, {"at": [w, 0, 0], "type": "fixed"}],
        "loads": [{"at": [0, 0, h], "force": [0, 0, -p]}, {"at": [w, 0, h], "force": [0, 0, -p]}]}));
    let got = lambda1(&rep);
    eprintln!("[portal sway] lambda {got:.4} vs chart {exact:.4} ({:+.3}%), x = {x:.4}", pct(got, exact));
    // the sway mode moves both column tops sideways (global x) by about the same amount
    let lb = rep.linear_buckling.as_ref().unwrap();
    let top: Vec<f64> = lb
        .nodes
        .iter()
        .enumerate()
        .filter(|(_, n)| (n[2] - h).abs() < 1e-6 && (n[0].abs() < 1e-6 || (n[0] - w).abs() < 1e-6))
        .map(|(k, _)| lb.modes[0].shape[k][0])
        .collect();
    assert!(top.len() == 2 && (top[0] - top[1]).abs() < 0.05 * top[0].abs().max(1e-12), "sway mode {top:?}");
    assert!((got - exact).abs() <= 0.01 * exact, "{got} vs {exact}");
}

/// Stocky column (L/d = 6): the Timoshenko stiffness lowers the load factor below Euler, close to Engesser's
/// `P = P_E / (1 + P_E / (kappa G A))`.
#[test]
fn shear_lowers_stocky_column() {
    let (d, l, p) = (50.0, 300.0, 1000.0);
    let euler = lambda1(&bar(d, l, p, "xyz rx", "yz", false, 1));
    let tim = lambda1(&bar(d, l, p, "xyz rx", "yz", true, 1));
    let a = PI * d * d / 4.0 * 1e-6;
    let nu = 0.3;
    let kappa = 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu);
    let g = E / (2.0 * (1.0 + nu));
    let pe = euler * p;
    let engesser = pe / (1.0 + pe / (kappa * g * a)) / p;
    eprintln!("[shear] Euler {euler:.3}, Timoshenko {tim:.3}, Engesser {engesser:.3} ({:+.2}% vs Engesser, {:+.2}% vs Euler)", pct(tim, engesser), pct(tim, euler));
    assert!(tim < euler * 0.97, "Timoshenko {tim} must sit clearly below Euler {euler}");
    assert!((tim - engesser).abs() <= 0.015 * engesser, "{tim} vs Engesser {engesser}");
}

#[test]
fn tension_gives_no_buckling_and_load_scales() {
    let t = run(json!({"unit": "mm", "material": "steel", "buckling": 2,
        "section": {"type": "rod", "d": 20}, "points": [[0, 0, 0], [500, 0, 0]],
        "supports": [{"at": [0, 0, 0], "type": "fixed"}], "loads": [{"at": [500, 0, 0], "force": [1000, 0, 0]}]}));
    assert!(t.linear_buckling.as_ref().unwrap().modes.is_empty());
    assert!(t.warnings.iter().any(|w| w.contains("linear buckling")));
    let l1 = lambda1(&bar(20.0, 1000.0, 1000.0, "xyz rx", "yz", true, 1));
    let l2 = lambda1(&bar(20.0, 1000.0, 2000.0, "xyz rx", "yz", true, 1));
    assert!((l1 / l2 - 2.0).abs() < 1e-6, "{l1} {l2}");
    // not requested: no field
    let r = run(json!({"unit": "mm", "material": "steel", "section": {"type": "rod", "d": 20},
        "points": [[0, 0, 0], [500, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [500, 0, 0], "force": [-1000, 0, 0]}]}));
    assert!(r.linear_buckling.is_none());
}

// ---- lateral-torsional buckling (Kippen) ------------------------------------------------------------------------

fn lambda_of(rep: &FrameReport) -> f64 {
    lambda1(rep)
}

/// IPE-like I section: mm.
fn ibeam(_l: f64, supports: Value, loads: Value, points: Value, max_el: f64) -> FrameReport {
    run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 2, "max_element": max_el,
        "section": {"type": "i", "h": 200.0, "b": 100.0, "tw": 5.6, "tf": 8.5},
        "points": points, "supports": supports, "loads": loads}))
}

/// `Mcr = pi/L sqrt(E Iz G It) sqrt(1 + pi^2 E Iw / (L^2 G It))` (Timoshenko & Gere; Trahair, Flexural-Torsional
/// Buckling of Structures, eq. 3.x) from the report's own section values.
fn mcr_uniform(rep: &FrameReport, l_mm: f64) -> f64 {
    let e = rep.e_gpa * 1e9;
    let g = e / (2.0 * (1.0 + rep.poisson));
    let (iz, it, iw) = (rep.iz_mm4 * 1e-12, rep.j_mm4 * 1e-12, rep.iw_mm6 * 1e-18);
    let l = l_mm * 1e-3;
    PI / l * (e * iz * g * it).sqrt() * (1.0 + PI * PI * e * iw / (l * l * g * it)).sqrt()
}

#[test]
fn ltb_uniform_moment_with_warping() {
    // fork-supported I beam (rx fixed, bending rotations free), equal end moments about the strong axis y
    let (l, m0) = (3000.0, 1000.0); // N*m
    for (n_el, tol) in [(10.0, 2.0), (20.0, 1.0)] {
        let rep = ibeam(
            l,
            json!([{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}]),
            json!([{"at": [0, 0, 0], "moment": [0, m0, 0]}, {"at": [l, 0, 0], "moment": [0, -m0, 0]}]),
            json!([[0, 0, 0], [l, 0, 0]]),
            l / n_el,
        );
        let got = lambda_of(&rep) * m0;
        let exact = mcr_uniform(&rep, l);
        eprintln!("[ltb uniform M, {n_el} el] Mcr {got:.1} vs {exact:.1} N*m ({:+.3}%)", pct(got, exact));
        assert!(pct(got, exact).abs() < tol, "{got} vs {exact}");
        assert!(rep.linear_buckling.as_ref().unwrap().modes[0].twist > 0.5);
    }
}

#[test]
fn ltb_uniform_moment_both_axes_agree() {
    // the same beam rotated by 90 degrees about x (moment about z instead of y) must give the same load factor
    let (l, m0) = (3000.0, 1000.0);
    let base = |sec: Value, mom: [f64; 3]| {
        run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 1, "max_element": l / 12.0,
            "section": sec, "points": [[0, 0, 0], [l, 0, 0]], "up": [0, 0, 1],
            "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}],
            "loads": [{"at": [0, 0, 0], "moment": mom}, {"at": [l, 0, 0], "moment": [-mom[0], -mom[1], -mom[2]]}]}))
    };
    let a = base(json!({"type": "rect", "b": 10.0, "h": 60.0}), [0.0, m0, 0.0]);
    let (b_, h_) = (10.0 * 1e-3, 60.0 * 1e-3);
    let e = a.e_gpa * 1e9;
    let g = e / (2.0 * (1.0 + a.poisson));
    let exact = PI / (l * 1e-3) * (e * a.iz_mm4 * 1e-12 * g * a.j_mm4 * 1e-12).sqrt();
    let got = lambda_of(&a) * m0;
    eprintln!("[ltb rect, no warping] Mcr {got:.2} vs {exact:.2} N*m ({:+.3}%) (b {b_}, h {h_})", pct(got, exact));
    assert!(pct(got, exact).abs() < 2.0);
    // 90 degrees about x: strong axis now z, moment about z
    let c = base(json!({"type": "rect", "b": 60.0, "h": 10.0}), [0.0, 0.0, m0]);
    let got_z = lambda_of(&c) * m0;
    eprintln!("[ltb rect, rotated] Mcr {got_z:.2} vs {got:.2}");
    assert!(pct(got_z, got).abs() < 0.5, "Mz coupling sign: {got_z} vs {got}");
}

#[test]
fn ltb_midspan_point_load_c1() {
    // simply supported I beam, point load at mid-span at the shear centre: Mcr = C1 * Mcr(uniform), C1 = 1.35
    let (l, p) = (3000.0, 1000.0);
    let rep = ibeam(
        l,
        json!([{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}]),
        json!([{"at": [l / 2.0, 0, 0], "force": [0, 0, -p]}]),
        json!([[0, 0, 0], [l / 2.0, 0, 0], [l, 0, 0]]),
        l / 24.0,
    );
    let got = lambda_of(&rep) * p * l * 1e-3 / 4.0;
    let exact = 1.35 * mcr_uniform(&rep, l);
    eprintln!("[ltb point load] Mcr {got:.1} vs C1*Mcr0 {exact:.1} N*m ({:+.2}%)", pct(got, exact));
    assert!(pct(got, exact).abs() < 5.0);
}

#[test]
fn ltb_cantilever_tip_load() {
    // narrow rectangular cantilever, tip load at the centroid: P_cr = 4.013 sqrt(E Iz G It) / L^2
    // (Timoshenko & Gere, Theory of Elastic Stability, 2nd ed., sec. 5.2, eq. (5-6)); no warping DOF (compact section)
    let (l, p) = (1000.0, 100.0);
    let rep = run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 1, "max_element": l / 20.0,
        "section": {"type": "rect", "b": 10.0, "h": 60.0}, "points": [[0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "type": "fixed"}], "loads": [{"at": [l, 0, 0], "force": [0, 0, -p]}]}));
    let e = rep.e_gpa * 1e9;
    let g = e / (2.0 * (1.0 + rep.poisson));
    let lm = l * 1e-3;
    let exact = 4.013 * (e * rep.iz_mm4 * 1e-12 * g * rep.j_mm4 * 1e-12).sqrt() / (lm * lm);
    let got = lambda_of(&rep) * p;
    eprintln!("[ltb cantilever] Pcr {got:.2} vs {exact:.2} N ({:+.2}%)", pct(got, exact));
    assert!(pct(got, exact).abs() < 3.0);
    assert!(rep.linear_buckling.as_ref().unwrap().modes[0].twist > 0.5);
}

#[test]
fn ltb_verdict_and_pure_compression_unchanged() {
    let (l, p) = (3000.0, 1000.0);
    // a load far above the critical one fails with BUCKLING_LTB
    let rep = run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 1, "max_element": l / 12.0,
        "section": {"type": "i", "h": 200.0, "b": 100.0, "tw": 5.6, "tf": 8.5}, "points": [[0, 0, 0], [l / 2.0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}],
        "loads": [{"at": [l / 2.0, 0, 0], "force": [0, 0, -p]}], "required_sf": 1.5}));
    assert!(lambda_of(&rep) > 1.5 * 10.0, "light load is fine: {}", lambda_of(&rep));
    let heavy = run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 1, "max_element": l / 12.0,
        "section": {"type": "i", "h": 200.0, "b": 100.0, "tw": 5.6, "tf": 8.5}, "points": [[0, 0, 0], [l / 2.0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}],
        "loads": [{"at": [l / 2.0, 0, 0], "force": [0, 0, -p * lambda_of(&rep) / 1.2]}], "required_sf": 1.5}));
    assert!(heavy.verdict.contains("BUCKLING_LTB"), "{}", heavy.verdict);
    // pure compression of a rod: untouched by the moment terms
    let r = bar(20.0, 1000.0, 1000.0, "xyz rx", "yz", false, 1);
    let exact = PI * PI * E * PI * (20e-3f64).powi(4) / 64.0 / 1.0 / 1000.0;
    assert!(pct(lambda1(&r), exact).abs() < 0.5);
}

#[test]
fn i_section_values_and_axial_flexural_torsional() {
    let rep = ibeam(2000.0, json!([{"at": [0, 0, 0], "type": "fixed"}]), json!([{"at": [2000, 0, 0], "force": [0, 0, -1]}]), json!([[0, 0, 0], [2000, 0, 0]]), 200.0);
    // IPE 200-like (no fillets): A, Iy, Iz, It, Iw to the textbook thin-walled values
    assert!((rep.area_mm2 - 2.0 * 100.0 * 8.5 - 183.0 * 5.6).abs() < 1e-6);
    assert!((rep.iw_mm6 - 8.5 * 100f64.powi(3) * 191.5f64.powi(2) / 24.0).abs() < 1.0);
    assert!(rep.j_mm4 > 0.0 && rep.iz_mm4 < rep.iy_mm4);
}

// ---- load height and channel shear centre ----------------------------------------------------------------------

/// EN 1993-1-1 NCCI SN003b (Access Steel), eq. for `Mcr` of a simply supported beam with transverse load at height
/// `zg` above the shear centre: `C1 pi^2 E Iz/L^2 [ sqrt(Iw/Iz + L^2 G It/(pi^2 E Iz) + (C2 zg)^2) - C2 zg ]`,
/// mid-span point load: C1 = 1.365, C2 = 0.553 (Table 3.2, k = kw = 1).
fn mcr_sn003(rep: &FrameReport, l_mm: f64, zg_mm: f64) -> f64 {
    let e = rep.e_gpa * 1e9;
    let g = e / (2.0 * (1.0 + rep.poisson));
    let (iz, it, iw) = (rep.iz_mm4 * 1e-12, rep.j_mm4 * 1e-12, rep.iw_mm6 * 1e-18);
    let (l, zg) = (l_mm * 1e-3, zg_mm * 1e-3);
    let c2zg = 0.553 * zg;
    1.365 * PI * PI * e * iz / (l * l) * ((iw / iz + l * l * g * it / (PI * PI * e * iz) + c2zg * c2zg).sqrt() - c2zg)
}

fn point_load_beam(l: f64, p: f64, z_a: Option<&str>, sec: Value) -> FrameReport {
    let mut load = json!({"at": [l / 2.0, 0, 0], "force": [0, 0, -p]});
    if let Some(z) = z_a {
        load["z_a"] = json!(z);
    }
    run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 1, "max_element": l / 24.0,
        "section": sec, "points": [[0, 0, 0], [l / 2.0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}], "loads": [load]}))
}

#[test]
fn ltb_load_height_top_and_bottom_flange() {
    let (l, p) = (3000.0, 1000.0);
    let sec = json!({"type": "i", "h": 200.0, "b": 100.0, "tw": 5.6, "tf": 8.5});
    let mid = point_load_beam(l, p, None, sec.clone());
    let top = point_load_beam(l, p, Some("top"), sec.clone());
    let bot = point_load_beam(l, p, Some("bottom"), sec);
    let m = |r: &FrameReport| lambda1(r) * p * l * 1e-3 / 4.0;
    for (name, r, zg) in [("shear centre", &mid, 0.0), ("top flange", &top, 100.0), ("bottom flange", &bot, -100.0)] {
        let exact = mcr_sn003(r, l, zg);
        eprintln!("[ltb load height {name}] Mcr {:.1} vs SN003 {exact:.1} N*m ({:+.2}%)", m(r), pct(m(r), exact));
        assert!(pct(m(r), exact).abs() < 5.0, "{name}");
    }
    assert!(m(&top) < m(&mid) && m(&mid) < m(&bot), "top lowers, bottom raises Mcr");
    assert!(mid.warnings.iter().any(|w| w.contains("z_a")), "warning for a load without z_a");
    assert!(!top.warnings.iter().any(|w| w.contains("set \"z_a\"")));
}

/// Channel under axial compression, fork supports: torsional-flexural buckling of a monosymmetric section,
/// EN 1993-1-1 6.3.1.4 (also Trahair 1993, Flexural-Torsional Buckling of Structures, ch. 3).
#[test]
fn channel_flexural_torsional_axial() {
    let (l, p) = (1500.0f64, 1000.0f64);
    let sec = json!({"type": "u", "h": 100.0, "b": 50.0, "tw": 6.0, "tf": 8.5});
    let rep = run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 4, "max_element": l / 20.0,
        "section": sec, "points": [[0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}],
        "loads": [{"at": [l, 0, 0], "force": [-p, 0, 0]}]}));
    let e = rep.e_gpa * 1e9;
    let g = e / (2.0 * (1.0 + rep.poisson));
    let (a, iy, iz, it, iw) = (rep.area_mm2 * 1e-6, rep.iy_mm4 * 1e-12, rep.iz_mm4 * 1e-12, rep.j_mm4 * 1e-12, rep.iw_mm6 * 1e-18);
    // shear-centre offset from the centroid along the symmetry axis (Gere: e = 3 b^2 tf / (h tw + 6 b tf), centre lines)
    let (hs, bf, tw, tf) = (0.0915f64, 0.047f64, 0.006f64, 0.0085f64);
    let yc = bf * bf * tf / (hs * tw + 2.0 * bf * tf);
    let y0 = yc + 3.0 * bf * bf * tf / (hs * tw + 6.0 * bf * tf);
    let lm = l * 1e-3;
    let i02 = (iy + iz) / a + y0 * y0;
    let ncr_w = PI * PI * e * iy / (lm * lm); // the coupled bending is about y (displacement along z)
    let ncr_t = (g * it + PI * PI * e * iw / (lm * lm)) / i02;
    let beta = 1.0 - y0 * y0 / i02;
    let r = ncr_t / ncr_w;
    let ncr = ncr_w / (2.0 * beta) * (1.0 + r - ((1.0 - r).powi(2) + 4.0 * y0 * y0 / i02 * r).sqrt());
    // the weak-axis Euler mode (v, uncoupled) is the lowest; the coupled w-theta pair follows
    let modes: Vec<f64> = rep.linear_buckling.as_ref().unwrap().modes.iter().map(|m| m.load_factor * p).collect();
    let got = modes.iter().copied().min_by(|a, b| (a - ncr).abs().total_cmp(&(b - ncr).abs())).unwrap();
    let uncoupled = ncr_w.min(ncr_t);
    eprintln!("[channel TF] Ncr {got:.0} vs EN {ncr:.0} N (w-only {ncr_w:.0}, torsion-only {ncr_t:.0}); y0 = {:.2} mm; modes {modes:?}", y0 * 1e3);
    assert!(pct(got, ncr).abs() < 3.0);
    assert!(ncr < uncoupled * 0.98, "the offset must lower the load (test is meaningful)");
}

#[test]
fn channel_uniform_moment_matches_symmetric_formula() {
    // bending about the symmetry axis: Wagner coefficient zero, same formula with the channel's Iz, It, Iw
    let (l, m0) = (2500.0, 500.0);
    let rep = run(json!({"unit": "mm", "material": "steel", "shear": false, "buckling": 1, "max_element": l / 20.0,
        "section": {"type": "u", "h": 160.0, "b": 65.0, "tw": 7.5, "tf": 10.5}, "points": [[0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}],
        "loads": [{"at": [0, 0, 0], "moment": [0, m0, 0]}, {"at": [l, 0, 0], "moment": [0, -m0, 0]}]}));
    let got = lambda1(&rep) * m0;
    let exact = mcr_uniform(&rep, l);
    eprintln!("[channel uniform M] {got:.1} vs {exact:.1} ({:+.2}%)", pct(got, exact));
    assert!(pct(got, exact).abs() < 2.0);
}
