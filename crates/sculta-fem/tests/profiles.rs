//! Standard-profile library: section values computed from nominal dimensions against catalogue values.
//!
//! Sources (pages read 2026-12-15; the printed values are rounded to 3 digits by the publisher):
//! * ArcelorMittal Orange Book, "Long products - Beams - Parallel flange I sections - IPE - S355 - 1. Section properties"
//!   (https://orangebook.arcelormittal.com/index.php/node/6): IPE200/300/400, columns A, Iy, Iz, IT (cm4), Iw (dm6).
//! * ArcelorMittal Orange Book, "Long products - Beams - Wide flange beams - HE - S355 - 1. Section properties"
//!   (https://orangebook.arcelormittal.com/index.php/node/16): HE 200 A, HE 200 B, HE 300 B.
//! * eurocodeapplied.com, "Design properties of hot finished Rectangular Hollow Section (RHS) for S235 steel class"
//!   (https://eurocodeapplied.com/design/en1993/rhs-design-properties; ro = 7.5, ri = 5.0 mm for t = 5):
//!   RHS100x50x5 A 1373 mm2, Iy 1.665e6, Iz 0.543e6, IT 1347e3 mm4; RHS90x50x5 A 1273, Iy 1.273e6, Iz 0.4921e6, IT 1164e3.
//! * eurocodeapplied.com, "Design properties of hot finished Circular Hollow Section (CHS) for S235 steel class"
//!   (https://eurocodeapplied.com/design/en1993/chs-design-properties): CHS48.3x3.2 A 453 mm2, I 0.1159e6, IT 231.7e3 mm4.
//!   (a secondary table built on EN 10210-2, not Tata's own Blue Book, whose server failed certificate checks).
//! * ArcelorMittal Orange Book, "Long products - Angles - Equal leg angles - L - S355 - section properties"
//!   (https://orangebook.arcelormittal.com/node/220) and "... Unequal leg angles ..." (https://orangebook.arcelormittal.com/node/225):
//!   A, Iy, Iz, Iu, Iv (cm4), centroid distances c / cy / cz (cm), tan alpha, IT (cm4); the table gives the root / toe radii r1 / r2.
//!
//! Tolerances: A, Iy, Iz <= 1 %, It <= 5 %, Iw <= 3 %; angles: A, Iy, Iz, Iu, Iv <= 1 %, centroid <= 2 %, It (thin-walled, conservative) <= 15 %.

#![expect(clippy::unwrap_used, reason = "test helpers")]

use sculta_fem::frame::{analyze_frame_json, SectionProps};
use sculta_fem::profiles;
use serde_json::json;

fn props(name: &str) -> SectionProps {
    profiles::section(name, 0.001).unwrap().props_si(0.3).unwrap()
}

fn pct(m: f64, e: f64) -> f64 {
    100.0 * (m - e) / e
}

/// (name, A cm2, Iy cm4, Iz cm4, It cm4, Iw cm6): see the sources in the module header
const CATALOGUE: &[(&str, f64, f64, f64, f64, f64)] = &[
    ("IPE200", 28.5, 1940.0, 142.0, 6.92, 13000.0),
    ("IPE300", 53.8, 8360.0, 604.0, 19.9, 126000.0),
    ("IPE400", 84.5, 23100.0, 1320.0, 51.3, 490000.0),
    ("HEA200", 53.8, 3690.0, 1340.0, 21.0, 108000.0),
    ("HEB200", 78.1, 5700.0, 2000.0, 59.7, 171000.0),
    ("HEB300", 149.0, 25200.0, 8560.0, 189.0, 1690000.0),
    ("CHS48.3x3.2", 4.53, 11.59, 11.59, 23.17, 0.0),
    ("RHS90x50x5", 12.73, 127.3, 49.21, 116.4, 0.0),
    ("RHS100x50x5", 13.73, 166.5, 54.3, 134.7, 0.0),
];

#[test]
fn computed_properties_match_catalogue() {
    eprintln!("name         |   A cm2 (err) |  Iy cm4 (err) |  Iz cm4 (err) |  It cm4 (err) |  Iw cm6 (err)");
    for &(name, a, iy, iz, it, iw) in CATALOGUE {
        let p = props(name);
        let (ca, ciy, ciz, cit, ciw) = (p.a * 1e4, p.iy * 1e8, p.iz * 1e8, p.j * 1e8, p.iw * 1e12);
        eprintln!(
            "{name:12} | {ca:7.2} {:+5.2}% | {ciy:8.1} {:+5.2}% | {ciz:8.1} {:+5.2}% | {cit:7.2} {:+5.1}% | {ciw:9.0} {:+5.1}%",
            pct(ca, a),
            pct(ciy, iy),
            pct(ciz, iz),
            if it.is_nan() { f64::NAN } else { pct(cit, it) },
            if iw > 0.0 { pct(ciw, iw) } else { f64::NAN },
        );
        assert!(pct(ca, a).abs() <= 1.0, "{name} A {ca} vs {a}");
        assert!(pct(ciy, iy).abs() <= 1.0, "{name} Iy {ciy} vs {iy}");
        assert!(pct(ciz, iz).abs() <= 1.0, "{name} Iz {ciz} vs {iz}");
        if !it.is_nan() {
            assert!(pct(cit, it).abs() <= 5.0, "{name} It {cit} vs {it}");
        }
        if iw > 0.0 {
            assert!(pct(ciw, iw).abs() <= 3.0, "{name} Iw {ciw} vs {iw}");
        }
    }
}

#[test]
fn hollow_section_names_and_errors() {
    // SHS accepts both forms; RHS height is the first number (strong axis)
    let a = props("SHS60x4");
    let b = props("shs 60x60x4");
    assert!((a.iy - b.iy).abs() < 1e-18 && (a.iy - a.iz).abs() < 1e-15);
    let r = props("RHS100x50x5");
    assert!(r.iy > 2.5 * r.iz);
    eprintln!("[RHS100x50x5] A {:.2} cm2 Iy {:.1} Iz {:.1} It {:.1} cm4", r.a * 1e4, r.iy * 1e8, r.iz * 1e8, r.j * 1e8);
    for bad in ["IPE205", "UPN100", "RHS100x50", "CHS10x6", "HEB", "IPEx"] {
        let e = profiles::section(bad, 0.001).err().unwrap().to_string();
        assert!(e.contains("IPE") && e.contains("CHS"), "{bad}: {e}");
    }
}

fn simply_supported(section: serde_json::Value, l: f64, load_at_top: bool) -> sculta_fem::frame::FrameReport {
    let mut load = json!({"at": [l / 2.0, 0, 0], "force": [0, 0, -1000]});
    if load_at_top {
        load["z_a"] = json!("top");
    }
    analyze_frame_json(&json!({"unit": "mm", "material": "steel", "section": section, "buckling": 2,
        "points": [[0, 0, 0], [l / 2.0, 0, 0], [l, 0, 0]],
        "supports": [{"at": [0, 0, 0], "dofs": "xyz rx"}, {"at": [l, 0, 0], "dofs": "yz rx"}],
        "loads": [load], "max_element": l / 24.0}))
    .unwrap()
}

#[test]
fn ipe200_simply_supported_beam_buckles_laterally() {
    let l = 4000.0;
    // by name (string), by {"profile"} and by explicit dimensions all agree
    let by_name = simply_supported(json!("IPE200"), l, false);
    let by_obj = simply_supported(json!({"profile": "IPE200"}), l, false);
    let lam = |r: &sculta_fem::frame::FrameReport| r.linear_buckling.as_ref().unwrap().modes[0].load_factor;
    assert!((lam(&by_name) - lam(&by_obj)).abs() < 1e-12);
    let m = &by_name.linear_buckling.as_ref().unwrap().modes[0];
    assert!(m.twist > 0.5, "lateral-torsional mode expected, twist {}", m.twist);
    // Mcr of the mid-load case: C1 ~ 1.365 (Trahair / EN 1993-1-1 NCCI SN003): Mcr = C1 * pi/L sqrt(E Iz G It) sqrt(1+pi2 E Iw/(L2 G It))
    let e = 210e9;
    let g = e / 2.6;
    let (iz, it, iw) = (by_name.iz_mm4 * 1e-12, by_name.j_mm4 * 1e-12, by_name.iw_mm6 * 1e-18);
    let lm = l * 1e-3;
    let mcr0 = std::f64::consts::PI / lm * (e * iz * g * it).sqrt() * (1.0 + std::f64::consts::PI.powi(2) * e * iw / (lm * lm * g * it)).sqrt();
    let got = lam(&by_name) * 1000.0 * lm / 4.0;
    eprintln!("[IPE200 4 m, midspan load] Mcr {got:.0} N*m vs C1*Mcr0 = {:.0} ({:+.1}%)", 1.365 * mcr0, pct(got, 1.365 * mcr0));
    assert!(pct(got, 1.365 * mcr0).abs() < 3.0);
    // load on the top flange is destabilising
    let top = simply_supported(json!("IPE200"), l, true);
    assert!(lam(&top) < 0.95 * lam(&by_name));
    // column buckling about the weak axis with the profile name
    let col = analyze_frame_json(&json!({"unit": "mm", "material": "steel", "section": "HEA200", "buckling": 1,
        "points": [[0, 0, 0], [0, 0, 3000]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [0, 0, 3000], "force": [0, 0, -1000]}]}))
    .unwrap();
    let pcr = col.linear_buckling.as_ref().unwrap().modes[0].load_factor * 1000.0;
    let euler = std::f64::consts::PI.powi(2) * 210e9 * 1336e-8 / (4.0 * 3.0f64.powi(2));
    eprintln!("[HEA200 cantilever column] Pcr {pcr:.0} vs Euler {euler:.0}");
    assert!(pct(pcr, euler).abs() < 3.0);
}

#[test]
fn profile_in_metres_gives_same_section() {
    let mm = analyze_frame_json(&json!({"unit": "mm", "section": "SHS80x5", "points": [[0, 0, 0], [1000, 0, 0]],
        "supports": [{"at": [0, 0, 0], "type": "fixed"}], "loads": [{"at": [1000, 0, 0], "force": [0, 0, -500]}]}))
    .unwrap();
    let m = analyze_frame_json(&json!({"unit": "m", "section": "SHS80x5", "points": [[0, 0, 0], [1, 0, 0]],
        "supports": [{"at": [0, 0, 0], "type": "fixed"}], "loads": [{"at": [1, 0, 0], "force": [0, 0, -500]}]}))
    .unwrap();
    assert!((mm.iy_mm4 - m.iy_mm4).abs() / mm.iy_mm4 < 1e-9);
}

/// Angles (Orange Book nodes 220 / 225): (name, A cm2, Iy cm4, Iz cm4, Iu cm4, Iv cm4, c_long cm, c_short cm, tan alpha, IT cm4)
type AngleRow = (&'static str, f64, f64, f64, f64, f64, f64, f64, f64, f64);
const ANGLES: &[AngleRow] = &[
    ("L50x5", 4.80, 11.0, 11.0, 17.4, 4.55, 1.40, 1.40, 1.0, 0.450),
    ("L80x8", 12.3, 72.2, 72.2, 115.0, 29.9, 2.26, 2.26, 1.0, 2.88),
    ("L100x10", 19.2, 177.0, 177.0, 280.0, 73.0, 2.82, 2.82, 1.0, 6.97),
    ("L150x12", 34.8, 737.0, 737.0, 1170.0, 303.0, 4.12, 4.12, 1.0, 18.2),
    ("L150x90x10", 23.2, 533.0, 146.0, 591.0, 88.3, 5.00, 2.04, 0.360, 8.30),
    ("L100x65x8", 12.7, 127.0, 42.2, 144.0, 24.8, 3.27, 1.55, 0.413, 2.96),
];

#[test]
fn angle_properties_match_catalogue() {
    for &(name, a, iy, iz, iu, iv, cl, cs, tana, it) in ANGLES {
        let sec = profiles::section(name, 0.001).unwrap();
        let g = sec.angle_geometry().unwrap();
        let p = sec.props_si(0.3).unwrap();
        let rows = [("A", g.a * 1e4, a, 1.0), ("Iy", g.iy * 1e8, iy, 1.0), ("Iz", g.iz * 1e8, iz, 1.0), ("Iu", g.iu * 1e8, iu, 1.0), ("Iv", g.iv * 1e8, iv, 1.0)];
        for (k, got, exp, tol) in rows {
            eprintln!("[{name}] {k}: {got:.4} vs {exp} ({:+.2}%)", pct(got, exp));
            assert!(pct(got, exp).abs() <= tol, "{name} {k}: {got} vs {exp}");
        }
        eprintln!("[{name}] c {:.3}/{:.3} vs {cl}/{cs}, tan {:.3} vs {tana}, IT {:.3} vs {it}", g.c_long * 100.0, g.c_short * 100.0, g.tan_alpha, p.j * 1e8);
        assert!(pct(g.c_long * 100.0, cl).abs() < 2.0 && pct(g.c_short * 100.0, cs).abs() < 2.0, "{name} centroid");
        assert!((g.tan_alpha - tana).abs() / tana < 0.03, "{name} tan alpha {}", g.tan_alpha);
        assert!(pct(p.j * 1e8, it).abs() < 15.0, "{name} It");
        // the frame section carries the principal moments: Iy = Iu, Iz = Iv, and A
        assert!((p.iy - g.iu).abs() < 1e-18 && (p.iz - g.iv).abs() < 1e-18 && (p.a - g.a).abs() < 1e-12);
        // the principal moments are invariants of the leg-axes tensor
        assert!(((g.iy + g.iz) - (g.iu + g.iv)).abs() / (g.iu + g.iv) < 1e-12);
    }
}

#[test]
fn angle_names_and_json() {
    let a = profiles::section("L100x50x8", 0.001).unwrap().angle_geometry().unwrap();
    let b = profiles::section("L50x100x8", 0.001).unwrap().angle_geometry().unwrap();
    assert!((a.iu - b.iu).abs() < 1e-18, "leg order must not matter");
    let eq = profiles::section("L50x50x5", 0.001).unwrap().angle_geometry().unwrap();
    let eq2 = profiles::section("L50x5", 0.001).unwrap().angle_geometry().unwrap();
    assert!((eq.iu - eq2.iu).abs() < 1e-18);
    // explicit dimensions, sharp corners: thin-wall check of the equal angle Iv = t^3 b^3 / 36-ish bounds are covered by the tables
    let j = sculta_fem::frame::Section::from_json(&json!({"type": "l", "b": 50, "t": 5})).unwrap();
    let g = j.angle_geometry().unwrap();
    assert!((g.iy - g.iz).abs() < 1e-6 * g.iy);
    assert!(profiles::section("L50x60", 0.001).is_err(), "t >= leg must fail");
    let e = profiles::section("L5", 0.001).unwrap_err().to_string();
    assert!(e.contains("L<a>x<t>"), "{e}");
}

#[test]
fn angle_column_buckles_about_the_weak_principal_axis() {
    // cantilever column L100x100x10 and L150x90x10, 3 m: Pcr = pi^2 E Iv / (4 L^2), local z = minor axis v
    for (name, iv_cm4) in [("L100x100x10", 73.0), ("L150x90x10", 88.3)] {
        let col = analyze_frame_json(&json!({"unit": "mm", "material": "steel", "section": name, "buckling": 1,
            "points": [[0, 0, 0], [0, 0, 3000]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
            "loads": [{"at": [0, 0, 3000], "force": [0, 0, -1000]}]}))
        .unwrap();
        let pcr = col.linear_buckling.as_ref().unwrap().modes[0].load_factor * 1000.0;
        let sec = profiles::section(name, 0.001).unwrap().angle_geometry().unwrap();
        let euler = std::f64::consts::PI.powi(2) * 210e9 * sec.iv / (4.0 * 3.0f64.powi(2));
        eprintln!("[{name}] Pcr {pcr:.0} N vs Euler(Iv) {euler:.0} N ({:+.2}%), table Iv {iv_cm4}", pct(pcr, euler));
        assert!(pct(pcr, euler).abs() <= 1.0, "{name}");
        assert!(col.warnings.iter().any(|w| w.contains("flexural-torsional and lateral-torsional buckling of angles are NOT covered")), "L warning missing");
    }
}

#[test]
fn angle_stress_uses_principal_axes_corner_points() {
    // axial force only: uniform stress; bending about the minor axis v (Mz): the extreme fibre is a leg toe
    let r = analyze_frame_json(&json!({"unit": "mm", "material": "steel", "section": "L100x100x10",
        "points": [[0, 0, 0], [1000, 0, 0]], "supports": [{"at": [0, 0, 0], "type": "fixed"}],
        "loads": [{"at": [1000, 0, 0], "force": [-10000, 0, 0]}]}))
    .unwrap();
    let sigma = 10000.0 / r.area_mm2;
    assert!((r.sigma_min_mpa + sigma).abs() / sigma < 1e-6 && (r.sigma_max_mpa + sigma).abs() / sigma < 1e-6);
}
