//! Load cases share one model: results equal separate single-case solves.

use sculta_fem::{analyze_cases, analyze_script, analyze_script_cases_with_roots, cases_summary, render_deformed_png, FemError, FemOptions, Load, LoadCase};

const BEAM: &str = "units(\"mm\")\nbeam = box(200, 20, 10)\n";

fn base() -> FemOptions {
    FemOptions { fix: "min_x".into(), voxel: Some(2.5), ..FemOptions::default() }
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-30)
}

#[test]
fn cases_match_single_solves() {
    let force = |f: [f64; 3]| LoadCase { name: String::new(), load: "max_x".into(), force: f, loads: vec![] };
    let mut o = base();
    o.cases = vec![
        LoadCase { name: "down".into(), ..force([0.0, 0.0, -100.0]) },
        LoadCase { name: "side".into(), ..force([0.0, 60.0, 0.0]) },
        LoadCase { name: String::new(), loads: vec![Load::parse_gravity("0,0,-9.81").unwrap()], ..LoadCase::default() },
    ];
    let (_, sols) = analyze_script_cases_with_roots(BEAM, None, &o, &[]).unwrap();
    assert_eq!(sols.len(), 3);
    assert_eq!(sols[2].report.case, "case3");

    let single = |f: Option<[f64; 3]>, grav: bool| {
        let mut s = base();
        if let Some(f) = f {
            s.load = "max_x".into();
            s.force = f;
        }
        if grav {
            s.loads.push(Load::parse_gravity("0,0,-9.81").unwrap());
        }
        analyze_script(BEAM, None, &s).unwrap().1
    };
    for (sol, want) in [(&sols[0], single(Some([0.0, 0.0, -100.0]), false)), (&sols[1], single(Some([0.0, 60.0, 0.0]), false)), (&sols[2], single(None, true))] {
        let (a, b) = (&sol.report, &want.report);
        eprintln!("[cases] {} SF {:.4} vs single {:.4}, u {:.6e} vs {:.6e}, it {}", a.case, a.safety_factor, b.safety_factor, a.umax_mm, b.umax_mm, a.iterations);
        assert!(a.converged && rel(a.umax_mm, b.umax_mm) < 1e-5 && rel(a.vm_p99_mpa, b.vm_p99_mpa) < 1e-5, "{}", a.case);
    }
    let text = cases_summary(&sols);
    eprintln!("{text}");
    assert!(text.lines().last().unwrap().starts_with("worst: down SF="), "{text}");
    assert_eq!(text.matches("\ncase ").count(), 3);
}

#[test]
fn common_loads_apply_to_every_case_and_errors_are_clear() {
    let mut o = base();
    o.loads.push(Load::parse_gravity("0,0,-9.81").unwrap());
    o.cases = vec![LoadCase { name: "a".into(), load: "max_x".into(), force: [0.0, 0.0, -50.0], loads: vec![] }, LoadCase { name: "b".into(), ..LoadCase::default() }];
    let (_, sols) = analyze_script_cases_with_roots(BEAM, None, &o, &[]).unwrap();
    assert!(sols[0].report.loads.len() == 2 && sols[1].report.loads.len() == 1);

    o.cases[1].name = "a".into();
    let e = analyze_script_cases_with_roots(BEAM, None, &o, &[]).err().expect("must fail");
    assert!(matches!(e, FemError::Input(ref m) if m.contains("duplicate")), "{e}");

    let mut o = base();
    o.cases = vec![LoadCase { name: "empty".into(), ..LoadCase::default() }];
    let e = analyze_script_cases_with_roots(BEAM, None, &o, &[]).err().expect("must fail");
    assert!(e.to_string().contains("has no loads"), "{e}");

    // single-case entry point refuses cases instead of silently dropping them
    let mut o = base();
    o.cases = vec![LoadCase { name: "x".into(), load: "max_x".into(), force: [0.0, 0.0, -1.0], loads: vec![] }];
    let e = analyze_script(BEAM, None, &o).err().expect("must fail");
    assert!(e.to_string().contains("analyze_cases"), "{e}");
    let _ = analyze_cases; // public API
}

#[test]
fn deformed_render_scales_to_five_percent_of_diagonal() {
    let mut o = base();
    o.load = "max_x".into();
    o.force = [0.0, 0.0, -100.0];
    let (mesh, sol) = analyze_script(BEAM, None, &o).unwrap();
    let (png, factor) = render_deformed_png(&mesh, &sol, 512, "iso", None).unwrap();
    assert!(png.starts_with(&[0x89, b'P', b'N', b'G']) && png.len() < 400_000);
    // diagonal of 200x20x10 = 201.2 mm; u_max = 0.76 mm -> factor = 0.05 * 201.2 / 0.76
    let want = 0.05 * (200.0f64.powi(2) + 20.0f64.powi(2) + 10.0f64.powi(2)).sqrt() / sol.report.umax_mm;
    eprintln!("[deformed] factor {factor:.2} (expected {want:.2})");
    assert!(rel(factor, want) < 1e-6);
    // interpolated displacement agrees with the nodal one at a node and is continuous between nodes
    let tip = sol.displacement_at(sculta_core::math::Vec3::new(100.0, 0.0, 0.0)).unwrap();
    let ip = sol.displacement_interp(sculta_core::math::Vec3::new(100.0, 0.0, 0.0));
    assert!(rel(ip[2], tip[2]) < 1e-9);
}
