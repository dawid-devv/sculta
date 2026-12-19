//! Robustness sweep: varied real Sculta parts with sensible supports and loads. Each case must either solve
//! (converged, finite numbers, small equilibrium error) or fail with a clean, actionable `FemError`; none may
//! panic, and each must finish within 15 s. Prints a table row per part (`cargo test --release -- --nocapture`).

use sculta_fem::{analyze_script, AxisFix, ElemKind, FemOptions, Load};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::time::Instant;

struct Case {
    name: &'static str,
    code: &'static str,
    opts: FemOptions,
}

fn base(fix: &str, load: &str, force: [f64; 3]) -> FemOptions {
    FemOptions { fix: fix.into(), load: load.into(), force, ..FemOptions::default() }
}

fn cases() -> Vec<Case> {
    let v = vec![
    // Involute spur gear: bore fixed, tangential torque on the teeth.
    Case {
        name: "gear z20 m2 bore5",
        code: "units(\"mm\")\ngear1 = gear(20, module=2, h=10, bore=5)\n",
        opts: FemOptions {
            loads: vec![Load::parse_torque("r>18:0,0,5").expect("valid load spec")],
            ..base("r<6", "", [0.0; 3])
        },
    },
    // Hex bolt with helical thread: head underside fixed, tension on the shank end.
    Case {
        name: "threaded hex bolt",
        code: "units(\"mm\")\n_head = cyl(7, 4, segs=6, z0=0)\n_shank = thread(3.2, 4.2, 1.6, 6) | align_z0(3.8)\nbolt = _head | add(_shank)\n",
        opts: base("z<0.1", "z>13.2", [0.0, 0.0, 2000.0]),
    },
    // Thin-walled beveled enclosure, open top; side wall pressed in.
    Case {
        name: "enclosure shell 1.5",
        code: "units(\"mm\")\nenc = box(60, 40, 25, z0=0) | bevel(vertical, 4, segs=3) | shell(1.5, open_top=true)\n",
        opts: FemOptions {
            loads: vec![Load::parse_pressure("max_x:0.02").expect("valid load spec")],
            ..base("bottom", "", [0.0; 3])
        },
    },
    // Mug: shell body + arc-tube handle, handle loaded downwards, base fixed.
    Case {
        name: "mug shell + arc_tube",
        code: "units(\"mm\")\n_body = cyl(25, 50, segs=32, z0=0) | shell(3, open_top=true)\n_handle = arc_tube(center=(24, 0, 25), rx=13, rz=14, start=-85, end=85, r=3.2)\nmug = _body | add(_handle)\n",
        opts: base("z<0.1", "x>30", [0.0, 0.0, -20.0]),
    },
    // Flange with a central bore and four batch-cut bolt holes: hole walls clamped, bore pressurised.
    Case {
        name: "flange batch holes",
        code: "units(\"mm\")\nflange = box(100, 50, 10)\n  | cut(cyl(12, 25))\n  | cut(cyl(3, 25), at=[(-35,-15,0), (-35,15,0), (35,-15,0), (35,15,0)])\n",
        opts: FemOptions {
            loads: vec![Load::parse_pressure("r<13:5").expect("valid load spec")],
            ..base("x>28&x<42|x<-28&x>-42", "", [0.0; 3])
        },
    },
    // Revolved pulley, bottom bore ring fixed, torque on the rim.
    Case {
        name: "revolve pulley",
        code: "units(\"mm\")\npulley = revolve([(0,0), (5,0), (25,0), (25,6), (12,6), (12,14), (25,14), (25,20), (5,20), (0,20)], segs=48)\n",
        opts: FemOptions {
            loads: vec![Load::parse_torque("r>24:0,0,20").expect("valid load spec")],
            ..base("bottom", "", [0.0; 3])
        },
    },
    // Loft from a square to a smaller rotated square, base fixed, top loaded sideways.
    Case {
        name: "loft square taper",
        code: "units(\"mm\")\npart = loft([(0, [(-10,-10),(10,-10),(10,10),(-10,10)]), (15, [(-8,-8),(8,-8),(8,8),(-8,8)]), (30, [(-5,-5),(5,-5),(5,5),(-5,5)])])\n",
        opts: base("bottom", "top", [100.0, 0.0, 0.0]),
    },
    // L-bracket built with add(): vertical leg fixed to the wall, load on the tip of the base leg.
    Case {
        name: "L-bracket add",
        code: "units(\"mm\")\nbracket = box(60, 20, 5, z0=0) | add(box(5, 20, 40, z0=0) | move(-27.5, 0, 0))\n",
        opts: base("min_x", "max_x", [0.0, 0.0, -200.0]),
    },
    // Shaft-like axis fixity through the public API.
    Case {
        name: "revolve bar fix_axes",
        code: "units(\"mm\")\nbar = revolve([(0,0), (2,0), (10,0), (10,4), (10,10), (10,24), (10,36), (10,40), (10,46), (10,50), (2,50), (0,50)], segs=32)\n",
        opts: FemOptions {
            fix: String::new(),
            fix_axes: vec![AxisFix::parse("r>9&z>3&z<11:r").expect("valid axis-fix spec"), AxisFix::parse("r<2&z<1:z").expect("valid axis-fix spec")],
            loads: vec![Load::parse_torque("r<11&z>49:0,0,10").expect("valid load spec"), Load::parse_torque("r>9&z>39&z<47:0,0,-10").expect("valid load spec")],
            ..base("", "r>9&z>20&z<40&x>1", [-300.0, 0.0, 0.0])
        },
    },
    ];
    v
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow; run with --release")]
fn varied_parts_solve_or_fail_cleanly() {
    let mut rows = Vec::new();
    let mut failures = Vec::new();
    for c in cases() {
        let t = Instant::now();
        let res = catch_unwind(AssertUnwindSafe(|| analyze_script(c.code, None, &c.opts)));
        let ms = t.elapsed().as_secs_f64() * 1e3;
        let res = match res {
            Ok(r) => r,
            Err(_) => {
                failures.push(format!("{}: PANIC", c.name));
                continue;
            }
        };
        match res {
            Ok((_, sol)) => {
                let r = &sol.report;
                rows.push(format!(
                    "| {} | {} | {} | {:.0} ms | {:.3} | {} |",
                    c.name,
                    r.cells,
                    r.iterations,
                    ms,
                    r.safety_factor,
                    if r.warnings.is_empty() { "-".to_string() } else { r.warnings.join(" / ") }
                ));
                let finite = [r.umax_mm, r.vm_p99_mpa, r.vm_max_mpa, r.vm_surf_p99_mpa, r.vm_surf_max_mpa, r.safety_factor, r.equilibrium_error]
                    .iter()
                    .all(|x| x.is_finite());
                if !(r.converged && finite && r.equilibrium_error < 1e-4) {
                    failures.push(format!("{}: converged={} finite={} eq_err={:e}\n{}", c.name, r.converged, finite, r.equilibrium_error, r.summary()));
                }
            }
            Err(e) => {
                let msg = e.to_string();
                rows.push(format!("| {} | - | - | {:.0} ms | ERR | {} |", c.name, ms, msg));
                // Every part in this list is valid and well supported: an error means a regression
                // (hostile inputs that must fail cleanly are covered by tests/loads.rs and tests/mcp.rs).
                failures.push(format!("{}: unexpected error: {msg}", c.name));
            }
        }
        if ms > 15_000.0 {
            failures.push(format!("{}: {:.1} s > 15 s", c.name, ms / 1e3));
        }
    }
    eprintln!("| part | cells | it | time | SF | warnings |\n|---|---|---|---|---|---|");
    for r in &rows {
        eprintln!("{r}");
    }
    assert!(failures.is_empty(), "robustness failures:\n{}", failures.join("\n"));
}

/// The same parts with `elem: tet10`: no panic; each case solves (finite numbers, converged, small equilibrium
/// error) or fails with a clean `FemError`. Time and element counts are printed against the voxel run.
#[test]
#[cfg_attr(debug_assertions, ignore = "slow; run with --release")]
fn varied_parts_tet10_solve_or_fail_cleanly() {
    let mut rows = Vec::new();
    let mut failures = Vec::new();
    for c in cases() {
        let mut o = c.opts.clone();
        let t = Instant::now();
        let vox = analyze_script(c.code, None, &o).map(|(_, s)| (s.report.cells, s.report.safety_factor, s.report.umax_mm, s.report.solve_ms));
        let t_vox = t.elapsed().as_secs_f64() * 1e3;
        o.elem = ElemKind::Tet10;
        let t = Instant::now();
        let res = catch_unwind(AssertUnwindSafe(|| analyze_script(c.code, None, &o)));
        let ms = t.elapsed().as_secs_f64() * 1e3;
        let Ok(res) = res else {
            failures.push(format!("{}: PANIC", c.name));
            continue;
        };
        let (vc, vsf, vu) = vox.map(|v| (v.0, v.1, v.2)).unwrap_or((0, f64::NAN, f64::NAN));
        match res {
            Ok((_, sol)) => {
                let r = &sol.report;
                rows.push(format!(
                    "| {} | {} / {} | {} | {:.0} / {:.0} ms | {:.2} / {:.2} | {:.4} / {:.4} | {} |",
                    c.name,
                    vc,
                    r.cells,
                    r.iterations,
                    t_vox,
                    ms,
                    vsf,
                    r.safety_factor,
                    vu,
                    r.umax_mm,
                    if r.warnings.is_empty() { "-".to_string() } else { r.warnings.join(" / ") }
                ));
                let finite = [r.umax_mm, r.vm_p99_mpa, r.vm_max_mpa, r.vm_surf_p99_mpa, r.vm_surf_max_mpa, r.safety_factor, r.equilibrium_error]
                    .iter()
                    .all(|x| x.is_finite());
                if !(finite && r.equilibrium_error < 1e-3) {
                    failures.push(format!("{}: converged={} finite={} eq_err={:e}\n{}", c.name, r.converged, finite, r.equilibrium_error, r.summary()));
                }
            }
            Err(e) => rows.push(format!("| {} | {} / - | - | {:.0} / {:.0} ms | error | {} |", c.name, vc, t_vox, ms, e)),
        }
    }
    eprintln!("| part | elems vox / tet | tet it | time vox / tet | SF vox / tet | u_max vox / tet | warnings |\n|---|---|---|---|---|---|---|");
    for r in &rows {
        eprintln!("{r}");
    }
    assert!(failures.is_empty(), "tet10 robustness failures:\n{}", failures.join("\n"));
}

#[test]
fn thin_walls_get_a_fine_automatic_voxel() {
    let code = "units(\"mm\")\nenc = box(60, 40, 25, z0=0) | bevel(vertical, 4, segs=3) | shell(1.5, open_top=true)\n";
    let opts = FemOptions {
        loads: vec![Load::parse_pressure("max_x:0.02").unwrap()],
        ..base("bottom", "", [0.0; 3])
    };
    let (_, sol) = analyze_script(code, None, &opts).unwrap();
    let r = &sol.report;
    eprintln!("[thin] enclosure h={:.3} cells={} vol ratio {:.3} SF {:.1}", r.h, r.cells, r.voxel_volume_ratio, r.safety_factor);
    // 1.5 mm walls want h <= 0.5 mm; the 60k-cell budget stops at h = 0.55 (2.7 cells through the wall).
    // Before: h = 4.2 mm, 252 cells, +79 % volume, a meaningless SF of 1406.
    assert!(r.h <= 0.6 && r.cells > 20_000, "h = {}, cells {}", r.h, r.cells);
    assert!((r.voxel_volume_ratio - 1.0).abs() < 0.15, "ratio {}", r.voxel_volume_ratio);
    assert!(!r.warnings.iter().any(|w| w.contains("thin walls")), "{:?}", r.warnings);

    // A budget too small for the walls must say so and recommend a voxel.
    let tight = FemOptions { max_cells: 3_000, ..opts };
    let (_, sol) = analyze_script(code, None, &tight).unwrap();
    let w = sol.report.warnings.iter().find(|w| w.contains("thin walls")).expect("thin-wall warning");
    assert!(w.contains("Recommended voxel") && w.contains("max_cells"), "{w}");
}

#[test]
fn directional_tags_that_span_the_part_are_flagged() {
    let code = "units(\"mm\")\n_head = cyl(7, 4, segs=6, z0=0)\n_shank = thread(3.2, 4.2, 1.6, 6) | align_z0(3.8)\nbolt = _head | add(_shank)\n";
    let o = FemOptions { voxel: Some(0.6), ..base("bottom", "z>13.2", [0.0, 0.0, 100.0]) };
    let (_, sol) = analyze_script(code, None, &o).unwrap();
    assert!(sol.report.warnings.iter().any(|w| w.contains("select every face by normal")), "{:?}", sol.report.warnings);
}
