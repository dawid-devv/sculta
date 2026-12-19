//! Thermal (initial strain `alpha dT`) load gates for the solid element forms, frames and shells.
//! `cargo test -p sculta-fem --release --test thermal -- --nocapture`

use sculta_core::math::Vec3;
use sculta_fem::frame::analyze_frame_json;
use sculta_fem::shell::solve_shell_json;
use sculta_fem::{analyze_script, AxisFix, ElemKind, FemOptions, FemSolution, Load};
use serde_json::json;

const E: f64 = 210e9;
const ALPHA: f64 = 12e-6;
const NU: f64 = 0.3;

fn solve(script: &str, axes: &[&str], loads: Vec<Load>, h: f64, elem: ElemKind) -> FemSolution {
    let o = FemOptions {
        fix: String::new(),
        fix_axes: axes.iter().map(|a| AxisFix::parse(a).expect("axis fix")).collect(),
        loads,
        voxel: Some(h),
        elem,
        ..FemOptions::default()
    };
    analyze_script(script, None, &o).expect("analysis").1
}

fn uniform(dt: f64) -> Load {
    Load::Thermal { dt, grad: [0.0; 3], at: [0.0; 3], radial: 0.0 }
}

fn pct(got: f64, want: f64) -> f64 {
    100.0 * (got - want) / want
}

fn elems() -> [ElemKind; 2] {
    [ElemKind::Voxel, ElemKind::Tet10]
}

#[test]
fn free_cube_expands_stress_free() {
    for elem in elems() {
        let sol = solve("units(\"mm\")\nc = box(20, 20, 20)\n", &["min_x:x", "min_y:y", "min_z:z"], vec![uniform(100.0)], 2.5, elem);
        let want_mm = 3f64.sqrt() * ALPHA * 100.0 * 20.0;
        let r = &sol.report;
        eprintln!("[free cube {elem:?}] umax {:.5} mm vs {want_mm:.5} ({:+.3}%), vm max {:.2e} MPa, eq {:.1e}", r.umax_mm, pct(r.umax_mm, want_mm), r.vm_max_mpa, r.equilibrium_error);
        assert!((r.umax_mm - want_mm).abs() < 0.005 * want_mm, "{elem:?}: umax {}", r.umax_mm);
        let sref = E * ALPHA * 100.0 / (1.0 - 2.0 * NU);
        assert!(r.vm_max_mpa * 1e6 < 1e-4 * sref, "{elem:?}: stress {} MPa in a free cube", r.vm_max_mpa);
    }
}

#[test]
fn clamped_bar_carries_minus_e_alpha_dt() {
    let want = -E * ALPHA * 50.0 / 1e6; // -126 MPa
    for elem in elems() {
        let sol = solve("units(\"mm\")\nb = box(100, 10, 10)\n", &["min_x|max_x:x", "min_y:y", "min_z:z"], vec![uniform(50.0)], 2.5, elem);
        let s = sol.stress_at(Vec3::new(0.0, 0.0, 0.0)).expect("centre stress")[0] / 1e6;
        eprintln!("[clamped bar {elem:?}] sigma_x {s:.3} MPa vs {want:.3} ({:+.3}%), eq {:.1e}", pct(s, want), sol.report.equilibrium_error);
        assert!((s - want).abs() < 0.01 * want.abs(), "{elem:?}: {s}");
        assert!(sol.report.equilibrium_error < 1e-6);
    }
}

/// Long solid cylinder, T = k r, symmetry plane at the bottom: generalised plane strain,
/// sigma_z(r) = E alpha k / (1 - nu) (2R/3 - r) (axial stress, free ends far away).
#[test]
fn radial_gradient_cylinder_axial_stress() {
    let (r_mm, k) = (10.0, 5.0); // K per mm
    let want = |r: f64| E * ALPHA * k * 1e3 / (1.0 - NU) * (2.0 * r_mm / 3.0 - r) * 1e-3 / 1e6;
    for elem in elems() {
        let h = if elem == ElemKind::Voxel { 0.75 } else { 1.2 };
        let load = Load::Thermal { dt: 0.0, grad: [0.0; 3], at: [0.0; 3], radial: k };
        let sol = solve("units(\"mm\")\nc = revolve([(0,-30),(1.5,-30),(10,-30),(10,30),(0,30)], segs=96)\n", &["z<-29.9:z", "z<-29.9&r<1.6:xy"], vec![load], h, elem);
        let s0 = sol.stress_at(Vec3::new(0.0, 0.0, -28.5)).expect("axis")[2] / 1e6;
        eprintln!("[cylinder {elem:?}] sigma_z(0) {s0:.2} MPa vs {:.2} ({:+.2}%), eq {:.1e}", want(0.0), pct(s0, want(0.0)), sol.report.equilibrium_error);
        let tol = if elem == ElemKind::Voxel { 0.03 } else { 0.06 };
        assert!((s0 - want(0.0)).abs() < tol * want(0.0), "{elem:?}: {s0}");
    }
}

fn beam_json(extra: serde_json::Value) -> serde_json::Value {
    let mut v = json!({"unit": "mm", "material": "steel", "section": {"type": "rect", "b": 10, "h": 20},
        "points": [[0,0,0],[200,0,0]], "supports": [{"at": [0,0,0], "type": "fixed"}], "shear": false});
    v.as_object_mut().expect("object").extend(extra.as_object().expect("object").clone());
    v
}

#[test]
fn frame_gradient_beam_curvature() {
    // cantilever, top 40 K hotter than bottom: free curvature alpha dT / h, tip drops by alpha dT L^2 / (2 h)
    let r = analyze_frame_json(&beam_json(json!({"thermal": [{"dt_z": 40.0}]}))).expect("frame");
    let want = ALPHA * 40.0 * 200.0f64.powi(2) / (2.0 * 20.0);
    eprintln!("[frame gradient] u_max {:.5} mm vs {want:.5}", r.umax_mm);
    assert!((r.umax_mm - want).abs() < 1e-4 * want, "{}", r.umax_mm);
    // top (+z) face hotter -> dome: the free tip drops (-z), same sign as the shell (+n face hotter -> w < 0)
    // sign probe: a tip load P = 3 E I / L^3 (1 mm drop) adds to the thermal drop only if both go down (-z)
    let ei = E * 1e-6 * 10.0 * 20.0f64.powi(3) / 12.0; // N mm^2
    let p = 3.0 * ei / 200.0f64.powi(3);
    let both = analyze_frame_json(&beam_json(json!({"thermal": [{"dt_z": 40.0}], "loads": [{"at": [200, 0, 0], "force": [0, 0, -p]}]}))).expect("frame");
    assert!((both.umax_mm - (1.0 + want)).abs() < 1e-3, "thermal and load must add up, got {}", both.umax_mm);
    // stress free (no restraint)
    assert!(r.vm_max_mpa < 1e-6, "{}", r.vm_max_mpa);
}

#[test]
fn frame_clamped_both_ends_carries_minus_e_alpha_dt() {
    let v = beam_json(json!({"delta_t": 50.0, "supports": [{"at": [0,0,0], "type": "fixed"}, {"at": [200,0,0], "type": "fixed"}]}));
    let r = analyze_frame_json(&v).expect("frame");
    let want = E * ALPHA * 50.0 / 1e6;
    eprintln!("[frame bar] sigma_min {:.3} vs -{want:.3}", r.sigma_min_mpa);
    assert!((r.sigma_min_mpa + want).abs() < 1e-3 * want);
    // gradient restrained at both ends: M = E I alpha dT / h on the whole beam, sigma = E alpha dT / 2 at the fibres
    let v = beam_json(json!({"thermal": [{"dt_z": 40.0}], "supports": [{"at": [0,0,0], "type": "fixed"}, {"at": [200,0,0], "type": "fixed"}]}));
    let r = analyze_frame_json(&v).expect("frame");
    let want = E * ALPHA * 40.0 / 2.0 / 1e6;
    assert!((r.sigma_max_mpa - want).abs() < 1e-3 * want, "{} vs {want}", r.sigma_max_mpa);
}

fn plate(extra: serde_json::Value, clamp_all: bool) -> serde_json::Value {
    let (nx, ny, l) = (8usize, 8usize, 0.1);
    let mut nodes = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            nodes.push([i as f64 * l / nx as f64, j as f64 * l / ny as f64, 0.0]);
        }
    }
    let mut quads = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let a = j * (nx + 1) + i;
            quads.push(json!({"n": [a, a + 1, a + nx + 2, a + nx + 1], "t": 0.002}));
        }
    }
    let mut supports = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            if clamp_all && (i == 0 || j == 0 || i == nx || j == ny) {
                supports.push(json!({"node": j * (nx + 1) + i}));
            } else if !clamp_all && i == 0 && j == 0 {
                supports.push(json!({"node": 0}));
            }
        }
    }
    let mut v = json!({"material": "steel", "nodes": nodes, "quads": quads, "supports": supports});
    v.as_object_mut().expect("object").extend(extra.as_object().expect("object").clone());
    v
}

#[test]
fn shell_free_plate_expands_and_bends_stress_free() {
    // statically determinate supports: free plate under dT and a through-thickness gradient
    let r = solve_shell_json(&plate(json!({"delta_t": 80.0, "delta_t_gradient": 30.0}), false).to_string()).expect("shell");
    let (l, t) = (0.1, 0.002);
    // far corner (x = L, y = L): in-plane expansion and the sagging of a doubly curved free plate
    let n = r.displacements.len() - 1;
    let ux = r.displacements[n][0];
    let want_ux = ALPHA * 80.0 * l;
    eprintln!("[shell free] ux {ux:.6e} vs {want_ux:.6e}, vm max {:.3e}", r.vm_max_mpa);
    assert!((ux - want_ux).abs() < 1e-3 * want_ux);
    assert!(r.vm_max_mpa < 1e-3, "free plate must be stress free: {}", r.vm_max_mpa);
    // the plate bends with curvature alpha dT_grad / t: w = -k (x^2 + y^2)/2 relative to the supports, magnitude check
    let k = ALPHA * 30.0 / t;
    // hotter +n face expands: dome, w = -k (x^2 + y^2) / 2 -> corner (L, L): -k L^2
    let w = r.displacements[n][2];
    eprintln!("[shell free] w_corner {w:.6e} vs {:.6e}", -k * l * l);
    assert!((w + k * l * l).abs() < 0.01 * k * l * l, "w = {w}");
}

#[test]
fn shell_clamped_plate_membrane_stress() {
    // all edges clamped, uniform heating: sigma = -E alpha dT / (1 - nu) in the interior
    let r = solve_shell_json(&plate(json!({"delta_t": 50.0}), true).to_string()).expect("shell");
    let want = E * ALPHA * 50.0 / (1.0 - NU) / 1e6;
    let mid = r.elements[r.elements.len() / 2 + 4].vm_mid_mpa;
    eprintln!("[shell clamped] vm mid {mid:.3} vs {want:.3}");
    assert!((mid - want).abs() < 0.02 * want);
}

#[test]
fn thermal_spec_parses_and_rejects() {
    match Load::parse_thermal("40:1,0,0,0.5@10,0,0").expect("parse") {
        Load::Thermal { dt, grad, at, radial } => {
            assert_eq!((dt, grad, at, radial), (40.0, [1.0, 0.0, 0.0], [10.0, 0.0, 0.0], 0.5));
        }
        other => panic!("{other:?}"),
    }
    assert!(Load::parse_thermal("abc").is_err());
    assert!(Load::parse_thermal("1:2,3").is_err());
}

#[test]
fn cli_shell_and_mcp_accept_delta_t() {
    // CLI: clamped single quad, uniform heating -> compressive membrane stress E alpha dT / (1 - nu) = 180 MPa
    let spec = r#"{"material":"steel","nodes":[[0,0,0],[0.1,0,0],[0.1,0.1,0],[0,0.1,0]],
        "quads":[{"n":[0,1,2,3],"t":0.002}],"supports":[{"node":0,"fixed":[true,true,true,false,false,false]},{"node":1,"fixed":[true,true,true,false,false,false]},{"node":2,"fixed":[true,true,true,false,false,false]},{"node":3,"fixed":[true,true,true,false,false,false]}],"delta_t":50}"#;
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_sculta-fem")).args(["shell", spec, "--json"]).output().expect("spawn");
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).expect("json");
    let vm = v["vm_max_mpa"].as_f64().expect("vm");
    assert!((vm - 180.0).abs() < 1.0, "vm {vm}");

    // MCP: fem_frame with delta_t on a bar clamped at both ends
    let args = beam_json(json!({"delta_t": 50.0, "supports": [{"at": [0,0,0], "type": "fixed"}, {"at": [200,0,0], "type": "fixed"}]}));
    let req = json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_frame","arguments":args}});
    let line = sculta_fem::mcp::handle_jsonrpc_request_with_roots(&req.to_string(), &[]).expect("response");
    let resp: serde_json::Value = serde_json::from_str(&line).expect("json");
    assert_eq!(resp["result"]["isError"], false, "{resp}");
    assert!(resp["result"]["content"][0]["text"].as_str().expect("text").contains("126"), "{resp}");
}
