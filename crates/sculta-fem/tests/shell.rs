//! Benchmark gates of the shell module (MITC4 quad + DSG3 triangle): plate theory, beam theory, Scordelis-Lo,
//! pinched cylinder, patch tests and rigid-body behaviour.

use sculta_fem::shell::{quad_stiffness, solve_shell, tri_stiffness, ShellInput, ShellResult};
use serde_json::{json, Value};
use std::f64::consts::PI;

const D2R: f64 = PI / 180.0;

fn solve(v: &Value) -> ShellResult {
    solve_shell(&ShellInput::from_json(&v.to_string()).expect("parse")).expect("solve")
}

/// Structured `(nx+1)*(ny+1)` grid of quads over `(nx, ny)` cells. `pos(i, j)` gives the node position.
fn grid(nx: usize, ny: usize, pos: impl Fn(usize, usize) -> [f64; 3]) -> (Vec<[f64; 3]>, Vec<[usize; 4]>) {
    let id = |i: usize, j: usize| j * (nx + 1) + i;
    let mut nodes = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            nodes.push(pos(i, j));
        }
    }
    let mut quads = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            quads.push([id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)]);
        }
    }
    (nodes, quads)
}

fn quads_json(quads: &[[usize; 4]], t: f64, p: f64) -> Value {
    Value::Array(quads.iter().map(|q| json!({"n": q, "t": t, "pressure": p})).collect())
}

fn sup(node: usize, fixed: [bool; 6]) -> Value {
    json!({"node": node, "fixed": fixed})
}

// ---------------------------------------------------------------------------------------------------------------
// Navier series for a simply supported rectangular plate

fn navier(a: f64, p: f64, d: f64, nu: f64, x: f64, y: f64) -> (f64, f64, f64) {
    let (mut w, mut mx, mut my) = (0.0, 0.0, 0.0);
    for m in (1..200).step_by(2) {
        for n in (1..200).step_by(2) {
            let (m, n) = (m as f64, n as f64);
            let s = (m * PI * x / a).sin() * (n * PI * y / a).sin();
            let q = (m * m + n * n) / (a * a);
            w += 16.0 * p / (PI.powi(6) * d * m * n * q * q) * s;
            mx += 16.0 * p * (m * m + nu * n * n) / (a * a) / (PI.powi(4) * m * n * q * q) * s;
            my += 16.0 * p * (n * n + nu * m * m) / (a * a) / (PI.powi(4) * m * n * q * q) * s;
        }
    }
    (w, mx, my)
}

fn square_plate(n: usize, a: f64, t: f64, p: f64, clamped: bool, tris: bool) -> Value {
    let h = a / n as f64;
    let (nodes, quads) = grid(n, n, |i, j| [i as f64 * h, j as f64 * h, 0.0]);
    let id = |i: usize, j: usize| j * (n + 1) + i;
    let mut supports = Vec::new();
    for j in 0..=n {
        for i in 0..=n {
            if i == 0 || j == 0 || i == n || j == n {
                if clamped {
                    supports.push(sup(id(i, j), [true; 6]));
                } else {
                    supports.push(sup(id(i, j), [false, false, true, false, false, false]));
                }
            }
        }
    }
    if !clamped {
        supports.push(sup(id(0, 0), [true, true, false, false, false, false]));
        supports.push(sup(id(n, 0), [false, true, false, false, false, false]));
    }
    let mut v = json!({"e_gpa": 200.0, "nu": 0.3, "nodes": nodes, "supports": supports});
    if tris {
        let tr: Vec<Value> = quads
            .iter()
            .flat_map(|q| [json!({"n": [q[0], q[1], q[2]], "t": t, "pressure": p}), json!({"n": [q[0], q[2], q[3]], "t": t, "pressure": p})])
            .collect();
        v["tris"] = Value::Array(tr);
    } else {
        v["quads"] = quads_json(&quads, t, p);
    }
    v
}

fn plate_d(t: f64) -> f64 {
    200e9 * t.powi(3) / (12.0 * (1.0 - 0.09))
}

#[test]
fn simply_supported_plate_navier() {
    let (a, t, p, n) = (1.0, 0.01, 1000.0, 16);
    let r = solve(&square_plate(n, a, t, p, false, false));
    let c = (n / 2) * (n + 1) + n / 2;
    let (w, mx, my) = navier(a, p, plate_d(t), 0.3, a / 2.0, a / 2.0);
    let wc = r.displacements[c][2];
    println!("SS plate: w={wc:.6e} ref={w:.6e} ({:+.3}%)", 100.0 * (wc / w - 1.0));
    assert!((wc / w - 1.0).abs() < 0.02, "center deflection {wc} vs {w}");
    let nm = r.nodal_moment[c];
    println!("SS plate: Mx={:.4} My={:.4} ref={mx:.4} {my:.4}", nm[0], nm[1]);
    assert!((nm[0] / mx - 1.0).abs() < 0.02, "Mx {} vs {mx}", nm[0]);
    assert!((nm[1] / my - 1.0).abs() < 0.02, "My {} vs {my}", nm[1]);
    // reactions balance the load
    let rz: f64 = r.reactions.iter().map(|q| q.force_n[2]).sum();
    assert!((rz + p * a * a).abs() / (p * a * a) < 1e-9, "sum Rz {rz}");
    assert!(r.equilibrium_error < 1e-9, "eq {}", r.equilibrium_error);
}

#[test]
fn simply_supported_plate_is_locking_free_when_very_thin() {
    // t/a = 1/1000: a locking element would be orders of magnitude too stiff.
    let (a, t, p, n) = (1.0, 0.001, 1.0, 12);
    let r = solve(&square_plate(n, a, t, p, false, false));
    let c = (n / 2) * (n + 1) + n / 2;
    let (w, _, _) = navier(a, p, plate_d(t), 0.3, a / 2.0, a / 2.0);
    let wc = r.displacements[c][2];
    println!("thin SS plate: {wc:.6e} vs {w:.6e}");
    assert!((wc / w - 1.0).abs() < 0.03);
}

#[test]
fn clamped_plate_center_deflection() {
    let (a, t, p, n) = (1.0, 0.01, 1000.0, 16);
    let r = solve(&square_plate(n, a, t, p, true, false));
    let c = (n / 2) * (n + 1) + n / 2;
    let w = 0.00126532 * p * a.powi(4) / plate_d(t);
    let wc = r.displacements[c][2];
    println!("clamped plate: w={wc:.6e} ref={w:.6e} ({:+.3}%)", 100.0 * (wc / w - 1.0));
    assert!((wc / w - 1.0).abs() < 0.02);
}

#[test]
fn triangle_mesh_simply_supported_plate() {
    let (a, t, p, n) = (1.0, 0.01, 1000.0, 16);
    let r = solve(&square_plate(n, a, t, p, false, true));
    let c = (n / 2) * (n + 1) + n / 2;
    let (w, _, _) = navier(a, p, plate_d(t), 0.3, a / 2.0, a / 2.0);
    let wc = r.displacements[c][2];
    println!("tri plate: w={wc:.6e} ref={w:.6e} ({:+.3}%)", 100.0 * (wc / w - 1.0));
    assert!((wc / w - 1.0).abs() < 0.08, "constant-curvature DSG3 triangles are stiffer than MITC4");
}

#[test]
fn cantilever_strip_matches_beam_theory() {
    let (l, b, t, e, pload) = (10.0, 1.0, 0.1, 200e9, 100.0);
    let (nx, ny) = (20usize, 2usize);
    let (nodes, quads) = grid(nx, ny, |i, j| [i as f64 * l / nx as f64, j as f64 * b / ny as f64, 0.0]);
    let id = |i: usize, j: usize| j * (nx + 1) + i;
    let mut supports = Vec::new();
    let mut loads = Vec::new();
    for j in 0..=ny {
        supports.push(sup(id(0, j), [true; 6]));
        let share = if j == 0 || j == ny { 0.5 } else { 1.0 } * pload / ny as f64;
        loads.push(json!({"node": id(nx, j), "force": [0.0, 0.0, -share]}));
    }
    let v = json!({"e_gpa": 200.0, "nu": 0.0, "nodes": nodes, "quads": quads_json(&quads, t, 0.0), "supports": supports, "loads": loads});
    let r = solve(&v);
    let inertia = b * t.powi(3) / 12.0;
    let g = e / 2.0;
    let beam = pload * l.powi(3) / (3.0 * e * inertia) + pload * l / (5.0 / 6.0 * g * b * t);
    let tip = -r.displacements[id(nx, 1)][2];
    println!("cantilever: {tip:.6e} vs {beam:.6e} ({:+.3}%)", 100.0 * (tip / beam - 1.0));
    assert!((tip / beam - 1.0).abs() < 0.01);
    // clamp reaction = P
    let rz: f64 = r.reactions.iter().map(|q| q.force_n[2]).sum();
    assert!((rz - pload).abs() / pload < 1e-9);
}

fn scordelis(nphi: usize, ny: usize) -> Value {
    let (rad, len, t) = (25.0, 50.0, 0.25);
    let (nodes, quads) = grid(nphi, ny, |i, j| {
        let phi = 40.0 * D2R * i as f64 / nphi as f64;
        [rad * phi.sin(), 0.5 * len * j as f64 / ny as f64, rad * phi.cos()]
    });
    let id = |i: usize, j: usize| j * (nphi + 1) + i;
    let mut supports = Vec::new();
    for i in 0..=nphi {
        supports.push(sup(id(i, 0), [true, false, true, false, false, false])); // diaphragm
        supports.push(sup(id(i, ny), [false, true, false, true, false, true])); // symmetry y = L/2
    }
    for j in 0..=ny {
        supports.push(sup(id(0, j), [true, false, false, false, true, true])); // symmetry x = 0
    }
    json!({"e_gpa": 0.432, "nu": 0.0, "density": 360.0, "gravity": [0.0, 0.0, -1.0], "nodes": nodes, "quads": quads_json(&quads, t, 0.0), "supports": supports})
}

#[test]
fn scordelis_lo_roof() {
    let (nphi, ny) = (16, 16);
    let r = solve(&scordelis(nphi, ny));
    let id = ny * (nphi + 1) + nphi; // free edge, mid-length
    let uz = -r.displacements[id][2];
    println!("Scordelis-Lo {nphi}x{ny}: uz={uz:.5} ref=0.3024 ({:+.2}%)  eq={:.1e} res={:.1e}", 100.0 * (uz / 0.3024 - 1.0), r.equilibrium_error, r.residual);
    assert!((uz / 0.3024 - 1.0).abs() < 0.03);
    assert!(r.equilibrium_error < 1e-9);
}

#[test]
fn pinched_cylinder_with_diaphragms() {
    let (rad, len, t) = (300.0, 600.0, 3.0);
    let n = 24;
    let (nodes, quads) = grid(n, n, |i, j| {
        let phi = 90.0 * D2R * i as f64 / n as f64;
        [rad * phi.sin(), 0.5 * len * j as f64 / n as f64, rad * phi.cos()]
    });
    let id = |i: usize, j: usize| j * (n + 1) + i;
    let mut supports = Vec::new();
    for i in 0..=n {
        supports.push(sup(id(i, 0), [true, false, true, false, false, false])); // rigid diaphragm
        supports.push(sup(id(i, n), [false, true, false, true, false, true])); // symmetry y = L/2
    }
    for j in 0..=n {
        supports.push(sup(id(0, j), [true, false, false, false, true, true])); // plane x = 0
        supports.push(sup(id(n, j), [false, false, true, true, true, false])); // plane z = 0
    }
    let loads = json!([{"node": id(0, n), "force": [0.0, 0.0, -0.25]}]);
    let v = json!({"e_gpa": 3e-3, "nu": 0.3, "nodes": nodes, "quads": quads_json(&quads, t, 0.0), "supports": supports, "loads": loads});
    let r = solve(&v);
    let uz = -r.displacements[id(0, n)][2];
    println!("pinched cylinder {n}x{n}: w={uz:.5e} ref=1.8248e-5 ({:+.2}%)", 100.0 * (uz / 1.8248e-5 - 1.0));
    assert!((uz / 1.8248e-5 - 1.0).abs() < 0.05);
}

/// Irregular 5-element membrane patch (Zienkiewicz) + out-of-plane minimal supports.
fn patch_nodes() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [0.24, 0.0, 0.0],
        [0.24, 0.12, 0.0],
        [0.0, 0.12, 0.0],
        [0.04, 0.02, 0.0],
        [0.18, 0.03, 0.0],
        [0.16, 0.08, 0.0],
        [0.08, 0.08, 0.0],
    ]
}
const PATCH_QUADS: [[usize; 4]; 5] = [[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7], [4, 5, 6, 7]];

/// Minimal supports (statically determinate): node 0 ux,uy,uz; node 1 uy,uz; node 3 ux,uz. Consistent with the
/// exact uniaxial-x state (left edge keeps ux = 0, bottom edge keeps uy = 0) and with pure x-bending.
fn patch_supports() -> Vec<Value> {
    vec![
        sup(0, [true, true, true, false, false, false]),
        sup(1, [false, true, true, false, false, false]),
        sup(3, [true, false, true, false, false, false]),
    ]
}

#[test]
fn patch_test_constant_membrane_stress() {
    let (t, sigma) = (0.001, 1000.0);
    let f = sigma * t * 0.06;
    let loads = json!([{"node": 1, "force": [f, 0.0, 0.0]}, {"node": 2, "force": [f, 0.0, 0.0]}]);
    let v = json!({"e_gpa": 1e-3, "nu": 0.25, "nodes": patch_nodes(), "quads": quads_json(&PATCH_QUADS, t, 0.0), "supports": patch_supports(), "loads": loads});
    let r = solve(&v);
    // element frames are rotated w.r.t. global x, so compare frame-invariant quantities (trace, Mohr radius)
    for (i, e) in r.elements.iter().enumerate() {
        let n = e.membrane;
        let radius = ((0.5 * (n[0] - n[1])).powi(2) + n[2] * n[2]).sqrt();
        println!("patch elem {i}: n={n:?} vm_mid={:.9}", e.vm_mid_mpa * 1e6);
        assert!(((n[0] + n[1]) / (sigma * t) - 1.0).abs() < 1e-8, "trace elem {i}");
        assert!((radius / (0.5 * sigma * t) - 1.0).abs() < 1e-8, "radius elem {i}");
        assert!((e.vm_mid_mpa * 1e6 / sigma - 1.0).abs() < 1e-8);
        assert!(e.moment.iter().all(|m| m.abs() < 1e-9 * sigma * t * t));
    }
}

#[test]
fn patch_test_constant_bending_moment() {
    let (t, m) = (0.001, 5.0); // N*m per metre
    let mn = m * 0.06;
    let loads = json!([
        {"node": 1, "moment": [0.0, mn, 0.0]}, {"node": 2, "moment": [0.0, mn, 0.0]},
        {"node": 0, "moment": [0.0, -mn, 0.0]}, {"node": 3, "moment": [0.0, -mn, 0.0]}
    ]);
    let v = json!({"e_gpa": 200.0, "nu": 0.3, "nodes": patch_nodes(), "quads": quads_json(&PATCH_QUADS, t, 0.0), "supports": patch_supports(), "loads": loads});
    let r = solve(&v);
    for (i, e) in r.elements.iter().enumerate() {
        let mm = e.moment;
        let radius = ((0.5 * (mm[0] - mm[1])).powi(2) + mm[2] * mm[2]).sqrt();
        println!("patch elem {i}: m={mm:?}");
        assert!(((mm[0] + mm[1]) / m - 1.0).abs() < 1e-6 || ((mm[0] + mm[1]) / m + 1.0).abs() < 1e-6, "trace elem {i}");
        assert!((radius / (0.5 * m) - 1.0).abs() < 1e-6, "radius elem {i}");
        assert!(e.membrane.iter().all(|n| n.abs() < 1e-6));
    }
}

fn rigid(x: &[[f64; 3]]) -> Vec<f64> {
    let (a, w) = ([0.7, -1.3, 0.4], [0.31, -0.22, 0.5]);
    let mut u = Vec::new();
    for p in x {
        let c = [w[1] * p[2] - w[2] * p[1], w[2] * p[0] - w[0] * p[2], w[0] * p[1] - w[1] * p[0]];
        u.extend_from_slice(&[a[0] + c[0], a[1] + c[1], a[2] + c[2], w[0], w[1], w[2]]);
    }
    u
}

fn max_rel_force(k: &[f64], u: &[f64]) -> f64 {
    let n = u.len();
    let mut kmax: f64 = 0.0;
    let mut fmax: f64 = 0.0;
    for i in 0..n {
        let mut s = 0.0;
        for j in 0..n {
            s += k[i * n + j] * u[j];
            kmax = kmax.max(k[i * n + j].abs());
        }
        fmax = fmax.max(s.abs());
    }
    fmax / (kmax * u.iter().fold(0.0f64, |m, v| m.max(v.abs())))
}

#[test]
fn rigid_body_motions_are_stress_free() {
    // warped, skewed quad
    let q = [[0.0, 0.0, 0.0], [1.0, 0.1, 0.12], [1.15, 0.95, -0.02], [-0.1, 0.8, 0.2]];
    let k = quad_stiffness(q, 0.01, 2e11, 0.3).unwrap();
    let rel = max_rel_force(&k, &rigid(&q));
    println!("quad rigid-body residual {rel:.2e}");
    assert!(rel < 1e-9);
    let tr = [[0.0, 0.0, 0.0], [1.0, 0.2, 0.1], [0.3, 0.9, -0.2]];
    let k = tri_stiffness(tr, 0.01, 2e11, 0.3).unwrap();
    let rel = max_rel_force(&k, &rigid(&tr));
    println!("tri rigid-body residual {rel:.2e}");
    assert!(rel < 1e-9);
}

#[test]
fn json_summary_and_validation() {
    let r = solve(&square_plate(4, 1.0, 0.01, 1000.0, false, false));
    assert!(r.summary().starts_with("SHELL OK"));
    assert!(serde_json::to_string(&r).is_ok());
    // unstable model must be rejected, not crash
    let mut v = square_plate(4, 1.0, 0.01, 1000.0, false, false);
    v["supports"] = json!([]);
    assert!(solve_shell(&ShellInput::from_json(&v.to_string()).unwrap()).is_err());
    // yield / safety factor from a preset
    let mut v = square_plate(8, 1.0, 0.005, 5000.0, false, false);
    v["material"] = json!("s235");
    v.as_object_mut().unwrap().remove("e_gpa");
    v.as_object_mut().unwrap().remove("nu");
    let r = solve(&v);
    assert!(r.safety_factor.unwrap() > 0.0 && r.vm_max_mpa > 0.0);
}

/// Closed thin-walled box tube (four 90-degree folds) as a cantilever. Reference: Bernoulli beam with the exact
/// mid-line section properties + web shear. Needs a consistent drilling stiffness at the folds: a vanishing
/// penalty lets the corner rotations drift, a classical-size one would lock curved shells (see `drill_stiffness`).
#[expect(clippy::too_many_arguments, reason = "test helper with explicit geometry")]
fn box_tube(l: f64, h: f64, b: f64, t: f64, nx: usize, nw: usize, nf: usize, tris: bool) -> (f64, f64) {
    // ring of mid-line points, counter-clockwise in the (y, z) plane, starting at the lower right corner
    let mut ring: Vec<[f64; 2]> = Vec::new();
    let corners = [[b / 2.0, -h / 2.0], [b / 2.0, h / 2.0], [-b / 2.0, h / 2.0], [-b / 2.0, -h / 2.0]];
    let segs = [nw, nf, nw, nf];
    for c in 0..4 {
        let (p, q) = (corners[c], corners[(c + 1) % 4]);
        for k in 0..segs[c] {
            let s = k as f64 / segs[c] as f64;
            ring.push([p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])]);
        }
    }
    let nr = ring.len();
    let id = |i: usize, k: usize| i * nr + k % nr;
    let mut nodes = Vec::new();
    for i in 0..=nx {
        for p in &ring {
            nodes.push([i as f64 * l / nx as f64, p[0], p[1]]);
        }
    }
    let mut quads = Vec::new();
    for i in 0..nx {
        for k in 0..nr {
            quads.push([id(i, k), id(i + 1, k), id(i + 1, k + 1), id(i, k + 1)]);
        }
    }
    let mut supports = Vec::new();
    for k in 0..nr {
        supports.push(sup(id(0, k), [true; 6]));
    }
    // tip shear through the two webs (y = +-b/2): nodal share by tributary web length
    let pload = 1000.0;
    let mut loads = Vec::new();
    let web_len = |k: usize| -> f64 {
        let prev = ring[(k + nr - 1) % nr];
        let (cur, next) = (ring[k], ring[(k + 1) % nr]);
        let on_web = |p: [f64; 2]| (p[0].abs() - b / 2.0).abs() < 1e-12;
        let seg = |p: [f64; 2], q: [f64; 2]| if on_web(p) && on_web(q) { (p[1] - q[1]).abs() } else { 0.0 };
        0.5 * (seg(prev, cur) + seg(cur, next))
    };
    let total: f64 = (0..nr).map(web_len).sum();
    for k in 0..nr {
        let w = web_len(k);
        if w > 0.0 {
            loads.push(json!({"node": id(nx, k), "force": [0.0, 0.0, -pload * w / total]}));
        }
    }
    let qj = if tris {
        // split every quad into two triangles
        let mut tr = Vec::new();
        for q in &quads {
            tr.push(json!({"n": [q[0], q[1], q[2]], "t": t}));
            tr.push(json!({"n": [q[0], q[2], q[3]], "t": t}));
        }
        json!({"tris": tr})
    } else {
        json!({"quads": quads_json(&quads, t, 0.0)})
    };
    let mut v = json!({"e_gpa": 200.0, "nu": 0.3, "nodes": nodes, "supports": supports, "loads": loads});
    if let (Some(dst), Some(src)) = (v.as_object_mut(), qj.as_object()) {
        dst.extend(src.clone());
    }
    let r = solve(&v);
    let tip: f64 = (0..nr).map(|k| -r.displacements[id(nx, k)][2]).sum::<f64>() / nr as f64;
    let e = 200e9;
    let g = e / (2.0 * 1.3);
    let inertia = t * h.powi(3) / 6.0 + 2.0 * b * t * (h / 2.0).powi(2) + 2.0 * t.powi(3) * b / 12.0 + t.powi(3) * h / 6.0;
    let beam = pload * l.powi(3) / (3.0 * e * inertia) + pload * l / (g * 2.0 * h * t);
    (tip, beam)
}

#[test]
fn folded_box_tube_cantilever() {
    for (nx, nw, nf, tol) in [(20usize, 4usize, 4usize, 0.03), (40, 8, 8, 0.02)] {
        let (tip, beam) = box_tube(0.4, 0.02, 0.02, 0.001, nx, nw, nf, false);
        println!("box tube quads {nx}x{}: {tip:.6e} vs {beam:.6e} ({:+.2}%)", 2 * (nw + nf), 100.0 * (tip / beam - 1.0));
        assert!((tip / beam - 1.0).abs() < tol);
    }
}

#[test]
fn folded_box_tube_with_triangles() {
    let (tip, beam) = box_tube(0.4, 0.02, 0.02, 0.001, 40, 8, 8, true);
    println!("box tube tris: {tip:.6e} vs {beam:.6e} ({:+.2}%)", 100.0 * (tip / beam - 1.0));
    assert!((tip / beam - 1.0).abs() < 0.10);
}

#[test]
fn flat_mesh_has_no_drilling_singularity() {
    // membrane-only load on a flat plate: the solver must not hit a singular pivot, and the drill DOFs stay finite
    let (nodes, quads) = grid(8, 8, |i, j| [i as f64 * 0.1, j as f64 * 0.1, 0.0]);
    let mut supports = Vec::new();
    let mut loads = Vec::new();
    for j in 0..=8 {
        for i in 0..=8 {
            // w = 0 everywhere (membrane problem); u, v clamped on the left edge; all rotations free
            let fixed = if i == 0 { [true, true, true, false, false, false] } else { [false, false, true, false, false, false] };
            supports.push(sup(j * 9 + i, fixed));
        }
        loads.push(json!({"node": j * 9 + 8, "force": [10.0, 0.0, 0.0]}));
    }
    let v = json!({"e_gpa": 70.0, "nu": 0.3, "nodes": nodes, "quads": quads_json(&quads, 0.002, 0.0), "supports": supports, "loads": loads});
    let r = solve(&v);
    assert!(r.rotations.iter().all(|q| q.iter().all(|c| c.is_finite())));
    assert!(r.equilibrium_error < 1e-8, "{}", r.equilibrium_error);
}

// ---- mesh generators (`mesh` key) ------------------------------------------------------------------------------

#[test]
fn generated_plate_matches_the_hand_built_clamped_plate() {
    // same case as `clamped_plate_center_deflection`: square plate, all edges clamped, uniform pressure
    let (a, t, p) = (1.0, 0.01, 1000.0);
    let hand = solve(&square_plate(16, a, t, p, true, false));
    let gen = json!({
        "e_gpa": 200.0, "nu": 0.3,
        "mesh": {"type": "plate", "a": a, "b": a, "n": 16, "m": 16, "t": t, "pressure": p},
        "supports": [{"set": "x0"}, {"set": "edge:x1"}, {"set": "y0"}, {"set": "y1"}]
    });
    let g = solve(&gen);
    let mid = |r: &sculta_fem::shell::ShellResult| r.displacements[8 + 17 * 8][2];
    println!("plate generator {:.6e} vs hand {:.6e}", mid(&g), mid(&hand));
    assert!((mid(&g) / mid(&hand) - 1.0).abs() < 1e-9);
    assert_eq!(g.quads, 256);
}

#[test]
fn generated_box_profile_matches_the_hand_built_tube_test() {
    // `folded_box_tube_cantilever` meshes the same section by hand (20 x (4 + 4 + 4 + 4) quads)
    let (l, h, b, t, pload): (f64, f64, f64, f64, f64) = (0.4, 0.02, 0.02, 0.001, 1000.0);
    let v = json!({
        "e_gpa": 200.0, "nu": 0.3,
        "mesh": {"type": "profile", "shape": "box", "b": b, "h": h, "l": l, "m": 20, "n": 4, "t": t},
        "supports": [{"set": "x0"}],
        "loads": [{"set": "x1", "force": [0.0, 0.0, -pload]}]
    });
    let r = solve(&v);
    assert_eq!(r.quads, 20 * 16);
    let tip: f64 = -r.displacements.iter().skip(20 * 16).map(|d| d[2]).sum::<f64>() / 16.0;
    let e = 200e9;
    let g = e / (2.0 * 1.3);
    let inertia = t * h.powi(3) / 6.0 + 2.0 * b * t * (h / 2.0).powi(2) + 2.0 * t.powi(3) * b / 12.0 + t.powi(3) * h / 6.0;
    let beam = pload * l.powi(3) / (3.0 * e * inertia) + pload * l / (g * 2.0 * h * t);
    println!("box profile generator: tip {tip:.6e} vs beam {beam:.6e} ({:+.2}%)", 100.0 * (tip / beam - 1.0));
    assert!((tip / beam - 1.0).abs() < 0.03);
}

#[test]
fn generated_cylinder_and_profiles_are_consistent() {
    // pressurised closed cylinder: hoop membrane stress p r / t away from the ends
    let (r0, t, p) = (0.1, 0.002, 1.0e5);
    let v = json!({
        "e_gpa": 200.0, "nu": 0.3, "material": "s235",
        "mesh": {"type": "cylinder", "r": r0, "l": 0.6, "n": 24, "m": 24, "t": t, "pressure": -p},
        "supports": [{"set": "z0", "fixed": [true, true, true, true, true, true]}]
    });
    let rep = solve(&v);
    let hoop = p * r0 / t / 1e6;
    println!("cylinder hoop: vm max {:.2} MPa vs p r/t {hoop:.2} MPa", rep.vm_max_mpa);
    assert!(rep.vm_max_mpa > 0.9 * hoop && rep.vm_max_mpa < 2.0 * hoop);
    // open profiles build and solve; an unknown set names the available ones
    for shape in ["L", "U", "hat"] {
        let v = json!({"e_gpa": 200.0, "nu": 0.3,
            "mesh": {"type": "profile", "shape": shape, "b": 0.03, "h": 0.04, "c": 0.01, "l": 0.3, "m": 10, "n": 4, "t": 0.002},
            "supports": [{"set": "x0"}], "loads": [{"set": "x1", "force": [0.0, 0.0, -50.0]}]});
        assert!(solve(&v).umax_mm > 0.0, "{shape}");
    }
    let bad = json!({"mesh": {"type": "plate", "a": 1.0, "b": 1.0, "n": 2, "m": 2, "t": 0.01}, "supports": [{"set": "left"}]});
    let e = ShellInput::from_json(&bad.to_string()).unwrap_err().to_string();
    assert!(e.contains("x0") && e.contains("face"), "{e}");
}
