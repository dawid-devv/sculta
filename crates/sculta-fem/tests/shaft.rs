//! Stepped-shaft example (`examples/shaft.sculta`): FEM vs a hand calculation.
//!
//! Setup: bearing seats d24 at z 0..17 (A) and 143..160 (B) held radially by a 2 mm support ring each, one
//! axial stop point at the A end face, drive torque 100 N*m on the journal end, the same torque taken out at the gear band
//! (z 60..80), gear radial force 2000 N pushing in -x on that band. Supports are modelled at the centre of
//! the seat faces (z = 8.5 and 151.5).

use sculta_core::math::Vec3;
use sculta_fem::{analyze_script, AxisFix, FemOptions, Load};
use std::f64::consts::PI;

/// Each bearing is a 2 mm wide radial support ring (`:r`, u.r_hat = 0 about Z) at the centre of the seat, so it
/// holds the shaft radially but neither resists torque nor tilting much; one axial stop point at the A end.
const BEARINGS: [&str; 3] = ["r>11&z>7&z<10:r", "r>11&z>150&z<153:r", "r<3&z<1:z"];

const SCRIPT: &str = include_str!("../examples/shaft.sculta");
const E: f64 = 210e3; // MPa
const F: f64 = 2000.0; // N, radial gear force
const T: f64 = 100e3; // N*mm
const Z_A: f64 = 8.5;
const Z_B: f64 = 151.5;
const Z_G: f64 = 70.0;

/// Shaft radius (mm) at `z` (shoulder fillets and the journal chamfer ignored).
fn radius(z: f64) -> f64 {
    if z < 20.0 || (140.0..160.0).contains(&z) {
        12.0
    } else if z < 140.0 {
        16.0
    } else {
        10.0
    }
}

/// Bending moment (N*mm) of the simply supported beam at `z`.
fn moment(z: f64) -> f64 {
    let l = Z_B - Z_A;
    let ra = F * (Z_B - Z_G) / l;
    let rb = F * (Z_G - Z_A) / l;
    if z <= Z_A || z >= Z_B {
        0.0
    } else if z <= Z_G {
        ra * (z - Z_A)
    } else {
        rb * (Z_B - z)
    }
}

/// Torque (N*mm) carried at `z`: taken in at the journal, out at the gear (z = 70).
fn torque(z: f64) -> f64 {
    if z > Z_G {
        T
    } else {
        0.0
    }
}

fn i_area(z: f64) -> f64 {
    PI * radius(z).powi(4) / 4.0
}

/// Deflection under the gear by the unit-load method with the real stepped I(z), mm.
fn gear_deflection() -> f64 {
    let l = Z_B - Z_A;
    let m_unit = |z: f64| {
        if z <= Z_A || z >= Z_B {
            0.0
        } else if z <= Z_G {
            (Z_B - Z_G) / l * (z - Z_A)
        } else {
            (Z_G - Z_A) / l * (Z_B - z)
        }
    };
    let n = 20_000;
    let dz = l / n as f64;
    (0..n)
        .map(|k| {
            let z = Z_A + (k as f64 + 0.5) * dz;
            moment(z) * m_unit(z) / (E * i_area(z)) * dz
        })
        .sum()
}

fn options(voxel: f64) -> FemOptions {
    FemOptions {
        material: "c45".into(),
        fix_axes: BEARINGS.iter().map(|b| AxisFix::parse(b).expect("valid axis-fix spec")).collect(),
        loads: vec![
            Load::parse_torque("r<11&z>185:0,0,100").expect("valid load spec"),
            Load::parse_torque("r>14&z>59&z<81:0,0,-100").expect("valid load spec"),
        ],
        load: "r>14&z>59&z<81&x>1".into(),
        force: [-F, 0.0, 0.0],
        voxel: Some(voxel),
        fix: String::new(),
        ..FemOptions::default()
    }
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn shaft_matches_hand_calculation() {
    let (_, sol) = analyze_script(SCRIPT, None, &options(1.0)).unwrap();
    let r = &sol.report;
    eprintln!("{}", r.summary());
    assert!(r.converged);
    assert!(r.equilibrium_error < 1e-6);
    // Reactions: the seats carry the radial gear force; no axial load, no net torque.
    assert!((r.reaction_n[0] - F).abs() < 1.0 && r.reaction_n[1].abs() < 1.0 && r.reaction_n[2].abs() < 1.0);

    // Torsional shear tau_theta,z (cell values, outer layer) per z band vs hand torque / J * r.
    for (z0, z1) in [(30.0, 50.0), (95.0, 105.0), (120.0, 135.0), (170.0, 185.0)] {
        let (mut sum, mut n) = (0.0, 0);
        for c in (0..sol.grid.solid.len()).filter(|&c| sol.grid.solid[c]) {
            let p = sol.grid.cell_center(c);
            let rr = p.x.hypot(p.y);
            if p.z >= z0 && p.z < z1 && rr > radius(0.5 * (z0 + z1)) - 1.6 {
                let st = sol.stress[sol.cell_elem[c] as usize];
                let (sn, cs) = (p.y / rr, p.x / rr);
                sum += (-sn * st[5] + cs * st[4]) / 1e6 * (radius(0.5 * (z0 + z1)) / rr);
                n += 1;
            }
        }
        let zc = 0.5 * (z0 + z1);
        let hand = torque(zc) * radius(zc) / (PI * radius(zc).powi(4) / 2.0);
        eprintln!("[shaft] tau z {z0}..{z1}: FEM {:.2} MPa vs hand {hand:.2}", sum / n as f64);
    }

    // Nominal von Mises on the d32 section between gear and seat B (z 95..105): bending at angle theta from
    // the load plane is sigma_b*cos(theta); torsion tau is uniform. Circumferential mean of the hand value.
    let band = |z: f64| (95.0..105.0).contains(&z);
    let mut hand_mean = 0.0;
    let mut hand_max: f64 = 0.0;
    let steps = 50;
    for k in 0..steps {
        let z = 95.0 + 10.0 * (k as f64 + 0.5) / steps as f64;
        let c = radius(z);
        let sb = moment(z) * c / i_area(z);
        let tau = torque(z) * c / (PI * c.powi(4) / 2.0);
        hand_max = hand_max.max((sb * sb + 3.0 * tau * tau).sqrt());
        let n_th = 360;
        let mean = (0..n_th)
            .map(|t| {
                let th = 2.0 * PI * (t as f64 + 0.5) / n_th as f64;
                ((sb * th.cos()).powi(2) + 3.0 * tau * tau).sqrt()
            })
            .sum::<f64>()
            / n_th as f64;
        hand_mean += mean / steps as f64;
    }
    let (mut sum, mut n, mut fem_max) = (0.0, 0, 0.0f64);
    for c in (0..sol.grid.solid.len()).filter(|&c| sol.grid.solid[c]) {
        let p = sol.grid.cell_center(c);
        let rr = p.x.hypot(p.y);
        if band(p.z) && rr > 14.5 {
            let v = sol.vm_surf[sol.cell_elem[c] as usize] / 1e6;
            sum += v;
            n += 1;
            fem_max = fem_max.max(v);
        }
    }
    let fem_mean = sum / n as f64;
    eprintln!(
        "[shaft] d32 section z 95..105: surface vm mean FEM {fem_mean:.2} MPa vs hand {hand_mean:.2} ({:+.1}%), max FEM {fem_max:.2} vs hand {hand_max:.2} ({:+.1}%), {n} cells",
        100.0 * (fem_mean / hand_mean - 1.0),
        100.0 * (fem_max / hand_max - 1.0)
    );
    assert!(n > 200);
    assert!((fem_mean / hand_mean - 1.0).abs() < 0.10, "nominal vm {fem_mean} vs {hand_mean}");

    // Deflection under the gear (axis node), stepped-EI unit-load method.
    let d_hand = gear_deflection();
    let u = sol.displacement_at(Vec3::new(0.0, 0.0, Z_G)).expect("axis node")[0].abs() * 1e3;
    eprintln!("[shaft] deflection under gear: FEM {u:.5} mm vs hand {d_hand:.5} ({:+.1}%)", 100.0 * (u / d_hand - 1.0));
    assert!((u / d_hand - 1.0).abs() < 0.15, "deflection {u} vs {d_hand}");

    // Shoulder at seat B (z 140, fillet r = 3 into d24): torsion + bending at the d24 section vs peak.
    let z_s = 143.0;
    let sb = moment(z_s) * 12.0 / i_area(z_s);
    let tau = T * 12.0 / (PI * 12f64.powi(4) / 2.0);
    let nominal = (sb * sb + 3.0 * tau * tau).sqrt();
    let peak = (0..sol.grid.solid.len())
        .filter(|&c| sol.grid.solid[c])
        .filter(|&c| {
            let p = sol.grid.cell_center(c);
            (138.0..146.0).contains(&p.z) && p.x.hypot(p.y) > 11.0
        })
        .map(|c| sol.vm_surf[sol.cell_elem[c] as usize] / 1e6)
        .fold(0.0, f64::max);
    eprintln!("[shaft] shoulder B: peak surface vm {peak:.1} MPa vs nominal d24 {nominal:.1} -> Kt {:.2}", peak / nominal);
    assert!(peak / nominal > 1.05 && peak / nominal < 3.0, "shoulder Kt {}", peak / nominal);
}
