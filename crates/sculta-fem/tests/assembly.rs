//! Bonded multi-part assemblies with per-part materials: series / parallel bars against hand calculations,
//! multigrid under a 1:124 stiffness contrast, a PLA bracket with a steel pin, selectors and error paths.
//! Run: `cargo test -p sculta-fem --release --test assembly -- --nocapture`.

use sculta_core::math::Vec3;
use sculta_fem::{analyze_script_full_with_roots, FemOptions, FemSolution, PartSpec, Precond};

fn run(src: &str, parts: &[(&str, Option<&str>)], mut opts: FemOptions) -> sculta_fem::Analysis {
    opts.parts = parts.iter().map(|(n, m)| PartSpec { name: n.to_string(), mat: m.map(str::to_string) }).collect();
    analyze_script_full_with_roots(src, None, &opts, &[]).expect("analysis succeeds").1
}

fn pct(measured: f64, expected: f64) -> f64 {
    100.0 * (measured - expected) / expected
}

const SERIES: &str = "units(\"mm\")\nsteel_bar = box(10, 10, 50, z0=0)\nalu_bar = box(10, 10, 50, z0=50)\n";

#[test]
fn series_bar_tip_displacement_matches_hand_calculation() {
    let opts = FemOptions {
        fix: "z<0.1".into(),
        load: "z>99.9".into(),
        force: [0.0, 0.0, 1000.0],
        voxel: Some(2.5),
        ..FemOptions::default()
    };
    let a = run(SERIES, &[("steel_bar", Some("steel")), ("alu_bar", Some("aluminium"))], opts);
    let sol = &a.cases[0];
    let r = &sol.report;
    eprintln!("{}", r.summary());
    assert!(r.converged);
    let area = 1e-4;
    let (e1, e2) = (210e9, 69e9);
    let expected_mm = 1000.0 * (0.05 / (e1 * area) + 0.05 / (e2 * area)) * 1e3;
    let tip = sol.displacement_at(Vec3::new(0.0, 0.0, 100.0)).expect("tip")[2] * 1e3;
    let mid = sol.displacement_at(Vec3::new(0.0, 0.0, 50.0)).expect("interface")[2] * 1e3;
    let mid_expected = 1000.0 * 0.05 / (e1 * area) * 1e3;
    eprintln!(
        "[series] tip u_z {tip:.6e} mm vs {expected_mm:.6e} ({:+.2}%); interface {mid:.6e} vs {mid_expected:.6e} ({:+.2}%); {} it ({})",
        pct(tip, expected_mm),
        pct(mid, mid_expected),
        r.iterations,
        r.precond
    );
    assert!((tip - expected_mm).abs() <= 0.02 * expected_mm, "tip {tip} vs {expected_mm}");
    assert_eq!(r.parts.len(), 2);
    // Uniaxial stress F/A = 10 MPa in both materials; the aluminium (Re 276) is the lower SF? no: steel Re 235.
    for p in &r.parts {
        assert!((p.vm_p50_mpa - 10.0).abs() < 0.3, "{}: median vm {}", p.name, p.vm_p50_mpa);
    }
    let worst = r.parts.iter().find(|p| p.worst).unwrap();
    assert_eq!(worst.name, "steel_bar", "steel Re 235 < aluminium Re 276 at equal stress");
}

#[test]
fn parallel_bars_share_force_by_ea() {
    // Three 10x10x100 bars side by side and bonded along their shared faces: steel | aluminium | steel, clamped at z=0
    // and pulled through a stiff 20 mm steel cap on top. The layout is symmetric about x=0 so the load line passes
    // through the axial stiffness centre (an unsymmetric pair would bend: a 10 mm steel/aluminium pair loaded on its
    // geometric centre shows a ~23 % shifted split from the 2.6 mm eccentricity). The cap makes all bars see the same
    // end displacement (a force spread by area over the end faces would need ~40 mm of shear lag to redistribute).
    // Force split at mid-length must be E_i A_i : sum(E A).
    let src = "units(\"mm\")\nsteel_l = box(10, 10, 100, z0=0) | move(-10, 0, 0)\nalu = box(10, 10, 100, z0=0)\nsteel_r = box(10, 10, 100, z0=0) | move(10, 0, 0)\ncap = box(30, 10, 20, z0=100)\n";
    let opts = FemOptions {
        fix: "z<0.1".into(),
        load: "z>119.9".into(),
        force: [0.0, 0.0, 1000.0],
        voxel: Some(2.5),
        ..FemOptions::default()
    };
    let a = run(
        src,
        &[("steel_l", Some("steel")), ("alu", Some("aluminium")), ("steel_r", Some("steel")), ("cap", Some("steel"))],
        opts,
    );
    let sol: &FemSolution = &a.cases[0];
    eprintln!("{}", sol.report.summary());
    assert!(sol.report.converged);
    let h = sol.grid.h;
    let (mut f_steel, mut f_alu) = (0.0, 0.0);
    for (e, &c) in sol.elem_cell.iter().enumerate() {
        let p = sol.grid.cell_center(c);
        if p.z > 50.0 - h && p.z < 50.0 {
            // the one layer of cells just below mid-length
            let force = sol.stress[e][2] * (h * 1e-3) * (h * 1e-3);
            if p.x.abs() < 5.0 {
                f_alu += force;
            } else {
                f_steel += force;
            }
        }
    }
    let share_steel = f_steel / (f_steel + f_alu);
    let expected = 2.0 * 210.0 / (2.0 * 210.0 + 69.0);
    eprintln!(
        "[parallel] mid-height force steel (2 bars) {f_steel:.2} N + alu {f_alu:.2} N = {:.2} N; steel share {share_steel:.4} vs 2E1/(2E1+E2) {expected:.4} ({:+.2}%); alu share {:.4} vs {:.4}",
        f_steel + f_alu,
        pct(share_steel, expected),
        1.0 - share_steel,
        1.0 - expected
    );
    assert!((f_steel + f_alu - 1000.0).abs() < 20.0, "total {}", f_steel + f_alu);
    assert!((share_steel - expected).abs() <= 0.03 * expected, "steel share {share_steel} vs {expected}");
    assert!((f_alu - 1000.0 * (1.0 - expected)).abs() <= 0.03 * 1000.0 * (1.0 - expected) + 5.0, "alu force {f_alu}");
}

#[test]
fn single_part_assembly_equals_plain_analysis() {
    let src = "units(\"mm\")\nbeam = box(100, 20, 10)\n";
    let opts = FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [0.0, 0.0, -100.0], voxel: Some(2.5), ..FemOptions::default() };
    let (_, plain) = analyze_script_full_with_roots(src, None, &opts, &[]).unwrap();
    let asm = run(src, &[("beam", Some("steel"))], opts);
    let (a, b) = (&plain.cases[0].report, &asm.cases[0].report);
    eprintln!("[single] plain {} it umax {:.9} p99 {:.6}; assembly {} it umax {:.9} p99 {:.6}", a.iterations, a.umax_mm, a.vm_headline_mpa, b.iterations, b.umax_mm, b.vm_headline_mpa);
    assert!((a.umax_mm - b.umax_mm).abs() < 1e-6 * a.umax_mm);
    assert!((a.vm_headline_mpa - b.vm_headline_mpa).abs() < 1e-6 * a.vm_headline_mpa);
    assert_eq!(b.parts.len(), 1);
    assert_eq!(a.iterations, b.iterations);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "large model; run with --release")]
fn multigrid_survives_a_1_to_124_stiffness_contrast() {
    // Steel core (E = 210 GPa) in a PA12 block (E = 1.7 GPa): a 124:1 jump through a bonded cylinder interface.
    let src = "units(\"mm\")\nblock = box(40, 40, 40, z0=0) | cut(cyl(8, 60, z0=-10))\ncore = cyl(8, 40, z0=0)\n";
    let base = FemOptions { fix: "z<0.1".into(), load: "z>39.9".into(), force: [200.0, 0.0, 3000.0], voxel: Some(1.0), ..FemOptions::default() };
    let parts = [("block", Some("pa12")), ("core", Some("steel"))];
    let t = std::time::Instant::now();
    let mg = run(src, &parts, base.clone());
    let t_mg = t.elapsed().as_secs_f64();
    let jac = run(src, &parts, FemOptions { precond: Precond::Jacobi, ..base });
    let (m, j) = (&mg.cases[0].report, &jac.cases[0].report);
    eprintln!("{}", m.summary());
    eprintln!(
        "[contrast 1:124] {} cells; mg {} it ({}) u_max {:.6} mm [{:.0} ms total {:.1} s]; jacobi {} it u_max {:.6} mm [{:.0} ms]",
        m.cells, m.iterations, m.precond, m.umax_mm, m.solve_ms, t_mg, j.iterations, j.umax_mm, j.solve_ms
    );
    assert!(m.converged && j.converged);
    assert!(m.precond.starts_with("mg:"), "multigrid was dropped: {}", m.precond);
    assert!(m.iterations <= 80, "{} MG iterations", m.iterations);
    assert!(m.iterations * 4 < j.iterations, "MG {} it vs Jacobi {} it", m.iterations, j.iterations);
    assert!((m.umax_mm - j.umax_mm).abs() < 1e-4 * j.umax_mm);
}

const PIN: &str = "units(\"mm\")\nbracket = box(50, 30, 10, z0=0) | cut(cyl(5, 20, z0=-5), at=[(10, 0, 0)])\npin = cyl(5, 16, z0=-3) | move(10, 0, 0)\n";

#[test]
fn pla_bracket_with_steel_pin_reports_per_part_results() {
    let opts = FemOptions {
        fix: "part:bracket:x<-24.9".into(),
        load: "part:pin:z>12.9".into(),
        force: [0.0, -300.0, 0.0],
        voxel: Some(1.0),
        ..FemOptions::default()
    };
    let t = std::time::Instant::now();
    let a = run(PIN, &[("bracket", Some("pla")), ("pin", Some("steel"))], opts);
    let ms = t.elapsed().as_secs_f64() * 1e3;
    let r = &a.cases[0].report;
    eprintln!("{}\n[pin] total {ms:.0} ms", r.summary());
    assert!(r.converged);
    assert_eq!(r.parts.len(), 2);
    let (br, pin) = (&r.parts[0], &r.parts[1]);
    assert_eq!((br.name.as_str(), pin.name.as_str()), ("bracket", "pin"));
    assert_eq!((br.material.as_str(), pin.material.as_str()), ("pla", "steel"));
    assert!(br.cells > 10 * pin.cells / 2 && pin.cells > 500);
    // The pin is ~60x stiffer, so the same bearing load stresses it more in MPa but it is far from its yield, while
    // the soft bracket carries the bearing pressure: the bracket must be the worst part.
    assert!(br.worst && !pin.worst, "{} / {}", br.safety_factor, pin.safety_factor);
    assert!(br.safety_factor < pin.safety_factor);
    assert!((r.reaction_n[1] - 300.0).abs() < 1.0, "reaction {:?}", r.reaction_n);
    assert!((r.mass_kg - (0.0176 + 0.0100)).abs() < 0.0015, "mass {}", r.mass_kg);
}

#[test]
fn part_selectors_and_error_paths() {
    let base = FemOptions { fix: "part:bracket:x<-24.9".into(), load: "part:pin:z>12.9".into(), force: [0.0, -10.0, 0.0], voxel: Some(2.0), ..FemOptions::default() };
    let go = |opts: FemOptions, parts: &[(&str, Option<&str>)]| {
        let mut o = opts;
        o.parts = parts.iter().map(|(n, m)| PartSpec { name: n.to_string(), mat: m.map(str::to_string) }).collect();
        analyze_script_full_with_roots(PIN, None, &o, &[]).map(|(_, a)| a).map_err(|e| e.to_string())
    };
    // `part:NAME` as an atom, combined with other terms.
    let ok = FemOptions { fix: "part:bracket&x<-24.9".into(), ..base.clone() };
    assert!(go(ok, &[("bracket", Some("pla")), ("pin", Some("steel"))]).is_ok());
    // A selector restricted to a part that has no such faces fails like any empty selection.
    let bad = FemOptions { load: "part:bracket:z>12.9".into(), ..base.clone() };
    let e = go(bad, &[("bracket", None), ("pin", None)]).err().unwrap();
    assert!(e.contains("matched no mesh faces"), "{e}");
    // Unknown part / material / duplicate part.
    let e = go(base.clone(), &[("bracket", None), ("nope", None)]).err().unwrap();
    assert!(e.contains("nope"), "{e}");
    let e = go(base.clone(), &[("bracket", Some("unobtainium")), ("pin", None)]).err().unwrap();
    assert!(e.contains("unobtainium"), "{e}");
    let e = go(base.clone(), &[("pin", None), ("pin", None)]).err().unwrap();
    assert!(e.contains("twice"), "{e}");
    // A script with several parts but no `parts`: the single-part path asks for a choice.
    let e = analyze_script_full_with_roots(PIN, None, &base, &[]).err().unwrap().to_string();
    assert!(e.contains("parts"), "{e}");
}

#[test]
fn overlapping_parts_warn_and_the_later_part_wins() {
    let src = "units(\"mm\")\na = box(20, 10, 10, z0=0)\nb = box(20, 10, 10, z0=0) | move(10, 0, 0)\n";
    let opts = FemOptions { fix: "x<-9.9".into(), load: "x>19.9".into(), force: [100.0, 0.0, 0.0], voxel: Some(2.5), ..FemOptions::default() };
    let r = run(src, &[("a", Some("steel")), ("b", Some("aluminium"))], opts).cases.remove(0).report;
    eprintln!("{}", r.summary());
    assert!(r.warnings.iter().any(|w| w.contains("more than one part")), "{:?}", r.warnings);
    // a owns x in [-10, 0), b owns [0, 20]: b has 20/30 of the cells.
    let (ca, cb) = (r.parts[0].cells as f64, r.parts[1].cells as f64);
    assert!((cb / (ca + cb) - 2.0 / 3.0).abs() < 0.03, "{ca} {cb}");
}

#[test]
fn modal_analysis_uses_per_part_density_and_stiffness() {
    // The same beam as one part and as two bonded halves of the same steel: identical modes. Then the free half in
    // aluminium: lighter and softer, the first bending frequency changes in the expected direction.
    let one = "units(\"mm\")\nbeam = box(100, 20, 10)\n";
    let two = "units(\"mm\")\nleft = box(50, 20, 10) | move(-25, 0, 0)\nright = box(50, 20, 10) | move(25, 0, 0)\n";
    let opts = FemOptions { fix: "x<-49.9".into(), voxel: Some(2.5), modes: 3, ..FemOptions::default() };
    let f = |a: &sculta_fem::Analysis| -> Vec<f64> { a.modal.as_ref().unwrap().report.modes.iter().map(|m| m.freq_hz).collect() };
    let (_, a1) = analyze_script_full_with_roots(one, None, &opts, &[]).unwrap();
    let a2 = run(two, &[("left", Some("steel")), ("right", Some("steel"))], opts.clone());
    let a3 = run(two, &[("left", Some("steel")), ("right", Some("aluminium"))], opts);
    let (f1, f2, f3) = (f(&a1), f(&a2), f(&a3));
    eprintln!("[modal assembly] one part {f1:.1?}; two steel halves {f2:.1?}; steel+aluminium {f3:.1?}");
    for (a, b) in f1.iter().zip(&f2) {
        assert!((a - b).abs() < 1e-4 * a, "{a} vs {b}");
    }
    assert!(f3[0] > 0.0 && (f3[0] - f1[0]).abs() > 0.02 * f1[0]);
    let m3 = a3.modal.unwrap().report.mass_kg;
    assert!((m3 - (7850.0 + 2700.0) * 1e-5).abs() < 1e-6, "{m3}"); // two 50x20x10 mm halves
}
