//! Parallel matvec must match the serial scatter loop.

use sculta_fem::element::HexElement;
use sculta_fem::solver::HexOperator;

/// `n×n×n` block of unit cubes with shared nodes.
fn block(n: usize) -> (Vec<[u32; 8]>, usize) {
    let m = n + 1;
    let node = |i: usize, j: usize, k: usize| (i + m * (j + m * k)) as u32;
    let mut elems = Vec::new();
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                elems.push([
                    node(i, j, k),
                    node(i + 1, j, k),
                    node(i + 1, j + 1, k),
                    node(i, j + 1, k),
                    node(i, j, k + 1),
                    node(i + 1, j, k + 1),
                    node(i + 1, j + 1, k + 1),
                    node(i, j + 1, k + 1),
                ]);
            }
        }
    }
    (elems, 3 * m * m * m)
}

#[test]
fn parallel_matvec_matches_serial() {
    let el = HexElement::new(0.3).unwrap();
    let (elems, n_dofs) = block(13);
    let x: Vec<f64> = (0..n_dofs).map(|i| ((i * 2654435761usize) % 1000) as f64 / 1000.0 - 0.5).collect();
    let mut serial = vec![0.0; n_dofs];
    HexOperator::new(&el.k, &elems, 2.1e11, n_dofs).apply(&x, &mut serial);
    let norm = serial.iter().map(|v| v * v).sum::<f64>().sqrt();
    assert!(norm > 0.0);

    let mut reference: Option<Vec<f64>> = None;
    for threads in [2, 3, 8] {
        let op = HexOperator::new(&el.k, &elems, 2.1e11, n_dofs).with_threads(threads, 0);
        assert_eq!(op.threads(), threads);
        let mut y = vec![0.0; n_dofs];
        op.apply(&x, &mut y);
        let err = y.iter().zip(&serial).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt() / norm;
        eprintln!("[solver] {threads} threads: rel diff vs serial {err:.2e}");
        assert!(err < 1e-12, "{threads} threads differ from serial by {err}");
        match &reference {
            None => reference = Some(y),
            Some(r) => assert!(r.iter().zip(&y).all(|(a, b)| a.to_bits() == b.to_bits()), "thread counts differ bitwise"),
        }
        // Second call reuses the scratch buffer and still agrees.
        let mut y2 = vec![1.0; n_dofs];
        op.apply(&x, &mut y2);
        assert!(reference.as_ref().unwrap().iter().zip(&y2).all(|(a, b)| a.to_bits() == b.to_bits()));
    }
}

#[test]
fn small_models_stay_serial() {
    let el = HexElement::new(0.3).unwrap();
    let (elems, n_dofs) = block(3);
    let op = HexOperator::new(&el.k, &elems, 1.0, n_dofs).with_threads(8, 20_000);
    assert_eq!(op.threads(), 1);
}

mod mg {
    use sculta_fem::{analyze_script, AxisFix, FemOptions, Load, Precond};

    fn rel(a: f64, b: f64) -> f64 {
        (a - b).abs() / b.abs().max(1e-30)
    }

    fn compare(code: &str, o: FemOptions, with_u: bool) {
        let jac = analyze_script(code, None, &FemOptions { precond: Precond::Jacobi, ..o.clone() }).expect("analysis succeeds").1;
        let mgs = analyze_script(code, None, &FemOptions { precond: Precond::Mg, ..o }).expect("analysis succeeds").1;
        let (a, b) = (&jac.report, &mgs.report);
        eprintln!(
            "[mg] iterations jacobi {} ({}) vs mg {} ({}); u_max {:.6e} vs {:.6e}, p99 {:.5} vs {:.5}",
            a.iterations, a.precond, b.iterations, b.precond, a.umax_mm, b.umax_mm, a.vm_p99_mpa, b.vm_p99_mpa
        );
        assert!(a.converged && b.converged);
        assert!(b.precond.starts_with("mg:"), "{}", b.precond);
        assert!(b.iterations * 5 < a.iterations, "mg {} vs jacobi {}", b.iterations, a.iterations);
        for (name, x, y) in [
            ("vm_p99", a.vm_p99_mpa, b.vm_p99_mpa),
            ("vm_surf_p99", a.vm_surf_p99_mpa, b.vm_surf_p99_mpa),
            ("vm_max", a.vm_max_mpa, b.vm_max_mpa),
            ("vm_surf_max", a.vm_surf_max_mpa, b.vm_surf_max_mpa),
        ] {
            assert!(rel(y, x) < 1e-5, "{name}: jacobi {x} vs mg {y}");
        }
        if with_u {
            assert!(rel(b.umax_mm, a.umax_mm) < 1e-5, "u_max {} vs {}", a.umax_mm, b.umax_mm);
        }
    }

    #[test]
    fn multigrid_matches_jacobi_on_cantilever() {
        let o = FemOptions {
            fix: "min_x".into(),
            load: "max_x".into(),
            force: [0.0, 0.0, -100.0],
            voxel: Some(2.5),
            ..FemOptions::default()
        };
        compare("units(\"mm\")\nbeam = box(200, 20, 10)\n", o, true);
    }

    #[test]
    fn multigrid_handles_axis_fixity_and_radial_supports() {
        // Shaft on two radial support rings with an axial stop, loaded by torque pair + side force.
        let code = "units(\"mm\")\nshaft = revolve([(0,0), (2,0), (10,0), (10,4), (10,10), (10,20), (10,26), (10,34), (10,50), (10,56), (10,60), (0,60)], segs=32)\n";
        let o = FemOptions {
            fix: String::new(),
            fix_axes: vec![
                AxisFix::parse("r>9&z>3&z<11:r").unwrap(),
                AxisFix::parse("r>9&z>49&z<57:r").unwrap(),
                AxisFix::parse("r<2&z<1:z").unwrap(),
            ],
            load: "r>9&z>25&z<35&x>1".into(),
            force: [-500.0, 0.0, 0.0],
            loads: vec![
                Load::parse_torque("bottom:0,0,40").unwrap(),
                Load::parse_torque("top:0,0,-40").unwrap(),
            ],
            voxel: Some(1.0),
            ..FemOptions::default()
        };
        // Rings at z 4..10 and 50..56 (about the profile points), force at the middle band. Rigid rotation about Z is free here, so u_max is not comparable; stresses are.
        compare(code, o, false);
    }
}
