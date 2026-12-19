//! Load audit: for every load kind and both element paths the resultant the solver applies must equal the
//! resultant of the CAD selection (force and moment about the model origin). A thin curved plate with edge
//! facets is the hard case: stair-step risers (voxel) and edge facets matched to the neighbouring face (tet10)
//! used to drop 4-17 % of a pressure resultant.
//! Run: `cargo test -p sculta-fem --release --test loadbalance -- --nocapture`.

use sculta_fem::{
    analyze_script, analyze_script_cases_with_roots, analyze_script_full_with_roots, AxisFix, ElemKind, FemOptions, FemSolution,
    Load, LoadCase, PartSpec,
};

const G: f64 = 9.81;

fn base(elem: ElemKind, h: f64) -> FemOptions {
    FemOptions {
        fix: String::new(),
        voxel: Some(h),
        elem,
        max_cells: 400_000,
        material: "custom".into(),
        e_gpa: Some(210.0),
        poisson: Some(0.3),
        yield_mpa: Some(1e6),
        density: Some(7850.0),
        ..FemOptions::default()
    }
}

fn elems() -> [(ElemKind, f64); 2] {
    [(ElemKind::Voxel, 0.05), (ElemKind::Tet10, 0.09)]
}

/// Beam 2 x 0.4 x 0.2 m, x in [-1, 1], z in [0, 0.2], clamped at x = -1.
const BAR: &str = "bar = box(2.0, 0.4, 0.2, z0=0)\n";

fn bar_opts(elem: ElemKind, h: f64) -> FemOptions {
    FemOptions { fix: "min_x".into(), ..base(elem, h) }
}

fn run(src: &str, o: &FemOptions) -> FemSolution {
    analyze_script(src, None, o).expect("analysis succeeds").1
}

fn near(got: f64, want: f64, tol: f64, what: &str) {
    assert!((got - want).abs() <= tol, "{what}: got {got}, want {want} (tol {tol})");
}

#[test]
fn pressure_on_thin_curved_wall_keeps_force_and_moment() {
    // LE1 quarter ellipse, outward 10 MPa on the outer wall (t = 0.1 m):
    // Fx = p t 2.75 = 2.75 MN, Fy = p t 3.25 = 3.25 MN, Mz about the origin = p t (a^2 - b^2) / 2 = 1.5 MN m.
    let script = "n = 64\nouter = [(3.25*cos(0.5*pi*i/n), 2.75*sin(0.5*pi*i/n)) for i in range(n+1)]\ninner = [(2.0*cos(0.5*pi*i/n), 1.0*sin(0.5*pi*i/n)) for i in range(n, -1, -1)]\nplate = extrude2d(outer + [(0.0, 2.6)] + inner, 0.0, 0.1)\n";
    for (elem, h) in elems() {
        let o = FemOptions {
            fix_axes: vec![AxisFix::parse("min_x:x").unwrap(), AxisFix::parse("min_y:y").unwrap(), AxisFix::parse("box(-0.01,2.55,-1,0.01,2.8,1):z").unwrap()],
            loads: vec![Load::parse_pressure("sides&r>2.65:-10").unwrap()],
            ..base(elem, h)
        };
        let r = run(script, &o).report;
        let (f, m) = (r.force_n, r.moment_nm);
        eprintln!("[pressure {elem:?} h={h}] F {f:?} M {m:?}");
        near(f[0] / 1e6, 2.75, 0.01 * 2.75, "Fx [MN]");
        near(f[1] / 1e6, 3.25, 0.01 * 3.25, "Fy [MN]");
        near(f[2] / 1e6, 0.0, 1e-3, "Fz [MN]");
        near(m[2] / 1e6, 1.5, 0.03 * 1.5, "Mz [MN m]");
    }
}

#[test]
fn force_on_face_keeps_total_and_line_of_action() {
    for (elem, h) in elems() {
        let mut o = bar_opts(elem, h);
        o.load = "max_x".into();
        o.force = [0.0, 0.0, -1000.0];
        let r = run(BAR, &o).report;
        // Face centroid (1, 0, 0.1): M = r x F = (0, 1000, 0).
        near(r.force_n[2], -1000.0, 1e-6, "Fz");
        near(r.force_n[0], 0.0, 1e-6, "Fx");
        near(r.moment_nm[1], 1000.0, 20.0, "My");
        near(r.moment_nm[0], 0.0, 20.0, "Mx");
    }
}

#[test]
fn pressure_on_end_face_matches_p_times_area() {
    for (elem, h) in elems() {
        let mut o = bar_opts(elem, h);
        o.loads = vec![Load::parse_pressure("max_x:2").unwrap()];
        let r = run(BAR, &o).report;
        // 2 MPa * 0.4 * 0.2 m^2 = 160 kN into the part (-x); centroid (1, 0, 0.1): My = -16 kN m.
        near(r.force_n[0], -160_000.0, 160_000.0 * 0.005, "Fx");
        near(r.force_n[1], 0.0, 160_000.0 * 0.005, "Fy");
        near(r.moment_nm[1], -16_000.0, 16_000.0 * 0.03, "My");
    }
}

#[test]
fn torque_is_a_pure_couple() {
    for (elem, h) in elems() {
        let mut o = bar_opts(elem, h);
        o.loads = vec![Load::parse_torque("max_x:500,0,0").unwrap()];
        let r = run(BAR, &o).report;
        near(r.moment_nm[0], 500.0, 500.0 * 0.01, "Mx");
        near(r.force_n[0].hypot(r.force_n[1]).hypot(r.force_n[2]), 0.0, 5.0, "net force [N]");
    }
}

#[test]
fn gravity_weight_follows_the_cad_mass() {
    // Round cylinder: the staircase / tet volume differs from the CAD volume by a few percent.
    let src = "post = cyl(0.3, 3.0, z0=0)\n";
    for (elem, h) in [(ElemKind::Voxel, 0.06), (ElemKind::Tet10, 0.09)] {
        let mut o = FemOptions { fix: "z<0.01".into(), ..base(elem, h) };
        o.loads = vec![Load::parse_gravity("0,0,-9.81").unwrap()];
        let r = run(src, &o).report;
        let want = r.mass_kg * G;
        eprintln!("[gravity {elem:?}] Fz {} vs m g {want} (ratio {:.4})", r.force_n[2], -r.force_n[2] / want);
        // Clamped nodes absorb up to half a cell layer of weight (<= h / (2 L) = 1.5 %).
        assert!(-r.force_n[2] <= want * 1.002 && -r.force_n[2] >= want * (1.0 - 0.02), "weight {} vs {want}", -r.force_n[2]);
    }
}

#[test]
fn load_cases_each_carry_their_own_resultant() {
    for (elem, h) in elems() {
        let mut o = bar_opts(elem, h);
        let case = |name: &str, f: [f64; 3]| LoadCase { name: name.into(), load: "max_x".into(), force: f, loads: vec![] };
        o.cases = vec![case("a", [0.0, 0.0, -400.0]), case("b", [300.0, 100.0, 0.0])];
        let (_, sols) = analyze_script_cases_with_roots(BAR, None, &o, &[]).expect("cases");
        assert_eq!(sols.len(), 2);
        near(sols[0].report.force_n[2], -400.0, 1e-6, "case a Fz");
        near(sols[1].report.force_n[0], 300.0, 1e-6, "case b Fx");
        near(sols[1].report.force_n[1], 100.0, 1e-6, "case b Fy");
        near(sols[1].report.force_n[2], 0.0, 1e-6, "case b Fz (no leakage from case a)");
    }
}

#[test]
fn assembly_gravity_sums_part_masses() {
    // Steel post below an aluminium block, both 100 x 100 x 100 mm; clamped at the bottom.
    let src = "units(\"mm\")\nlow = box(100, 100, 100, z0=0)\nhigh = box(100, 100, 100, z0=100)\n";
    let o = FemOptions {
        fix: "z<0.1".into(),
        loads: vec![Load::parse_gravity("0,0,-9.81").unwrap()],
        voxel: Some(2.5),
        parts: vec![
            PartSpec { name: "low".into(), mat: Some("steel".into()) },
            PartSpec { name: "high".into(), mat: Some("aluminium".into()) },
        ],
        ..FemOptions::default()
    };
    let a = analyze_script_full_with_roots(src, None, &o, &[]).expect("assembly").1;
    let r = &a.cases[0].report;
    let want = r.mass_kg * G;
    eprintln!("[assembly gravity] Fz {} vs m g {want}", r.force_n[2]);
    // Half a cell layer of the clamped bottom is absorbed (1.25 %).
    assert!(-r.force_n[2] <= want * 1.002 && -r.force_n[2] >= want * 0.98, "weight {} vs {want}", -r.force_n[2]);
}

#[test]
fn voxel_pressure_is_integrated_on_the_cad_surface() {
    // Pressure on the bore of a tube: the quadrature points on the CAD triangles are spread with the hex8 shape
    // functions, so the nodal loads already carry the exact resultant and the restore step has nothing to fix.
    let src = "units(\"mm\")\ntube = pipe(ro=20, ri=10, h=60, segs=96)\n";
    let mut o = FemOptions { fix: "z<-29.9".into(), ..base(ElemKind::Voxel, 1.0) };
    o.loads = vec![Load::parse_pressure("r<15:10").unwrap()];
    let r = run(src, &o).report;
    assert!(r.warnings.iter().all(|w| !w.contains("not carried")), "{:?}", r.warnings);
    // 10 MPa on the bore projects to 2 ri L p in each radial direction: net force ~ 0, moment ~ 0
    near(r.force_n[0].hypot(r.force_n[1]), 0.0, 1.0, "net radial force [N]");
}
