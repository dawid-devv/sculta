//! A pressure on a curved wall of a thin plate must carry the full resultant: boundary facets next to the sharp
//! top / bottom edges used to be matched to the neighbouring face and dropped (15 % load loss on LE1, plus a
//! spurious axial resultant).

use sculta_fem::{analyze_script, AxisFix, ElemKind, FemOptions, Load};

#[test]
fn pressure_on_thin_curved_wall_keeps_its_resultant() {
    let script = "n = 64\nouter = [(3.25*cos(0.5*pi*i/n), 2.75*sin(0.5*pi*i/n)) for i in range(n+1)]\ninner = [(2.0*cos(0.5*pi*i/n), 1.0*sin(0.5*pi*i/n)) for i in range(n, -1, -1)]\nplate = extrude2d(outer + [(0.0, 2.6)] + inner, 0.0, 0.1)\n";
    let o = FemOptions {
        fix: String::new(),
        fix_axes: vec![AxisFix::parse("min_x:x").unwrap(), AxisFix::parse("min_y:y").unwrap(), AxisFix::parse("box(-0.01,2.55,-1,0.01,2.8,1):z").unwrap()],
        loads: vec![Load::parse_pressure("sides&r>2.65:-10").unwrap()],
        voxel: Some(0.09),
        elem: ElemKind::Tet10,
        max_cells: 400_000,
        material: "custom".into(),
        e_gpa: Some(210.0),
        poisson: Some(0.3),
        yield_mpa: Some(1e6),
        ..FemOptions::default()
    };
    let (_, sol) = analyze_script(script, None, &o).unwrap();
    let f = sol.report.force_n;
    let mag = (f[0] * f[0] + f[1] * f[1]).sqrt();
    eprintln!("[tetload] force {f:?}");
    // Outer wall of the quarter ellipse: Fx = p t 2.75 = 2.75 MN, Fy = p t 3.25 = 3.25 MN (projected areas).
    assert!(f[2].abs() < 1e-6 * mag, "spurious axial resultant {} N", f[2]);
    assert!((f[0] / 1e6 - 2.75).abs() < 1e-3 && (f[1] / 1e6 - 3.25).abs() < 1e-3, "F {:?} MN", f);
}
