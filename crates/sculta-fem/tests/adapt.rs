//! Adaptive tet10 refinement (`adapt`): Kirsch hole, LE1 and LE10 from a coarse start mesh, plus the conformity
//! of the bisection itself.
//! Run: `cargo test -p sculta-fem --release --test adapt -- --nocapture`.

use sculta_core::math::Vec3;
use sculta_core::{PolyMesh, Scene};
use sculta_fem::tetmesh::{generate, TriGrid};
use sculta_fem::tetrefine::refine;
use sculta_fem::{analyze_script, AxisFix, ElemKind, FemOptions, FemSolution, Load};
use sculta_lang::{eval_script, Dialect};

fn kirsch(h: f64, adapt: usize) -> (f64, FemSolution) {
    let script = "units(\"mm\")\nplate = box(100, 50, 2.5) | move(50, 25, 1.25) | cut(cyl(5, 10, z0=-5, segs=96))\n";
    let sigma_net = 5000.0 / (90.0 * 5.0);
    let o = FemOptions {
        fix: String::new(),
        fix_axes: vec![
            AxisFix::parse("x<0.01:x").expect("axis"),
            AxisFix::parse("y<0.01:y").expect("axis"),
            AxisFix::parse("z<0.01:z").expect("axis"),
        ],
        load: "x>99.99".into(),
        force: [1250.0, 0.0, 0.0],
        voxel: Some(h),
        elem: ElemKind::Tet10,
        adapt,
        ..FemOptions::default()
    };
    let (_, sol) = analyze_script(script, None, &o).expect("kirsch analysis");
    let t = sol.tet.as_ref().expect("tet solution");
    let mut peak = 0.0f64;
    for (i, p) in t.mesh.nodes.iter().enumerate() {
        if t.on_boundary[i] && p.x.hypot(p.y) < 5.0 + 0.5 * h {
            peak = peak.max(sculta_fem::element::von_mises(&t.node_stress[i]) / 1e6);
        }
    }
    (peak / sigma_net, sol)
}

fn quadrant_script(z1: f64) -> String {
    format!(
        "n = 64\nouter = [(3.25*cos(0.5*pi*i/n), 2.75*sin(0.5*pi*i/n)) for i in range(n+1)]\ninner = [(2.0*cos(0.5*pi*i/n), 1.0*sin(0.5*pi*i/n)) for i in range(n, -1, -1)]\nplate = extrude2d(outer + [(0.0, 2.6)] + inner, 0.0, {z1})\n"
    )
}

/// Inverse-distance mean of the node stress sigma_yy (MPa) within one base spacing of `d`.
fn probe(sol: &FemSolution, d: Vec3) -> f64 {
    let t = sol.tet.as_ref().expect("tet solution");
    let hh = sol.report.h;
    let (mut acc, mut wsum) = (0.0, 0.0);
    for (i, p) in t.mesh.nodes.iter().enumerate() {
        let dist = (*p - d).len();
        if dist <= hh {
            let w = 1.0 / (dist * dist + (0.05 * hh).powi(2));
            acc += w * t.node_stress[i][1];
            wsum += w;
        }
    }
    acc / wsum / 1e6
}

fn custom(mut o: FemOptions) -> FemOptions {
    o.material = "custom".into();
    o.e_gpa = Some(210.0);
    o.poisson = Some(0.3);
    o.yield_mpa = Some(1e6);
    o
}

fn le1(h: f64, adapt: usize) -> (f64, FemSolution) {
    let o = custom(FemOptions {
        fix: String::new(),
        fix_axes: vec![
            AxisFix::parse("min_x:x").expect("axis"),
            AxisFix::parse("min_y:y").expect("axis"),
            AxisFix::parse("box(-0.01,2.55,-1,0.01,2.8,1):z").expect("axis"),
        ],
        loads: vec![Load::parse_pressure("sides&r>2.65:-10").expect("load")],
        voxel: Some(h),
        elem: ElemKind::Tet10,
        max_cells: 400_000,
        adapt,
        ..FemOptions::default()
    });
    let (_, sol) = analyze_script(&quadrant_script(0.1), None, &o).expect("LE1");
    (probe(&sol, Vec3::new(2.0, 0.0, 0.05)), sol)
}

fn le10(h: f64, adapt: usize) -> (f64, FemSolution) {
    let o = custom(FemOptions {
        fix: String::new(),
        fix_axes: vec![
            AxisFix::parse("min_x:x").expect("axis"),
            AxisFix::parse("min_y:y").expect("axis"),
            AxisFix::parse("sides&r>2.65:xyz").expect("axis"),
        ],
        loads: vec![Load::parse_pressure("top:1").expect("load")],
        voxel: Some(h),
        elem: ElemKind::Tet10,
        max_cells: 400_000,
        adapt,
        ..FemOptions::default()
    });
    let (_, sol) = analyze_script(&quadrant_script(0.6), None, &o).expect("LE10");
    (probe(&sol, Vec3::new(2.0, 0.0, 0.6)), sol)
}

fn pct(v: f64, r: f64) -> f64 {
    100.0 * (v / r - 1.0)
}

#[test]
fn kirsch_adaptive_from_coarse_start_beats_uniform_fine_with_fewer_dofs() {
    let (kt0, s0) = kirsch(2.5, 0);
    let (kt1, s1) = kirsch(2.5, 4);
    let (kt_f, sf) = kirsch(1.25, 0);
    eprintln!("[kirsch] uniform 2.5: Kt {kt0:.3} ({:+.1}%) {} dofs", pct(kt0, 2.72), s0.report.dofs);
    eprintln!("[kirsch] adaptive 2.5: Kt {kt1:.3} ({:+.1}%) {} dofs | {:?}", pct(kt1, 2.72), s1.report.dofs, s1.report.warnings.last());
    eprintln!("[kirsch] uniform 1.25: Kt {kt_f:.3} ({:+.1}%) {} dofs", pct(kt_f, 2.72), sf.report.dofs);
    assert!(pct(kt1, 2.72).abs() <= 2.0, "adaptive Kirsch Kt {kt1}");
    assert!(pct(kt1, 2.72).abs() < pct(kt0, 2.72).abs());
    assert!(s1.report.dofs * 2 < sf.report.dofs, "adaptive {} dofs vs uniform fine {}", s1.report.dofs, sf.report.dofs);
}

/// Known limitation: the thin LE1 plate has 1-2 lattice cells through its thickness; bisection halves the
/// dihedral angles there, so the quality guard stops the adaptation early. It must still help and never hurt.
#[test]
fn le1_adaptive_improves_the_coarse_start_but_does_not_reach_two_percent() {
    let (v0, s0) = le1(0.1, 0);
    let (v1, s1) = le1(0.1, 8);
    eprintln!("[LE1] uniform 0.1: {v0:.2} ({:+.1}%) {} dofs", pct(v0, 92.7), s0.report.dofs);
    eprintln!("[LE1] adaptive 0.1: {v1:.2} ({:+.1}%) {} dofs | {:?}", pct(v1, 92.7), s1.report.dofs, s1.report.warnings.last());
    assert!(pct(v1, 92.7).abs() < pct(v0, 92.7).abs(), "adaptation must not hurt");
    assert!(pct(v1, 92.7).abs() < 10.0);
    // A start that is already fine enough is left alone (the guard refuses a refinement that creates slivers).
    let (v2, s2) = le1(0.06, 4);
    assert!(pct(v2, 92.7).abs() < 5.0, "LE1 h=0.06 adaptive {v2}");
    assert!(s2.report.warnings.iter().any(|w| w.contains("refused")), "{:?}", s2.report.warnings);
}

/// LE10 error is dominated by the boundary conditions (whole outer wall pinned), not by the mesh: adaptation
/// must not make it worse by more than a few percent points.
#[test]
fn le10_adaptive_does_not_hurt() {
    let (v0, _) = le10(0.15, 0);
    let (v1, s1) = le10(0.15, 4);
    eprintln!("[LE10] uniform {v0:.2} ({:+.1}%), adaptive {v1:.2} ({:+.1}%) | {:?}", pct(v0, -5.38), pct(v1, -5.38), s1.report.warnings.last());
    assert!(pct(v1, -5.38).abs() <= pct(v0, -5.38).abs() + 3.0);
}

fn mesh_of(src: &str) -> PolyMesh {
    let mut s = Scene::new();
    eval_script(&mut s, Dialect::Pipe, src).expect("script");
    let n = s.part_names();
    s.get_part(&n[0]).expect("part").as_ref().clone()
}

#[test]
fn bisection_is_conforming_and_keeps_the_volume() {
    let mesh = mesh_of("units(\"mm\")\nc = cyl(10, 40, segs=64)\n");
    let tm = generate(&mesh, 2.5).expect("mesh");
    let grid = TriGrid::new(&mesh, 5.0);
    // Refine every tet on the x > 0 side.
    let marked: Vec<bool> = tm.tets.iter().map(|t| t.iter().map(|&n| tm.nodes[n as usize].x).sum::<f64>() > 0.0).collect();
    let (r, st) = refine(&tm, &marked, &grid).expect("refine");
    eprintln!("[refine] {} -> {} tets, projected {}, straight {}, dihedral {:.1} -> {:.1}", st.tets_before, st.tets_after, st.projected, st.kept_straight, tm.quality().0, r.quality().0);
    assert!(st.tets_after > st.tets_before);
    // No hanging nodes (finish() rejects a face shared by more than two tets), and the boundary encloses
    // exactly the volume of the tets.
    assert!((r.boundary_volume() - r.stats.total_vol).abs() < 1e-6 * r.stats.total_vol);
    // Projection onto the cylinder surface changes the volume only slightly.
    assert!((r.stats.total_vol / tm.stats.total_vol - 1.0).abs() < 0.01);
    assert!(r.quality().0 > 5.0);
}
