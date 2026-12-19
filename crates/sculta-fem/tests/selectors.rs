//! `near(x,y,z,r)` and `box(x0,y0,z0,x1,y1,z1)` patch selectors for loads and fixes.

#![expect(clippy::unwrap_used, reason = "test helpers")]

use sculta_fem::bc::parse_selector;
use sculta_fem::{analyze_script, AxisFix, FemOptions, Load};

// Tube with the outer wall split every 3 mm along z (a selector tests whole faces, so long faces cannot form a patch).
const TUBE: &str = "units(\"mm\")\ntube = revolve([(10,-30),(20,-30),(20,-9),(20,-6),(20,-3),(20,0),(20,3),(20,6),(20,9),(20,30),(10,30)], segs=96)\n";

fn run(fix: &str, load: &str, h: f64) -> sculta_fem::FemReport {
    let o = FemOptions { fix: fix.into(), load: load.into(), force: [0.0, 0.0, -100.0], voxel: Some(h), ..FemOptions::default() };
    let (_, sol) = analyze_script(TUBE, None, &o).unwrap();
    eprintln!("{}", sol.report.summary());
    sol.report
}

#[test]
fn force_on_near_patch_equals_resultant_and_balances() {
    for load in ["near(20,0,0,5)", "box(15,-4,-3,25,4,3)", "near(20,0,0,5)|near(-20,0,0,5)"] {
        let r = run("near(0,0,-30,25)", load, 1.5);
        assert!(r.loaded_nodes > 0, "{load}: nothing loaded");
        // total force is exactly the requested resultant and the support reaction balances it
        assert!((r.force_n[2] + 100.0).abs() < 1e-9 && r.force_n[0].abs() < 1e-9, "{load}: {:?}", r.force_n);
        assert!((r.reaction_n[2] - 100.0).abs() < 1e-6 * 100.0, "{load}: {:?}", r.reaction_n);
        assert!(r.equilibrium_error < 1e-6, "{load}: eq {}", r.equilibrium_error);
    }
}

#[test]
fn patch_selectors_parse_and_reject_garbage() {
    assert!(parse_selector("near(1,2,3,4)").is_ok());
    assert!(parse_selector("box(0,0,0,1,1,1)&z>0").is_ok());
    assert!(parse_selector("near(1,2,3)").is_err());
    assert!(parse_selector("near(1,2,3,-1)").is_err());
    assert!(parse_selector("box(a,0,0,1,1,1)").is_err());
}

#[test]
fn line_selector_parses_and_matches_edge_strip() {
    assert!(parse_selector("line(0,0,0,10,0,0,0.5)").is_ok());
    assert!(parse_selector("line(0,0,0,10,0,0)").is_err());
    assert!(parse_selector("line(0,0,0,10,0,0,0)").is_err());
    let o = FemOptions {
        fix: "min_x".into(),
        fix_axes: vec![AxisFix::parse("line(0,-5,-5,0,-5,5,0.1):z").expect("axis fix")],
        loads: vec![Load::parse_pressure("top:1").expect("pressure")],
        voxel: Some(1.0),
        ..FemOptions::default()
    };
    // face-level selector: a plain box has no faces whose vertices all sit on the edge, so it must say so clearly
    let r = analyze_script("units(\"mm\")\nb = box(10, 10, 10)\n", None, &o);
    assert!(r.is_err());
}
