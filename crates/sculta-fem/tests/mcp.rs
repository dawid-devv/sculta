//! MCP stdio server: JSON-RPC round trip against the in-process handler.

use sculta_fem::mcp::{handle_jsonrpc_request_with_roots, tools_list_json};
use serde_json::{json, Value};
use std::path::PathBuf;

fn call(req: Value, roots: &[PathBuf]) -> Value {
    let line = handle_jsonrpc_request_with_roots(&req.to_string(), roots).expect("response expected");
    serde_json::from_str(&line).expect("valid JSON response")
}

fn tool_text(resp: &Value) -> (&str, bool) {
    let r = &resp["result"];
    (r["content"][0]["text"].as_str().expect("text content"), r["isError"].as_bool().expect("isError is a bool"))
}

#[test]
fn initialize_list_call_round_trip() {
    let init = call(json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{}}), &[]);
    assert_eq!(init["result"]["serverInfo"]["name"], "sculta-fem-mcp");

    // Notifications get no response.
    assert!(handle_jsonrpc_request_with_roots(
        &json!({"jsonrpc":"2.0","method":"notifications/initialized"}).to_string(),
        &[]
    )
    .is_none());

    let list = call(json!({"jsonrpc":"2.0","id":2,"method":"tools/list"}), &[]);
    let names: Vec<&str> =
        list["result"]["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["fem_check", "fem_materials", "fem_frame", "fem_shell"]);
    // Token budget guard: ~4 characters per token, budget: at most ~1400 tokens.
    let chars = tools_list_json().to_string().len();
    eprintln!("[mcp] tools/list = {chars} chars (~{} tokens)", chars / 4);
    assert!(chars < 5600, "tools/list grew to {chars} chars");

    let resp = call(
        json!({"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": "units(\"mm\")\nbeam = box(200, 20, 10)",
            "fix": "min_x", "load": "max_x", "force": [0, 0, -100], "voxel": 2.5
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&resp);
    eprintln!("[mcp] fem_check ->\n{text}");
    assert!(!is_err, "{text}");
    assert!(text.starts_with("FEM OK"), "{text}");
    assert!(!text.contains("warn: displacement"), "false displacement warning: {text}");

    let mats = call(
        json!({"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"fem_materials","arguments":{}}}),
        &[],
    );
    let (text, is_err) = tool_text(&mats);
    assert!(!is_err && text.contains("steel") && text.contains("pla"), "{text}");

    let frame = call(
        json!({"jsonrpc":"2.0","id":5,"method":"tools/call","params":{"name":"fem_frame","arguments":{
            "shear": false, "section": {"type": "rect", "b": 10, "h": 20}, "points": [[0,0,0],[200,0,0]],
            "supports": [{"at": [0,0,0], "type": "fixed"}], "loads": [{"at": [200,0,0], "force": [0,0,-100]}]
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&frame);
    assert!(!is_err && text.starts_with("FRAME OK") && text.contains("u_max=0.1905mm"), "{text}");
    let bad = call(
        json!({"jsonrpc":"2.0","id":6,"method":"tools/call","params":{"name":"fem_frame","arguments":{"section": {"type": "rod", "d": 5}}}}),
        &[],
    );
    assert!(tool_text(&bad).1);

    // Frame with linear buckling: Euler column (pinned-free cantilever), load factors are reported.
    let buck = call(
        json!({"jsonrpc":"2.0","id":7,"method":"tools/call","params":{"name":"fem_frame","arguments":{
            "section": {"type": "rect", "b": 10, "h": 20}, "points": [[0,0,0],[0,0,300]], "buckling": 1,
            "supports": [{"at": [0,0,0], "type": "fixed"}], "loads": [{"at": [0,0,300], "force": [0,0,-1000]}]
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&buck);
    assert!(!is_err && text.contains("buckling"), "{text}");

    // Shell: one 100x100x2 mm quad, clamped on x=0, 5 kPa pressure; tresca + SF requirement.
    let shell_args = json!({
        "unit": "mm", "material": "s235",
        "nodes": [[0,0,0],[100,0,0],[100,100,0],[0,100,0]],
        "quads": [{"n": [0,1,2,3], "t": 2.0, "pressure": 5000.0}],
        "supports": [{"node": 0}, {"node": 3}],
        "required_sf": 1.5, "criterion": "tresca", "max_deflection": "L/300"
    });
    let shell = call(
        json!({"jsonrpc":"2.0","id":8,"method":"tools/call","params":{"name":"fem_shell","arguments":shell_args}}),
        &[],
    );
    let (text, is_err) = tool_text(&shell);
    eprintln!("[mcp] fem_shell ->\n{text}");
    assert!(!is_err && text.starts_with("SHELL") && text.contains("SF=Re/tresca"), "{text}");
    let bad = call(
        json!({"jsonrpc":"2.0","id":9,"method":"tools/call","params":{"name":"fem_shell","arguments":{"nodes": []}}}),
        &[],
    );
    assert!(tool_text(&bad).1);
}

#[test]
fn errors_are_reported_not_panicked() {
    let missing = call(
        json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": "box(1,1,1)", "fix": "min_x", "load": "max_x"
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&missing);
    assert!(is_err && text.contains("force"), "{text}");

    let floating = call(
        json!({"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": "units(\"mm\")\nboth = box(10,10,10) | add(box(10,10,10), at=(30,0,0))",
            "fix": "min_x", "load": "max_x", "force": [100, 0, 0], "voxel": 2.5
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&floating);
    assert!(is_err && text.contains("not connected"), "{text}");

    let unknown = call(json!({"jsonrpc":"2.0","id":3,"method":"nope"}), &[]);
    assert_eq!(unknown["error"]["code"], -32601);
    let bad = handle_jsonrpc_request_with_roots("{not json", &[]).unwrap();
    assert!(bad.contains("-32700"));
}

#[test]
fn paths_outside_roots_are_refused() {
    let root = std::env::temp_dir().join("sculta_fem_mcp_root");
    std::fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let outside = std::env::temp_dir().join("sculta_fem_mcp_outside.png");
    let _ = std::fs::remove_file(&outside);

    let resp = call(
        json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": "units(\"mm\")\nbeam = box(200, 20, 10)",
            "fix": "min_x", "load": "max_x", "force": [0, 0, -100], "voxel": 5,
            "heatmap": outside.to_string_lossy()
        }}}),
        std::slice::from_ref(&root),
    );
    let (text, is_err) = tool_text(&resp);
    assert!(is_err && text.contains("outside the allowed"), "{text}");
    assert!(!outside.exists(), "output must not be written outside the roots");

    let inside = root.join("heat.png");
    let ok = call(
        json!({"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": "units(\"mm\")\nbeam = box(200, 20, 10)",
            "fix": "min_x", "load": "max_x", "force": [0, 0, -100], "voxel": 5,
            "heatmap": inside.to_string_lossy()
        }}}),
        std::slice::from_ref(&root),
    );
    let (text, is_err) = tool_text(&ok);
    assert!(!is_err && text.contains("blue->red"), "{text}");
    assert!(inside.metadata().unwrap().len() > 1000);
    let _ = std::fs::remove_file(&inside);
}

#[test]
fn pressure_torque_gravity_work_without_load_and_force() {
    let code = "units(\"mm\")\nshaft = cyl(10, 40, segs=32)";
    let torque = call(
        json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": code, "fix": "bottom", "torque": ["top:0,0,5"], "voxel": 2
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&torque);
    eprintln!("[mcp] torque ->\n{text}");
    assert!(!is_err && text.starts_with("FEM OK"), "{text}");
    assert!(text.contains("torque@top") && text.contains("M="), "{text}");

    let combo = call(
        json!({"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": code, "fix": "bottom", "pressure": "top:1", "gravity": [0, 0, -9.81], "voxel": 2
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&combo);
    eprintln!("[mcp] pressure+gravity ->\n{text}");
    assert!(!is_err && text.starts_with("FEM OK"), "{text}");
    assert!(text.contains("pressure@top") && text.contains("gravity") && text.contains("total F="), "{text}");

    // Bad load strings are an error result, not a panic.
    let bad = call(
        json!({"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": code, "fix": "bottom", "pressure": ["top"], "voxel": 2
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&bad);
    assert!(is_err, "{text}");

    // No load of any kind is rejected.
    let none = call(
        json!({"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": code, "fix": "bottom", "voxel": 2
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&none);
    assert!(is_err && text.contains("no loads"), "{text}");
}

#[test]
fn fix_axes_work_without_fix() {
    let code = "units(\"mm\")\nshaft = cyl(10, 40, segs=32)";
    let resp = call(
        json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": code, "fix_axes": ["bottom:xyz"], "gravity": [0, 0, -9.81], "voxel": 2
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&resp);
    assert!(!is_err && text.starts_with("FEM OK") && text.contains("fix=bottom:xyz"), "{text}");

    // Radial seat about Z on the lower end + axial stop: warns about the free rotation.
    let radial = call(
        json!({"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": code, "fix_axes": ["r>9&!top&!bottom:r", "bottom:z"], "pressure": ["top:1"], "voxel": 2
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&radial);
    eprintln!("[mcp] radial ->\n{text}");
    assert!(!is_err && text.contains("rotation about Z"), "{text}");

    for bad in ["bottom:q", "bottom", ":xy"] {
        let resp = call(
            json!({"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"fem_check","arguments":{
                "code": code, "fix_axes": [bad], "gravity": [0, 0, -9.81], "voxel": 2
            }}}),
            &[],
        );
        let (_, is_err) = tool_text(&resp);
        assert!(is_err, "{bad} must be rejected");
    }
    let none = call(
        json!({"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": code, "gravity": [0, 0, -9.81], "voxel": 2
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&none);
    assert!(is_err && text.contains("fix"), "{text}");
}

#[test]
fn load_cases_and_deformed_through_mcp() {
    let dir = std::env::temp_dir().join(format!("sculta-fem-mcp-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let png = dir.join("def.png");
    let resp = call(
        json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": "units(\"mm\")\nbeam = box(200, 20, 10)",
            "fix": "min_x", "voxel": 2.5, "gravity": [0, 0, -9.81],
            "cases": [
                {"name": "tip100", "load": "max_x", "force": [0, 0, -100]},
                {"name": "tip20", "load": "max_x", "force": [0, 0, -20]}
            ],
            "deformed": png.to_str().unwrap()
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&resp);
    eprintln!("[mcp] cases ->\n{text}");
    assert!(!is_err, "{text}");
    assert!(text.starts_with("FEM 2 cases") && text.contains("case tip100:") && text.contains("case tip20:"), "{text}");
    assert!(text.contains("\nworst: tip100 SF="), "{text}");
    assert!(text.contains("deformed:") && text.contains("(case tip100)"), "{text}");
    let bytes = std::fs::read(&png).unwrap();
    assert!(bytes.starts_with(&[0x89, b'P', b'N', b'G']) && bytes.len() < 400_000);
    std::fs::remove_dir_all(&dir).ok();

    for (cases, needle) in [
        (json!([]), "non-empty array"),
        (json!([{"name": "a", "load": "max_x"}]), "go together"),
        (json!([{"name": "a", "pressure": ["max_x:1"]}, {"name": "a", "pressure": ["max_x:2"]}]), "duplicate"),
        (json!("x"), "non-empty array"),
    ] {
        let r = call(
            json!({"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"fem_check","arguments":{
                "code": "units(\"mm\")\nbeam = box(200, 20, 10)", "fix": "min_x", "voxel": 5, "cases": cases
            }}}),
            &[],
        );
        let (text, is_err) = tool_text(&r);
        assert!(is_err && text.contains(needle), "{needle}: {text}");
    }
}

#[test]
fn modes_through_mcp() {
    let dir = std::env::temp_dir().join(format!("sculta_fem_modes_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let png = dir.join("mode2.png");
    let args = json!({
        "code": "units(\"mm\")\nbeam = box(200, 20, 10)", "fix": "min_x", "modes": 3, "voxel": 4,
        "mode_png": png.to_str().unwrap(), "mode": 2
    });
    let r = call(json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":args}}), &[]);
    let (text, is_err) = tool_text(&r);
    assert!(!is_err, "{text}");
    assert!(text.contains("MODAL") && text.contains("mode 3:") && text.contains("Hz") && text.contains("critical speed"), "{text}");
    assert!(text.contains("mode 2:") && std::fs::read(&png).unwrap().starts_with(b"\x89PNG"));

    // Free-free (no fix, no loads): rigid modes are listed.
    let args = json!({"code": "units(\"mm\")\nbeam = box(200, 20, 10)", "modes": 2, "voxel": 5});
    let r = call(json!({"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"fem_check","arguments":args}}), &[]);
    let (text, is_err) = tool_text(&r);
    assert!(!is_err && text.contains("rigid-body motion"), "{text}");

    // Errors stay errors: too many modes, mode out of range, mode_png without modes, no fix without modes.
    for bad in [
        json!({"code": "units(\"mm\")\nbeam = box(200, 20, 10)", "fix": "min_x", "modes": 500}),
        json!({"code": "units(\"mm\")\nbeam = box(200, 20, 10)", "fix": "min_x", "modes": 2, "mode": 3}),
        json!({"code": "units(\"mm\")\nbeam = box(200, 20, 10)", "fix": "min_x", "mode_png": "x.png"}),
        json!({"code": "units(\"mm\")\nbeam = box(200, 20, 10)", "load": "max_x", "force": [0, 0, -1]}),
    ] {
        let r = call(json!({"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"fem_check","arguments":bad}}), &[]);
        let (text, is_err) = tool_text(&r);
        assert!(is_err && text.starts_with("ERR:"), "{text}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn assembly_parts_through_mcp() {
    let code = "units(\"mm\")\nbracket = box(50, 30, 10, z0=0) | cut(cyl(5, 20, z0=-5), at=[(10, 0, 0)])\npin = cyl(5, 16, z0=-3) | move(10, 0, 0)\n";
    let args = json!({
        "code": code, "parts": [{"name": "bracket", "mat": "pla"}, {"name": "pin", "mat": "steel"}],
        "fix": "part:bracket:x<-24.9", "load": "part:pin:z>12.9", "force": [0, -300, 0], "voxel": 2
    });
    let r = call(json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":args}}), &[]);
    let (text, is_err) = tool_text(&r);
    assert!(!is_err, "{text}");
    assert!(text.contains("assembly of 2 parts") && text.contains("part bracket") && text.contains("part pin") && text.contains("WORST"), "{text}");
    for bad in [
        json!({"code": code, "parts": [], "fix": "min_x", "load": "max_x", "force": [0, 0, -1]}),
        json!({"code": code, "parts": [{"name": "bracket"}, {"mat": "pla"}], "fix": "min_x", "load": "max_x", "force": [0, 0, -1]}),
        json!({"code": code, "parts": [{"name": "bracket"}, {"name": "pin"}], "part": "pin", "fix": "min_x", "load": "max_x", "force": [0, 0, -1]}),
        json!({"code": code, "fix": "min_x", "load": "max_x", "force": [0, 0, -1]}),
    ] {
        let r = call(json!({"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"fem_check","arguments":bad}}), &[]);
        let (text, is_err) = tool_text(&r);
        assert!(is_err && text.starts_with("ERR:"), "{text}");
    }
}

#[test]
fn converge_and_vtk_arguments() {
    let vtk = std::env::temp_dir().join("sculta_fem_mcp_test.vtk");
    let resp = call(
        json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":{
            "code": "units(\"mm\")\nbeam = box(240, 24, 12)", "fix": "min_x", "load": "max_x", "force": [0, 0, -100],
            "voxel": 2.0, "converge": true, "vtk": vtk.to_str().unwrap()
        }}}),
        &[],
    );
    let (text, is_err) = tool_text(&resp);
    assert!(!is_err && text.contains("converge:") && text.contains("-> stable") && text.contains("vtk:"), "{text}");
    let body = std::fs::read_to_string(&vtk).unwrap();
    assert!(body.starts_with("# vtk DataFile Version 3.0") && body.contains("CELL_TYPES"));
    let _ = std::fs::remove_file(&vtk);
}

fn check(args: Value) -> (String, bool) {
    let r = call(json!({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"fem_check","arguments":args}}), &[]);
    let (t, e) = tool_text(&r);
    (t.to_string(), e)
}

#[test]
fn agent_mistakes_get_actionable_answers() {
    let blk = "units(\"mm\")\nblock = box(60, 30, 20, z0=0)\n";
    // no support: says what to give
    let (t, e) = check(json!({"code": blk, "load": "max_x", "force": [0, 0, -1]}));
    assert!(e && t.contains("\"min_x\"") && t.contains("fix_axes"), "{t}");
    // wrong argument name is an error with a hint, not silently ignored
    let (t, e) = check(json!({"code": blk, "fix": "min_x", "load": "max_x", "force": [0, 0, -1], "poisson": 0.3}));
    assert!(e && t.contains("unknown argument 'poisson'") && t.contains("use nu"), "{t}");
    // 'material' is accepted as the alias of 'mat'
    let (t, e) = check(json!({"code": blk, "fix": "min_x", "load": "max_x", "force": [0, 0, -1], "material": "aluminium", "voxel": 5}));
    assert!(!e && t.contains("aluminium"), "{t}");
    // selector outside the part: the extent is in the message
    let (t, e) = check(json!({"code": blk, "fix": "min_x", "load": "x>50", "force": [0, 0, -1]}));
    assert!(e && t.contains("Part extent: x -30"), "{t}");
    // force of the wrong type
    let (t, e) = check(json!({"code": blk, "fix": "min_x", "load": "max_x", "force": "0,0,-1"}));
    assert!(e && t.contains("must be an array"), "{t}");
    // missing units(): the verdict line itself says so
    let (t, e) = check(json!({"code": "s = cyl(10, 200, z0=0)\n", "fix": "bottom", "torque": ["top:0,0,30"], "voxel": 5}));
    assert!(!e && t.lines().next().unwrap().contains("UNITS?"), "{t}");
    // verdict, SF and peak stress are on the first line
    let (t, _) = check(json!({"code": blk, "fix": "min_x", "load": "max_x", "force": [0, 0, -100], "voxel": 5}));
    let head = t.lines().next().unwrap();
    assert!(head.starts_with("FEM OK | SF=") && head.contains("surface vm max=") && head.contains("u_max="), "{head}");
}
