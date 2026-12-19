//! CLI: `sculta-fem shell` with inline JSON, exit codes and `--json` output.

use std::process::Command;

const SPEC: &str = r#"{"material":"s235","unit":"mm","nodes":[[0,0,0],[100,0,0],[100,100,0],[0,100,0]],
"quads":[{"n":[0,1,2,3],"t":2.0,"pressure":5000}],"supports":[{"node":0},{"node":3}],
"required_sf":1.5,"criterion":"tresca"}"#;

fn run(args: &[&str]) -> (String, String, bool) {
    let out = Command::new(env!("CARGO_BIN_EXE_sculta-fem")).args(args).output().expect("spawn");
    (
        String::from_utf8_lossy(&out.stdout).into_owned(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
        out.status.success(),
    )
}

#[test]
fn shell_text_and_json() {
    let (out, err, ok) = run(&["shell", SPEC]);
    assert!(ok, "{err}");
    assert!(out.starts_with("SHELL OK") && out.contains("SF=Re/tresca"), "{out}");

    let (out, err, ok) = run(&["shell", SPEC, "--json"]);
    assert!(ok, "{err}");
    let v: serde_json::Value = serde_json::from_str(&out).expect("json report");
    assert_eq!(v["criterion"], "tresca");
    assert_eq!(v["verdict"], "OK");
    assert!(v["safety_factor"].as_f64().unwrap() > 1.5);
}

#[test]
fn shell_bad_spec_fails() {
    let (_, err, ok) = run(&["shell", r#"{"nodes":[]}"#]);
    assert!(!ok);
    assert!(!err.is_empty());
}
