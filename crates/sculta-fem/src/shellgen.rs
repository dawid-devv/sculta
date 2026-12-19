//! Mesh generators for `fem_shell` / `sculta-fem shell`, so an agent does not have to write nodes and quads.
//!
//! `"mesh": {"type": "plate"|"cylinder"|"profile", ...}` is expanded into `nodes` / `quads` before the normal
//! shell input is parsed. Supports and loads may then name a node set instead of a node:
//! `{"set":"x0"}` (all six DOFs fixed unless `fixed` is given), `{"set":"x1","force":[0,0,-100]}` (total force, spread
//! by edge length; `set:"face"` spreads by area), `{"near":[x,y,z]}` picks the node closest to a point. A set may be
//! written `edge:x0`. Whole-surface pressure is `mesh.pressure` (Pa along the element normal).
//!
//! * `plate`: `a`, `b`, `n`, `m`, `t` in the xy plane, `0..a` by `0..b`, normal `+z`. Sets `x0 x1 y0 y1 face`.
//! * `cylinder`: `r`, `l`, `n` (circumferential), `m` (axial), `t`, optional `angle` in degrees (default 360), axis
//!   `z`, `0..l`, normal outward. Sets `z0 z1 face`, plus `a0 a1` (the two straight edges) for a partial angle.
//! * `profile`: sheet-metal section extruded along `x` for `l` with `m` elements: `shape` `box` (`b` wide in y, `h`
//!   high in z, centred, normal outward), `L`, `U`, `hat` (`b`, `h`, flange `c`; section origin at the lower left
//!   corner), `t`, and `nb` / `nh` elements across the widths / heights (default `n`). Sets `x0 x1 face`.

use serde_json::{json, Value};
use std::collections::BTreeMap;

type V3 = [f64; 3];
type Obj = serde_json::Map<String, Value>;

struct Mesh {
    nodes: Vec<V3>,
    quads: Vec<[usize; 4]>,
    sets: BTreeMap<String, Vec<usize>>,
}

fn num(o: &Obj, k: &str, default: Option<f64>) -> Result<f64, String> {
    match o.get(k) {
        Some(v) => v.as_f64().filter(|x| x.is_finite()).ok_or_else(|| format!("mesh.{k} must be a number")),
        None => default.ok_or_else(|| format!("mesh.{k} is missing")),
    }
}

fn count(o: &Obj, k: &str, default: Option<usize>) -> Result<usize, String> {
    let n = num(o, k, default.map(|d| d as f64))?;
    if n.fract() != 0.0 || !(1.0..=2000.0).contains(&n) {
        return Err(format!("mesh.{k} must be an integer in 1..=2000"));
    }
    Ok(n as usize)
}

fn plate(o: &Obj) -> Result<Mesh, String> {
    let (a, b) = (num(o, "a", None)?, num(o, "b", None)?);
    let (n, m) = (count(o, "n", None)?, count(o, "m", None)?);
    let id = |i: usize, j: usize| i + (n + 1) * j;
    let mut nodes = Vec::new();
    for j in 0..=m {
        for i in 0..=n {
            nodes.push([a * i as f64 / n as f64, b * j as f64 / m as f64, 0.0]);
        }
    }
    let mut quads = Vec::new();
    for j in 0..m {
        for i in 0..n {
            quads.push([id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)]);
        }
    }
    let mut sets = BTreeMap::new();
    sets.insert("x0".to_string(), (0..=m).map(|j| id(0, j)).collect());
    sets.insert("x1".to_string(), (0..=m).map(|j| id(n, j)).collect());
    sets.insert("y0".to_string(), (0..=n).map(|i| id(i, 0)).collect());
    sets.insert("y1".to_string(), (0..=n).map(|i| id(i, m)).collect());
    Ok(Mesh { nodes, quads, sets })
}

fn cylinder(o: &Obj) -> Result<Mesh, String> {
    let (r, l) = (num(o, "r", None)?, num(o, "l", None)?);
    let (n, m) = (count(o, "n", None)?, count(o, "m", None)?);
    let ang = num(o, "angle", Some(360.0))?;
    if !(ang > 0.0 && ang <= 360.0) {
        return Err("mesh.angle must be in (0, 360] degrees".into());
    }
    let full = (ang - 360.0).abs() < 1e-9;
    let nc = if full { n } else { n + 1 };
    let id = |i: usize, j: usize| (i % nc) + nc * j;
    let mut nodes = Vec::new();
    for j in 0..=m {
        for i in 0..nc {
            let th = ang.to_radians() * i as f64 / n as f64;
            nodes.push([r * th.cos(), r * th.sin(), l * j as f64 / m as f64]);
        }
    }
    let mut quads = Vec::new();
    for j in 0..m {
        for i in 0..n {
            quads.push([id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)]);
        }
    }
    let mut sets = BTreeMap::new();
    sets.insert("z0".to_string(), (0..nc).map(|i| id(i, 0)).collect());
    sets.insert("z1".to_string(), (0..nc).map(|i| id(i, m)).collect());
    if !full {
        sets.insert("a0".to_string(), (0..=m).map(|j| id(0, j)).collect());
        sets.insert("a1".to_string(), (0..=m).map(|j| id(n, j)).collect());
    }
    Ok(Mesh { nodes, quads, sets })
}

fn profile(o: &Obj) -> Result<Mesh, String> {
    let shape = o.get("shape").and_then(Value::as_str).ok_or("mesh.shape is missing (box|L|U|hat)")?;
    let (b, h) = (num(o, "b", None)?, num(o, "h", None)?);
    let l = num(o, "l", None)?;
    let m = count(o, "m", None)?;
    let n = count(o, "n", Some(4))?;
    let (nb, nh) = (count(o, "nb", Some(n))?, count(o, "nh", Some(n))?);
    // corner points of the section (y, z) and the element count of every segment
    let (pts, segs, closed): (Vec<[f64; 2]>, Vec<usize>, bool) = match shape.to_ascii_lowercase().as_str() {
        "box" => (
            vec![[b / 2.0, -h / 2.0], [b / 2.0, h / 2.0], [-b / 2.0, h / 2.0], [-b / 2.0, -h / 2.0]],
            vec![nh, nb, nh, nb],
            true,
        ),
        "l" => (vec![[0.0, h], [0.0, 0.0], [b, 0.0]], vec![nh, nb], false),
        "u" => (vec![[0.0, h], [0.0, 0.0], [b, 0.0], [b, h]], vec![nh, nb, nh], false),
        "hat" => {
            let c = num(o, "c", None)?;
            let nc = count(o, "nc", Some(2.max(n / 2)))?;
            (vec![[-c, h], [0.0, h], [0.0, 0.0], [b, 0.0], [b, h], [b + c, h]], vec![nc, nh, nb, nh, nc], false)
        }
        other => return Err(format!("mesh.shape '{other}' (box|L|U|hat)")),
    };
    let mut ring: Vec<[f64; 2]> = Vec::new();
    for (c, &cnt) in segs.iter().enumerate() {
        let (p, q) = (pts[c], pts[(c + 1) % pts.len()]);
        for k in 0..cnt {
            let s = k as f64 / cnt as f64;
            ring.push([p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])]);
        }
    }
    if !closed {
        ring.push(pts[segs.len()]);
    }
    let nr = ring.len();
    let id = |i: usize, k: usize| i * nr + if closed { k % nr } else { k };
    let mut nodes = Vec::new();
    for i in 0..=m {
        for p in &ring {
            nodes.push([l * i as f64 / m as f64, p[0], p[1]]);
        }
    }
    let ne = if closed { nr } else { nr - 1 };
    let mut quads = Vec::new();
    for i in 0..m {
        for k in 0..ne {
            quads.push([id(i, k), id(i + 1, k), id(i + 1, k + 1), id(i, k + 1)]);
        }
    }
    let mut sets = BTreeMap::new();
    sets.insert("x0".to_string(), (0..nr).map(|k| id(0, k)).collect());
    sets.insert("x1".to_string(), (0..nr).map(|k| id(m, k)).collect());
    Ok(Mesh { nodes, quads, sets })
}

fn dist(mesh: &Mesh, a: usize, b: usize) -> f64 {
    let (p, q) = (mesh.nodes[a], mesh.nodes[b]);
    ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
}

/// Node weights of a set: edge-length tributaries (`face`: element-area tributaries).
fn weights(mesh: &Mesh, set: &str) -> Vec<(usize, f64)> {
    let mut w: BTreeMap<usize, f64> = BTreeMap::new();
    if set == "face" {
        for q in &mesh.quads {
            let (p0, p1, p2, p3) = (mesh.nodes[q[0]], mesh.nodes[q[1]], mesh.nodes[q[2]], mesh.nodes[q[3]]);
            let u = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
            let v = [p3[0] - p1[0], p3[1] - p1[1], p3[2] - p1[2]];
            let cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
            let area = 0.5 * (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();
            for &n in q {
                *w.entry(n).or_insert(0.0) += area / 4.0;
            }
        }
    } else if let Some(nodes) = mesh.sets.get(set) {
        let inset: std::collections::BTreeSet<usize> = nodes.iter().copied().collect();
        for q in &mesh.quads {
            for k in 0..4 {
                let (a, b) = (q[k], q[(k + 1) % 4]);
                if inset.contains(&a) && inset.contains(&b) {
                    let half = 0.5 * dist(mesh, a, b);
                    *w.entry(a).or_insert(0.0) += half;
                    *w.entry(b).or_insert(0.0) += half;
                }
            }
        }
    }
    w.into_iter().collect()
}

fn set_name(v: &Value) -> Option<String> {
    v.get("set").and_then(Value::as_str).map(|s| s.strip_prefix("edge:").unwrap_or(s).to_string())
}

fn nearest(mesh: &Mesh, p: &Value) -> Result<usize, String> {
    let a = p.as_array().filter(|a| a.len() == 3).ok_or("'near' must be [x,y,z]")?;
    let q = [0, 1, 2].map(|i| a[i].as_f64().unwrap_or(0.0));
    let d2 = |n: &V3| (n[0] - q[0]).powi(2) + (n[1] - q[1]).powi(2) + (n[2] - q[2]).powi(2);
    (0..mesh.nodes.len())
        .min_by(|&i, &j| d2(&mesh.nodes[i]).total_cmp(&d2(&mesh.nodes[j])))
        .ok_or_else(|| "empty mesh".to_string())
}

fn unknown_set(mesh: &Mesh, name: &str) -> String {
    let mut names: Vec<&str> = mesh.sets.keys().map(String::as_str).collect();
    names.push("face");
    format!("unknown node set '{name}' (this mesh has: {}; or use near:[x,y,z])", names.join(", "))
}

/// Expand `mesh` (if present) into `nodes` / `quads` and resolve `set` / `near` in `supports` and `loads`.
pub fn expand(v: &mut Value) -> Result<(), String> {
    let Some(spec) = v.get("mesh").cloned() else {
        return Ok(());
    };
    if v.get("nodes").is_some() {
        return Err("give either 'mesh' (generated) or 'nodes' (explicit), not both".into());
    }
    let o = spec.as_object().ok_or("'mesh' must be an object {type: plate|cylinder|profile, ...}")?;
    let kind = o.get("type").and_then(Value::as_str).ok_or("mesh.type is missing (plate|cylinder|profile)")?;
    let mesh = match kind {
        "plate" => plate(o)?,
        "cylinder" => cylinder(o)?,
        "profile" => profile(o)?,
        other => return Err(format!("mesh.type '{other}' (plate|cylinder|profile)")),
    };
    let t = num(o, "t", None)?;
    let p = num(o, "pressure", Some(0.0))?;
    if t <= 0.0 {
        return Err("mesh.t (thickness) must be > 0".into());
    }
    let nodes: Vec<Value> = mesh.nodes.iter().map(|n| json!(n)).collect();
    let quads: Vec<Value> = mesh.quads.iter().map(|q| json!({"n": q, "t": t, "pressure": p})).collect();

    let mut supports = Vec::new();
    for s in v.get("supports").and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default() {
        let ids: Vec<usize> = if let Some(name) = set_name(s) {
            match mesh.sets.get(&name) {
                Some(ids) => ids.clone(),
                None if name == "face" => (0..mesh.nodes.len()).collect(),
                None => return Err(unknown_set(&mesh, &name)),
            }
        } else if let Some(pt) = s.get("near") {
            vec![nearest(&mesh, pt)?]
        } else {
            supports.push(s.clone());
            continue;
        };
        for n in ids {
            let mut e = s.clone();
            if let Some(eo) = e.as_object_mut() {
                eo.remove("set");
                eo.remove("near");
                eo.insert("node".into(), json!(n));
            }
            supports.push(e);
        }
    }
    let mut loads = Vec::new();
    for l in v.get("loads").and_then(Value::as_array).map(Vec::as_slice).unwrap_or_default() {
        let vec3 = |k: &str| -> V3 {
            l.get(k)
                .and_then(Value::as_array)
                .map(|a| [0, 1, 2].map(|i| a.get(i).and_then(Value::as_f64).unwrap_or(0.0)))
                .unwrap_or([0.0; 3])
        };
        if let Some(name) = set_name(l) {
            if name != "face" && !mesh.sets.contains_key(&name) {
                return Err(unknown_set(&mesh, &name));
            }
            let w = weights(&mesh, &name);
            let total: f64 = w.iter().map(|x| x.1).sum();
            if total <= 0.0 {
                return Err(format!("node set '{name}' has no length to spread a load over"));
            }
            let (f, mo) = (vec3("force"), vec3("moment"));
            for (n, wi) in w {
                let s = wi / total;
                loads.push(json!({"node": n, "force": f.map(|x| x * s), "moment": mo.map(|x| x * s)}));
            }
        } else if let Some(pt) = l.get("near") {
            loads.push(json!({"node": nearest(&mesh, pt)?, "force": vec3("force"), "moment": vec3("moment")}));
        } else {
            loads.push(l.clone());
        }
    }
    if let Some(root) = v.as_object_mut() {
        root.remove("mesh");
        root.insert("nodes".into(), Value::Array(nodes));
        root.insert("quads".into(), Value::Array(quads));
        root.insert("supports".into(), Value::Array(supports));
        root.insert("loads".into(), Value::Array(loads));
    }
    Ok(())
}
