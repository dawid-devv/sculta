//! Opt-in JSON-RPC 2.0 stdio MCP server for `sculta-fem` (3 tools, compact text results).

use crate::{
    cases_summary, heatmap_scale_mpa, list_materials, render_deformed_png,
    render_stress_png, AxisFix, FemOptions, Load, LoadCase,
};
use serde_json::{json, Value};
use std::io::{self, Write};
use std::path::PathBuf;

/// Largest solid-cell budget an MCP call may request.
const MAX_CELLS_LIMIT: usize = 400_000;
const HEATMAP_SIZE: usize = 768;
/// Most load cases one call may solve.
const MAX_CASES: usize = 16;

fn core_tools() -> Value {
    json!([
        {
            "name": "fem_check",
            "description": "Linear-elastic strength check of a Sculta part (start the script with units(\"mm\")): verdict, SF, stress, displacement. Needs fix + load. Selectors: min_x..max_z|top|bottom|tag:NAME|x<V|x>V|y..|z..|r<V|r>V (dist. from Z; rx, ry)|near(x,y,z,r)|box(x0,y0,z0,x1,y1,z1): EVERY face vertex inside; combine a&b, a|b, !a. Loads (>= 1): load+force (total N), pressure \"SEL:MPA\", torque \"SEL:Tx,Ty,Tz[@x,y,z]\" (N*m), gravity [gx,gy,gz] m/s2, delta_t. Unknown arguments are errors.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "code": { "type": "string", "description": "Sculta-Pipe script" },
                    "path": { "type": "string", "description": "script file" },
                    "part": { "type": "string", "description": "part name if the script defines several" },
                    "parts": { "type": "array", "description": "assembly [{name,mat}]; part:NAME:SEL", "items": { "type": "object" } },
                    "fix": { "type": "string", "description": "clamped faces" },
                    "fix_axes": { "type": "array", "items": { "type": "string" }, "description": "partial \"SEL:xy\" (x,y,z,r)" },
                    "load": { "type": "string", "description": "loaded faces" },
                    "force": { "type": "array", "items": { "type": "number" }, "minItems": 3, "maxItems": 3 },
                    "pressure": { "type": "array", "items": { "type": "string" } },
                    "torque": { "type": "array", "items": { "type": "string" } },
                    "gravity": { "type": "array", "items": { "type": "number" }, "minItems": 3, "maxItems": 3 },
                    "density": { "type": "number", "description": "kg/m3 override" },
                    "delta_t": { "description": "K, or \"DT:gx,gy,gz[,gr]@x,y,z\" (K/unit)" },
                    "alpha": { "type": "number", "description": "1/K override" },
                    "material": { "type": "string", "description": "steel default, alias mat; see fem_materials" },
                    "e_gpa": { "type": "number" },
                    "nu": { "type": "number" },
                    "yield_mpa": { "type": "number" },
                    "voxel": { "type": "number", "description": "voxel edge / tet10 spacing" },
                    "elem": { "type": "string", "description": "voxel | tet10 (curved, slower; one part)" },
                    "max_cells": { "type": "integer" },
                    "adapt": { "type": "integer", "description": "tet10: adaptive refinement cycles (0-8)" },
                    "required_sf": { "type": "number", "description": "default 1.5" },
                    "criterion": { "type": "string", "description": "von_mises (default)|tresca" },
                    "converge": { "type": "boolean", "description": "re-solve at 1.5h, verdict" },
                    "precond": { "type": "string", "description": "jacobi|mg (multigrid)" },
                    "cases": { "type": "array", "description": "load cases [{name,load,force,...}]", "items": { "type": "object" } },
                    "modes": { "type": "integer", "description": "N lowest vibration modes; no loads = modal only" },
                    "mode_png": { "type": "string", "description": "PNG of mode `mode`" },
                    "mode": { "type": "integer" },
                    "heatmap": { "type": "string", "description": "PNG path (worst case)" },
                    "vtk": { "type": "string", "description": "ParaView .vtk path" },
                    "deformed": { "type": "string", "description": "PNG of displaced shape" },
                    "view": { "type": "string", "description": "iso|quad|front|top|..." }
                },
                "required": []
            }
        },
        {
            "name": "fem_materials",
            "description": "List material presets (E, nu, yield, density, alpha).",
            "inputSchema": { "type": "object", "properties": {} }
        }
    ])
}

fn frame_tool() -> Value {
    json!({
            "name": "fem_frame",
            "description": "Beam/frame check of a polyline: reactions, stress, SF, buckling.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "unit": { "type": "string", "description": "mm (default)" },
                    "material": { "type": "string", "description": "steel default; custom + e_gpa,nu,yield_mpa" },
                    "section": { "description": "\"IPE200\"|HEB|RHS100x50x5|SHS|CHS48.3x3.2 or {type:tube,da,di|rod,d|rect,b(y),h(z)|rect_tube,b,h,t|i,h,b,tw,tf|u}" },
                    "points": { "type": "array", "description": "[[x,y,z],...]" },
                    "supports": { "type": "array", "description": "[{at,type:fixed|pinned|dofs:\"xyz rx\"}]" },
                    "loads": { "type": "array", "description": "[{at,force:[N],moment:[N*m],z_a:top|bottom|mm}]" },
                    "probes": { "type": "array", "description": "[[x,y,z]] stations to report" },
                    "line_loads": { "type": "array", "description": "[{member?,q:[N/m],frame}]" },
                    "self_weight": { "type": "boolean" },
                    "shear": { "type": "boolean", "description": "default true (Timoshenko)" },
                    "required_sf": { "type": "number" },
                    "criterion": { "type": "string" },
                    "k_eff": { "type": "number", "description": "buckling length factor" },
                    "buckling": { "type": "integer", "description": "N lowest buckling load factors" },
                    "delta_t": { "type": "number", "description": "K, all members" },
                    "thermal": { "type": "array", "description": "[{member?,dt,dt_z,dt_y}] K" },
                    "alpha": { "type": "number", "description": "1/K override" },
                    "max_deflection": { "description": "mm or \"L/300\"" }
                },
                "required": ["section", "points", "supports", "loads"]
            }
        })
}

fn shell_tool() -> Value {
    json!(        {
            "name": "fem_shell",
            "description": "Sheet-metal shell check: mesh (generated) or nodes+quads. Sets: plate x0 x1 y0 y1; cylinder z0 z1 a0 a1; profile x0 x1; all: face.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "unit": { "type": "string", "description": "m|cm|mm" },
                    "material": { "type": "string", "description": "preset id (+ e_gpa, nu, yield_mpa, density)" },
                    "mesh": { "type": "object", "description": "{type:plate,a,b,n,m,t,pressure Pa}|cylinder,r,l,n,m,t,angle?|profile,shape:box|L|U|hat,b,h,c?,l,m,n,t" },
                    "nodes": { "type": "array", "description": "[[x,y,z],...]" },
                    "quads": { "type": "array", "description": "[{n:[4],t,pressure:Pa along +normal}]" },
                    "tris": { "type": "array", "description": "[{n:[3],t,pressure}]" },
                    "supports": { "type": "array", "description": "[{node|set:\"x0\"|near:[x,y,z],fixed:[6 bools]=all}]" },
                    "loads": { "type": "array", "description": "[{node|set|near,force:[N] total,moment:[Nm]}]" },
                    "gravity": { "type": "array", "description": "[gx,gy,gz] m/s2" },
                    "delta_t": { "type": "number", "description": "K, mean" },
                    "delta_t_gradient": { "type": "number", "description": "K, T(+n)-T(-n)" },
                    "alpha": { "type": "number", "description": "1/K override" },
                    "required_sf": { "type": "number" },
                    "criterion": { "type": "string", "description": "von_mises|tresca" },
                    "max_deflection": { "description": "mm or \"L/300\"" }
                },
                "required": ["supports"]
            }
        })
}

pub fn tools_list_json() -> Value {
    let mut tools = core_tools();
    if let Some(a) = tools.as_array_mut() {
        a.push(frame_tool());
        a.push(shell_tool());
    }
    tools
}

fn opt_str<'a>(args: &'a Value, key: &str) -> Result<Option<&'a str>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => {
            let s = v.as_str().ok_or_else(|| format!("'{key}' must be a string"))?;
            if s.trim().is_empty() {
                return Err(format!("'{key}' must not be empty"));
            }
            Ok(Some(s))
        }
    }
}

fn opt_f64(args: &Value, key: &str) -> Result<Option<f64>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => {
            let n = v.as_f64().ok_or_else(|| format!("'{key}' must be a number"))?;
            if !n.is_finite() {
                return Err(format!("'{key}' must be finite"));
            }
            Ok(Some(n))
        }
    }
}

/// A string or an array of strings.
fn str_list(args: &Value, key: &str) -> Result<Vec<String>, String> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(Vec::new()),
        Some(Value::String(s)) => Ok(vec![s.clone()]),
        Some(Value::Array(a)) => a
            .iter()
            .map(|v| v.as_str().map(str::to_string).ok_or_else(|| format!("'{key}' entries must be strings")))
            .collect(),
        Some(_) => Err(format!("'{key}' must be a string or an array of strings")),
    }
}

fn force_arg(args: &Value) -> Result<[f64; 3], String> {
    let arr = args
        .get("force")
        .and_then(Value::as_array)
        .ok_or_else(|| "'force' must be an array [fx,fy,fz] in newtons (e.g. [0,0,-500]), not a string or number".to_string())?;
    if arr.len() != 3 {
        return Err("'force' must have exactly 3 numbers [fx,fy,fz]".into());
    }
    let mut f = [0.0; 3];
    for (slot, v) in f.iter_mut().zip(arr) {
        *slot = v.as_f64().filter(|x| x.is_finite()).ok_or("'force' entries must be finite numbers")?;
    }
    Ok(f)
}

/// `load`+`force`, `pressure`, `torque`, `gravity` of a call or of one load case.
fn parse_loads(args: &Value) -> Result<(String, [f64; 3], Vec<Load>), String> {
    let load = opt_str(args, "load")?;
    let has_force = !matches!(args.get("force"), None | Some(Value::Null));
    if load.is_some() != has_force {
        return Err("'load' and 'force' go together".into());
    }
    let force = if has_force { force_arg(args)? } else { [0.0; 3] };
    let mut loads = Vec::new();
    for s in str_list(args, "pressure")? {
        loads.push(Load::parse_pressure(&s)?);
    }
    for s in str_list(args, "torque")? {
        loads.push(Load::parse_torque(&s)?);
    }
    match args.get("gravity") {
        None | Some(Value::Null) => {}
        Some(Value::String(s)) => loads.push(Load::parse_gravity(s)?),
        Some(Value::Array(a)) if a.len() == 3 => {
            let mut g = [0.0; 3];
            for (slot, v) in g.iter_mut().zip(a) {
                *slot = v.as_f64().filter(|x| x.is_finite()).ok_or("'gravity' entries must be numbers")?;
            }
            loads.push(Load::Gravity { g });
        }
        Some(_) => return Err("'gravity' must be [gx,gy,gz] in m/s2".into()),
    }
    match args.get("delta_t") {
        None | Some(Value::Null) => {}
        Some(Value::Number(n)) => {
            let dt = n.as_f64().filter(|x| x.is_finite()).ok_or("'delta_t' must be finite")?;
            loads.push(Load::Thermal { dt, grad: [0.0; 3], at: [0.0; 3], radial: 0.0 });
        }
        Some(Value::String(t)) => loads.push(Load::parse_thermal(t)?),
        Some(_) => return Err("'delta_t' must be K (number) or \"DT:gx,gy,gz@x,y,z\"".into()),
    }
    Ok((load.unwrap_or_default().to_string(), force, loads))
}

/// Argument names of `fem_check` (see `tools_list_json`); an unknown name is an error, not silently ignored.
const FEM_CHECK_ARGS: &[&str] = &[
    "adapt", "alpha", "cases", "code", "converge", "criterion", "deformed", "delta_t", "density", "e_gpa", "elem", "fix",
    "fix_axes", "force", "gravity", "heatmap", "load", "mat", "material", "max_cells", "mode", "mode_png", "modes",
    "nu", "part", "parts", "path", "precond", "pressure", "required_sf", "torque", "view", "voxel", "vtk", "yield_mpa",
];

fn reject_unknown_args(args: &Value, known: &[&str]) -> Result<(), String> {
    if let Some(o) = args.as_object() {
        for k in o.keys() {
            if !known.contains(&k.as_str()) {
                let hint = match k.as_str() {
                    "poisson" => " (use nu)",
                    "yield" | "re" | "yield_strength" => " (use yield_mpa)",
                    "unit" | "units" => " (the unit comes from units(\"mm\") in the script)",
                    "force_n" | "forces" => " (use force:[fx,fy,fz] with load)",
                    "selector" | "faces" => " (use fix / load)",
                    "dt" | "temperature" | "temp" => " (use delta_t)",
                    _ => "",
                };
                return Err(format!("unknown argument '{k}'{hint}; valid: {}", known.join(", ")));
            }
        }
    }
    Ok(())
}

fn handle_fem_check(args: &Value, roots: &[PathBuf]) -> Result<String, String> {
    reject_unknown_args(args, FEM_CHECK_ARGS)?;
    let code = opt_str(args, "code")?;
    let path = opt_str(args, "path")?;
    let heatmap = opt_str(args, "heatmap")?;
    let deformed = opt_str(args, "deformed")?;
    let vtk = opt_str(args, "vtk")?;
    let mode_png = opt_str(args, "mode_png")?;
    let modes = match opt_f64(args, "modes")? {
        None => 0,
        Some(n) if n.fract() == 0.0 && (0.0..=crate::MAX_MODES as f64).contains(&n) => n as usize,
        Some(_) => return Err(format!("'modes' must be an integer in 0..={}", crate::MAX_MODES)),
    };
    let mode_no = match opt_f64(args, "mode")? {
        None => 1,
        Some(n) if n.fract() == 0.0 && n >= 1.0 && n <= modes.max(1) as f64 => n as usize,
        Some(_) => return Err("'mode' must be an integer in 1..'modes'".into()),
    };
    if mode_png.is_some() && modes == 0 {
        return Err("'mode_png' needs 'modes'".into());
    }
    let view = opt_str(args, "view")?.unwrap_or("iso");

    let (load, force, loads) = parse_loads(args)?;
    let mut opts = FemOptions {
        fix: opt_str(args, "fix")?.unwrap_or_default().to_string(),
        load,
        force,
        loads,
        modes,
        ..FemOptions::default()
    };
    for s in str_list(args, "fix_axes")? {
        opts.fix_axes.push(AxisFix::parse(&s)?);
    }
    let no_loads = opts.load.is_empty() && opts.loads.is_empty() && matches!(args.get("cases"), None | Some(Value::Null));
    if opts.fix.trim().is_empty() && opts.fix_axes.is_empty() && !(modes > 0 && no_loads) {
        return Err("the part needs a support: give 'fix' (faces clamped in all directions, e.g. \"min_x\", \"bottom\", \"r<12&z<20\") and/or 'fix_axes' (e.g. [\"z<5:xy\"]); without one it is free to fly away".into());
    }
    match args.get("cases") {
        None | Some(Value::Null) => {}
        Some(Value::Array(a)) if !a.is_empty() && a.len() <= MAX_CASES => {
            for (i, c) in a.iter().enumerate() {
                if !c.is_object() {
                    return Err(format!("cases[{i}] must be an object"));
                }
                let (load, force, loads) = parse_loads(c).map_err(|e| format!("cases[{i}]: {e}"))?;
                let name = opt_str(c, "name").map_err(|e| format!("cases[{i}]: {e}"))?.unwrap_or_default().to_string();
                opts.cases.push(LoadCase { name, load, force, loads });
            }
        }
        Some(_) => return Err(format!("'cases' must be a non-empty array of at most {MAX_CASES} objects")),
    }
    match args.get("parts") {
        None | Some(Value::Null) => {}
        Some(Value::Array(a)) if !a.is_empty() && a.len() <= 40 => {
            for (i, p) in a.iter().enumerate() {
                let name = opt_str(p, "name").map_err(|e| format!("parts[{i}]: {e}"))?.ok_or(format!("parts[{i}] needs a name"))?;
                let mat = opt_str(p, "mat").map_err(|e| format!("parts[{i}]: {e}"))?.map(str::to_string);
                opts.parts.push(crate::PartSpec { name: name.to_string(), mat });
            }
        }
        Some(_) => return Err("'parts' must be a non-empty array of {name, mat} objects".into()),
    }
    opts.density = opt_f64(args, "density")?;
    opts.alpha = opt_f64(args, "alpha")?;
    if let Some(m) = opt_str(args, "mat")?.or(opt_str(args, "material")?) {
        opts.material = m.to_string();
    }
    opts.e_gpa = opt_f64(args, "e_gpa")?;
    opts.poisson = opt_f64(args, "nu")?;
    opts.yield_mpa = opt_f64(args, "yield_mpa")?;
    opts.voxel = opt_f64(args, "voxel")?;
    if let Some(e) = opt_str(args, "elem")? {
        opts.elem = crate::ElemKind::parse(e)?;
    }
    if let Some(x) = opt_f64(args, "required_sf")? {
        opts.required_sf = x;
    }
    match opt_str(args, "criterion")? {
        None | Some("von_mises") | Some("vm") => {}
        Some("tresca") => opts.tresca = true,
        Some(o) => return Err(format!("criterion '{o}' (von_mises|tresca)")),
    }
    if let Some(n) = opt_f64(args, "adapt")? {
        if !(0.0..=8.0).contains(&n) || n.fract() != 0.0 {
            return Err("'adapt' must be a whole number 0..=8".into());
        }
        opts.adapt = n as usize;
    }
    if let Some(c) = args.get("converge") {
        opts.converge = c.as_bool().ok_or("'converge' must be true or false")?;
    }
    if let Some(p) = opt_str(args, "precond")? {
        opts.precond = crate::Precond::parse(p)?;
    }
    if let Some(n) = opt_f64(args, "max_cells")? {
        if !(100.0..=MAX_CELLS_LIMIT as f64).contains(&n) {
            return Err(format!("'max_cells' must be in 100..={MAX_CELLS_LIMIT}"));
        }
        opts.max_cells = n as usize;
    }

    // Refuse before reading or computing anything if a path is outside the roots.
    if let Some(p) = path {
        sculta_core::fs_roots::check_inside_roots(roots, p, "input path")?;
    }
    for p in [heatmap, deformed, mode_png, vtk].into_iter().flatten() {
        sculta_core::fs_roots::check_inside_roots(roots, p, "output path")?;
    }
    let src = match (code, path) {
        (Some(_), Some(_)) => return Err("give either 'code' or 'path', not both".into()),
        (Some(c), None) => c.to_string(),
        (None, Some(p)) => std::fs::read_to_string(p).map_err(|e| format!("reading '{p}': {e}"))?,
        (None, None) => return Err("missing 'code' (Sculta-Pipe script) or 'path'".into()),
    };

    let part = opt_str(args, "part")?;
    let (mesh, analysis) =
        crate::analyze_script_full_with_roots(&src, part, &opts, roots).map_err(|e| e.to_string())?;
    let sols = &analysis.cases;
    let mut text = if sols.is_empty() { String::new() } else { cases_summary(sols) };
    if let Some(w) = crate::worst_case(sols) {
        let raw = crate::peak_raw_mpa(w);
        if (raw - w.report.vm_surf_max_mpa).abs() > 0.03 * raw.abs().max(1e-12) {
            text.push_str(&format!("\n  peak_raw={} MPa (single boundary cell; the surface max above needs a confirming neighbour)", crate::fmt_g(raw)));
        }
    }
    if let Some(modal) = &analysis.modal {
        if !text.is_empty() {
            text.push('\n');
        }
        text.push_str(&modal.report.summary());
    }
    if let Some(sol) = crate::worst_case(sols) {
        let which = if sols.len() > 1 { format!(" (case {})", sol.report.case) } else { String::new() };
        if let Some(p) = heatmap {
            let png = render_stress_png(&mesh, sol, HEATMAP_SIZE, view, None).map_err(|e| e.to_string())?;
            std::fs::write(p, png).map_err(|e| format!("writing '{p}': {e}"))?;
            text.push_str(&format!(
                "\nheatmap: {p}{which} (0..{:.1} MPa blue->red)",
                heatmap_scale_mpa(sol, None)
            ));
        }
        if let Some(p) = deformed {
            let (png, factor) = render_deformed_png(&mesh, sol, HEATMAP_SIZE, view, None).map_err(|e| e.to_string())?;
            std::fs::write(p, png).map_err(|e| format!("writing '{p}': {e}"))?;
            text.push_str(&format!("\ndeformed: {p}{which} (displacements x{factor:.1})"));
        }
        if let Some(p) = vtk {
            crate::vtk::write_vtk(sol, p).map_err(|e| format!("writing '{p}': {e}"))?;
            text.push_str(&format!("\nvtk: {p}{which}"));
        }
    } else if heatmap.is_some() || deformed.is_some() || vtk.is_some() {
        return Err("'heatmap'/'deformed' need loads; use 'mode_png' for a mode shape".into());
    }
    if let (Some(p), Some(modal)) = (mode_png, &analysis.modal) {
        let (png, _) = crate::render_mode_png(&mesh, modal, mode_no - 1, HEATMAP_SIZE, view).map_err(|e| e.to_string())?;
        std::fs::write(p, png).map_err(|e| format!("writing '{p}': {e}"))?;
        text.push_str(&format!("\nmode {mode_no}: {p} (largest motion drawn at 5% of the diagonal; blue=still, red=largest)"));
    }
    Ok(text)
}

fn handle_fem_materials() -> String {
    let mut s = String::from("id E[GPa] nu Re[MPa] rho[kg/m3] alpha[1/K]");
    for m in list_materials() {
        s.push_str(&format!("\n{} {} {} {} {} {:e}", m.id, m.e_gpa, m.poisson, m.yield_mpa, m.density, m.alpha));
    }
    s
}

fn handle_tool_call(name: &str, args: &Value, roots: &[PathBuf]) -> Result<String, String> {
    if !args.is_object() {
        return Err("'arguments' must be an object".into());
    }
    match name {
        "fem_check" => handle_fem_check(args, roots),
        "fem_materials" => Ok(handle_fem_materials()),
        "fem_frame" => crate::frame::analyze_frame_json(args).map(|r| r.summary()).map_err(|e| e.to_string()),
        "fem_shell" => crate::shell::solve_shell_json(&args.to_string()).map(|r| r.summary()).map_err(|e| e.to_string()),
        other => Err(format!("unknown tool '{other}'")),
    }
}

/// Run a tool; an `Err` or a panic becomes an error text (`isError`), so the server never dies on a
/// malformed model or a bug (the stdio loop keeps serving).
fn guarded(name: &str, f: impl FnOnce() -> Result<String, String>) -> (bool, String) {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(Ok(text)) => (false, text),
        Ok(Err(e)) => (true, format!("ERR: {e}")),
        Err(payload) => {
            let msg = payload
                .downcast_ref::<&str>()
                .copied()
                .or_else(|| payload.downcast_ref::<String>().map(String::as_str))
                .unwrap_or("internal panic");
            (true, format!("ERR: internal panic in tool '{name}': {msg}; please report this input"))
        }
    }
}

fn error_response(id: Value, code: i64, message: String) -> Value {
    json!({ "jsonrpc": "2.0", "id": id, "error": { "code": code, "message": message } })
}

/// Handle one JSON-RPC value; `None` for notifications (no `id`). File reads and writes made
/// by tools must be inside `roots` (empty = unrestricted).
pub fn handle_jsonrpc_value_with_roots(req: &Value, roots: &[PathBuf]) -> Option<Value> {
    let Some(obj) = req.as_object() else {
        return Some(error_response(Value::Null, -32600, "invalid request: expected JSON object".into()));
    };
    let id = obj.get("id").cloned()?;
    let method = obj.get("method").and_then(Value::as_str).unwrap_or("");

    let resp = match method {
        "initialize" => json!({
            "jsonrpc": "2.0",
            "id": id,
            "result": {
                "protocolVersion": "2024-11-05",
                "capabilities": { "tools": {} },
                "serverInfo": { "name": "sculta-fem-mcp", "version": env!("CARGO_PKG_VERSION") }
            }
        }),
        "ping" => json!({ "jsonrpc": "2.0", "id": id, "result": {} }),
        "tools/list" => json!({ "jsonrpc": "2.0", "id": id, "result": { "tools": tools_list_json() } }),
        "tools/call" => {
            let Some(params) = obj.get("params").and_then(Value::as_object) else {
                return Some(error_response(id, -32602, "invalid params: expected object".into()));
            };
            let Some(name) = params.get("name").and_then(Value::as_str).filter(|s| !s.trim().is_empty())
            else {
                return Some(error_response(
                    id,
                    -32602,
                    "invalid params: missing non-empty tool 'name'".into(),
                ));
            };
            let args = match params.get("arguments") {
                None | Some(Value::Null) => json!({}),
                Some(v) => v.clone(),
            };
            let (is_err, text) = guarded(name, || handle_tool_call(name, &args, roots));
            json!({
                "jsonrpc": "2.0",
                "id": id,
                "result": { "content": [{ "type": "text", "text": text }], "isError": is_err }
            })
        }
        _ => error_response(id, -32601, format!("method not found: {method}")),
    };
    Some(resp)
}

/// Handle one request line; `None` for blank lines and notifications.
pub fn handle_jsonrpc_request_with_roots(line: &str, roots: &[PathBuf]) -> Option<String> {
    let trimmed = line.trim();
    if trimmed.is_empty() {
        return None;
    }
    match serde_json::from_str::<Value>(trimmed) {
        Ok(req) => handle_jsonrpc_value_with_roots(&req, roots).map(|v| v.to_string()),
        Err(e) => Some(error_response(Value::Null, -32700, format!("parse error: {e}")).to_string()),
    }
}

/// Run the stdio server until stdin closes.
pub fn run_mcp_stdio_with_roots(roots: &[PathBuf]) -> io::Result<()> {
    let stdin = io::stdin();
    let stdout = io::stdout();
    loop {
        let mut line = String::new();
        if stdin.read_line(&mut line)? == 0 {
            break;
        }
        if let Some(resp) = handle_jsonrpc_request_with_roots(&line, roots) {
            let mut out = io::BufWriter::new(stdout.lock());
            writeln!(out, "{resp}")?;
            out.flush()?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::guarded;

    #[test]
    fn panics_become_error_text() {
        let (is_err, text) = guarded("fem_check", || -> Result<String, String> { panic!("boom {}", 42) });
        assert!(is_err && text.contains("internal panic") && text.contains("boom 42"), "{text}");
        let (is_err, text) = guarded("fem_check", || -> Result<String, String> { Err("bad".into()) });
        assert!(is_err && text == "ERR: bad");
        let (is_err, text) = guarded("fem_check", || Ok("fine".to_string()));
        assert!(!is_err && text == "fine");
    }
}
