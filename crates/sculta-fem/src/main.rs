//! `sculta-fem`: strength pre-check CLI for Sculta scripts.
//!
//! Exit codes: 0 ok, 1 runtime error, 2 usage error, 3 safety factor < 1 (part yields).

use sculta_fem::{
    analyze_script_cases_with_roots, cases_summary, heatmap_scale_mpa, list_materials, mcp, render_deformed_png,
    render_stress_png, AxisFix, ElemKind, FemError, FemOptions, FemSolution, Load, LoadCase, Precond,
};
use std::io::Read;
use std::process;

const OK: i32 = 0;
const RUNTIME_ERR: i32 = 1;
const USAGE_ERR: i32 = 2;
const YIELD_FAIL: i32 = 3;

struct CliErr {
    code: i32,
    message: String,
}

impl CliErr {
    fn usage(msg: impl Into<String>) -> Self {
        Self { code: USAGE_ERR, message: msg.into() }
    }
    fn runtime(msg: impl Into<String>) -> Self {
        Self { code: RUNTIME_ERR, message: msg.into() }
    }
}

impl From<FemError> for CliErr {
    fn from(e: FemError) -> Self {
        let code = match e {
            FemError::Input(_) => USAGE_ERR,
            _ => RUNTIME_ERR,
        };
        Self { code, message: e.to_string() }
    }
}

const HELP: &str = "sculta-fem: linear-elastic strength pre-check for Sculta parts

USAGE:
  sculta-fem run <script.sculta|-> --fix SEL (--load SEL --force fx,fy,fz | --pressure ... | --torque ... | --gravity ...) [options]
  sculta-fem run <script.sculta|-> --modes N [--fix SEL] [options]      natural frequencies (no loads needed)
  sculta-fem frame <spec.json|-|'{json}'> [--json]   beam/frame check of a 3D polyline (no script needed; JSON key buckling: N adds linear buckling factors)
  sculta-fem shell <spec.json|-|'{json}'> [--json]   thin plates / sheet metal (MITC4 shell); give nodes+quads or a generated mesh (type plate|cylinder|profile) with supports/loads on edge sets (x0, x1, face, ...)
  sculta-fem materials
  sculta-fem mcp [--root DIR]...   stdio MCP server (tools fem_check, fem_materials, fem_frame, fem_shell);
                                   SCULTA_MCP_ROOT=DIR[:DIR] also limits file access

OPTIONS (run):
  --fix SEL          faces clamped in all directions (min_x, top, tag:x, a&b, a|b, !a)
  --fix-axes SEL:xyz faces clamped only along the listed axes (repeatable), e.g. 'r>11&z<15:xy' = radial bearing seat
  --load SEL         faces receiving the load
  --force fx,fy,fz   total force in N (spread over the load faces by area)
  --pressure SEL:MPA pressure pushing into the part on SEL faces (repeatable), e.g. 'r<15:10'
  --torque SEL:Tx,Ty,Tz[@x,y,z]  torque in N*m on SEL about the axis point (default: SEL centroid)
  --gravity gx,gy,gz self-weight acceleration in m/s2, e.g. 0,0,-9.81 (needs material density)
  --density RHO      density override in kg/m3 (custom material)
  --delta-t DT[:gx,gy,gz[,gr]][@x,y,z]  thermal load: K, plus linear field g.(p-at) and radial gr*r (K per model unit)
  --alpha A          thermal expansion override in 1/K (presets have one; see fem_materials)
  Selectors also accept coordinate tests x<V .. z>V and radial tests r<V r>V (distance from the Z axis), rx<V ry>V
  (X / Y axis), near(x,y,z,r) (faces with all vertices within r of the point) and box(x0,y0,z0,x1,y1,z1);
  a face matches only if EVERY vertex satisfies the bound (strict)
  --part NAME[:MAT]  part to analyse (default: the only part). Repeat it (or add :MAT) to analyse several parts
                     bonded together with their own materials; selectors may be restricted with part:NAME:SEL
  --mat ID           material preset (see `sculta-fem materials`) or `custom` [steel]
  --e-gpa X          override Young's modulus (GPa)
  --nu X             override Poisson ratio
  --yield-mpa X      override yield strength (MPa)
  --required-sf X    required safety factor of the design verdict [1.5]
  --criterion C      vm (default) | tresca for the design safety factor
  --converge         also solve at 1.5x h and report the change + verdict (stable | check | singular?)
  --elem E           element form: voxel (fast, default) | tet10 (body-fitted quadratic tetrahedra: smooth curved
                     surfaces and surface stresses, several times slower; single part, static cases only)
  --adapt N          tet10 only: up to N adaptive refinement cycles (solve, estimate stress error, bisect the worst
                     elements, re-solve; stops when the surface peak moves < 2 %) [0 = off]
  --voxel H          voxel edge (tet10: lattice spacing) in model units (default: automatic)
  --max-cells N      solid-cell budget for the automatic voxel size [60000]
  --tol T            relative CG residual target [1e-7]
  --modes N          lowest N vibration modes (Hz, effective mass, direction); needs density. With no loads: modal only
                     (no --fix = free-free body, rigid modes are listed). Also runs the static cases if loads are given
  --mode-png K OUT   render mode shape K (1-based) like --deformed, coloured by motion size
  --precond P        jacobi | mg (geometric multigrid) [mg]
  --case NAME        start a load case; later --load/--force/--pressure/--torque/--gravity belong to it
                     (flags before the first --case are common to all cases); prints one block per case + worst SF
  --deformed OUT.png displaced shape (auto-scaled to ~5% of the bbox diagonal), coloured like --heatmap
  --vtk OUT.vtk      legacy ASCII VTK (mesh, displacement, von Mises) for ParaView; worst case
  --heatmap out.png  write a von Mises heatmap PNG
  --view VIEW        heatmap view: iso|quad|front|back|right|left|top [iso]
  --size PX          heatmap image size [768]
  --scale-mpa X      von Mises value mapped to red (default: p99)
  --json             print the report as JSON

EXIT CODES: 0 ok, 1 runtime error, 2 usage error, 3 safety factor < 1";

fn take<'a>(args: &'a [String], i: &mut usize, flag: &str) -> Result<&'a str, CliErr> {
    *i += 1;
    args.get(*i).map(String::as_str).ok_or_else(|| CliErr::usage(format!("{flag} needs a value")))
}

fn num(s: &str, flag: &str) -> Result<f64, CliErr> {
    s.parse::<f64>().map_err(|_| CliErr::usage(format!("{flag}: '{s}' is not a number")))
}

fn parse_force(s: &str) -> Result<[f64; 3], CliErr> {
    let parts: Vec<&str> = s.split(',').collect();
    if parts.len() != 3 {
        return Err(CliErr::usage(format!("--force expects fx,fy,fz (got '{s}')")));
    }
    Ok([num(parts[0], "--force")?, num(parts[1], "--force")?, num(parts[2], "--force")?])
}

fn run(args: &[String]) -> Result<i32, CliErr> {
    let mut script: Option<String> = None;
    let mut opts = FemOptions::default();
    let (mut fix, mut load, mut force) = (None, None, None);
    let mut part_args: Vec<String> = Vec::new();
    let mut heatmap: Option<String> = None;
    let mut deformed: Option<String> = None;
    let mut vtk: Option<String> = None;
    // Per-case `--load`/`--force` pairs (index = case); flags after `--case NAME` belong to that case.
    let mut case_lf: Vec<(Option<String>, Option<[f64; 3]>)> = Vec::new();
    let mut view = "iso".to_string();
    let mut size = 768usize;
    let mut scale_mpa: Option<f64> = None;
    let mut json = false;
    let mut mode_png: Option<(usize, String)> = None;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "--fix" => fix = Some(take(args, &mut i, a)?.to_string()),
            "--fix-axes" => opts
                .fix_axes
                .push(AxisFix::parse(take(args, &mut i, a)?).map_err(CliErr::usage)?),
            "--case" => {
                opts.cases.push(LoadCase { name: take(args, &mut i, a)?.to_string(), ..LoadCase::default() });
                case_lf.push((None, None));
            }
            "--load" => {
                let v = take(args, &mut i, a)?.to_string();
                match case_lf.last_mut() {
                    Some(c) => c.0 = Some(v),
                    None => load = Some(v),
                }
            }
            "--force" => {
                let v = parse_force(take(args, &mut i, a)?)?;
                match case_lf.last_mut() {
                    Some(c) => c.1 = Some(v),
                    None => force = Some(v),
                }
            }
            "--pressure" | "--torque" | "--gravity" | "--delta-t" => {
                let v = take(args, &mut i, a)?;
                let l = match a {
                    "--pressure" => Load::parse_pressure(v),
                    "--torque" => Load::parse_torque(v),
                    "--delta-t" => Load::parse_thermal(v),
                    _ => Load::parse_gravity(v),
                }
                .map_err(CliErr::usage)?;
                match opts.cases.last_mut() {
                    Some(c) => c.loads.push(l),
                    None => opts.loads.push(l),
                }
            }
            "--density" => opts.density = Some(num(take(args, &mut i, a)?, a)?),
            "--alpha" => opts.alpha = Some(num(take(args, &mut i, a)?, a)?),
            "--part" => part_args.push(take(args, &mut i, a)?.to_string()),
            "--mat" => opts.material = take(args, &mut i, a)?.to_string(),
            "--e-gpa" => opts.e_gpa = Some(num(take(args, &mut i, a)?, a)?),
            "--nu" => opts.poisson = Some(num(take(args, &mut i, a)?, a)?),
            "--yield-mpa" => opts.yield_mpa = Some(num(take(args, &mut i, a)?, a)?),
            "--voxel" => opts.voxel = Some(num(take(args, &mut i, a)?, a)?),
            "--max-cells" => {
                let v = take(args, &mut i, a)?;
                opts.max_cells =
                    v.parse().map_err(|_| CliErr::usage(format!("--max-cells: '{v}' is not an integer")))?;
            }
            "--modes" => {
                let v = take(args, &mut i, a)?;
                opts.modes = v.parse().map_err(|_| CliErr::usage(format!("--modes: '{v}' is not an integer")))?;
            }
            "--mode-png" => {
                let k = take(args, &mut i, a)?;
                let k: usize = k.parse().map_err(|_| CliErr::usage(format!("--mode-png: '{k}' is not a mode number")))?;
                mode_png = Some((k, take(args, &mut i, a)?.to_string()));
            }
            "--converge" => opts.converge = true,
            "--required-sf" => opts.required_sf = num(take(args, &mut i, a)?, a)?,
            "--criterion" => {
                opts.tresca = match take(args, &mut i, a)? {
                    "vm" | "von_mises" => false,
                    "tresca" => true,
                    o => return Err(CliErr::usage(format!("--criterion '{o}' (vm|tresca)"))),
                }
            }
            "--tol" => opts.tol = num(take(args, &mut i, a)?, a)?,
            "--adapt" => opts.adapt = take(args, &mut i, a)?.parse::<usize>().map_err(|_| CliErr::usage("--adapt expects a whole number".to_string()))?,
            "--elem" => opts.elem = ElemKind::parse(take(args, &mut i, a)?).map_err(CliErr::usage)?,
            "--precond" => opts.precond = Precond::parse(take(args, &mut i, a)?).map_err(CliErr::usage)?,
            "--heatmap" => heatmap = Some(take(args, &mut i, a)?.to_string()),
            "--vtk" => vtk = Some(take(args, &mut i, a)?.to_string()),
            "--deformed" => deformed = Some(take(args, &mut i, a)?.to_string()),
            "--view" => view = take(args, &mut i, a)?.to_string(),
            "--size" => {
                let v = take(args, &mut i, a)?;
                size = v.parse().map_err(|_| CliErr::usage(format!("--size: '{v}' is not an integer")))?;
            }
            "--scale-mpa" => scale_mpa = Some(num(take(args, &mut i, a)?, a)?),
            "--json" => json = true,
            "-h" | "--help" => {
                println!("{HELP}");
                return Ok(OK);
            }
            "-" => {
                if script.replace("-".into()).is_some() {
                    return Err(CliErr::usage("only one script may be given"));
                }
            }
            _ if a.starts_with("--") => return Err(CliErr::usage(format!("unknown option '{a}'"))),
            _ => {
                if script.replace(a.to_string()).is_some() {
                    return Err(CliErr::usage("only one script may be given"));
                }
            }
        }
        i += 1;
    }

    let script = script.ok_or_else(|| CliErr::usage("missing <script.sculta|->"))?;
    // One plain `--part NAME` picks a part of the script; repeated or `NAME:MAT` parts form a bonded assembly.
    let mut part: Option<String> = None;
    if part_args.len() == 1 && !part_args[0].contains(':') {
        part = part_args.pop();
    } else {
        for a in &part_args {
            opts.parts.push(sculta_fem::PartSpec::parse(a).map_err(CliErr::usage)?);
        }
    }
    let no_loads = opts.cases.is_empty() && load.is_none() && opts.loads.is_empty();
    let modal_only = opts.modes > 0 && no_loads;
    if fix.is_none() && opts.fix_axes.is_empty() && !modal_only {
        return Err(CliErr::usage("missing --fix SEL (or --fix-axes SEL:xyz)"));
    }
    opts.fix = fix.unwrap_or_default();
    if load.is_some() != force.is_some() {
        return Err(CliErr::usage("--load SEL and --force fx,fy,fz go together"));
    }
    opts.load = load.unwrap_or_default();
    opts.force = force.unwrap_or([0.0; 3]);
    for (c, (l, f)) in opts.cases.iter_mut().zip(case_lf) {
        if l.is_some() != f.is_some() {
            return Err(CliErr::usage(format!("case '{}': --load SEL and --force fx,fy,fz go together", c.name)));
        }
        c.load = l.unwrap_or_default();
        c.force = f.unwrap_or([0.0; 3]);
    }
    if opts.cases.is_empty() && opts.load.is_empty() && opts.loads.is_empty() && opts.modes == 0 {
        return Err(CliErr::usage(
            "no loads: give --load SEL --force fx,fy,fz and/or --pressure, --torque, --gravity, --delta-t (or --modes N for a vibration analysis)",
        ));
    }
    if mode_png.is_some() && opts.modes == 0 {
        return Err(CliErr::usage("--mode-png needs --modes N"));
    }

    let src = if script == "-" {
        let mut s = String::new();
        std::io::stdin()
            .read_to_string(&mut s)
            .map_err(|e| CliErr::runtime(format!("reading stdin: {e}")))?;
        s
    } else {
        std::fs::read_to_string(&script).map_err(|e| CliErr::runtime(format!("reading {script}: {e}")))?
    };

    if opts.modes > 0 {
        return run_modal(&src, part.as_deref(), &opts, json, mode_png, &view, size, heatmap, deformed, scale_mpa);
    }
    let (mesh, sols) = analyze_script_cases_with_roots(&src, part.as_deref(), &opts, &[])?;
    // The case with the lowest safety factor (unconverged first) drives the images and the exit status.
    let sol: &FemSolution = sculta_fem::worst_case(&sols).ok_or_else(|| CliErr::usage("no solution".to_string()))?;
    let multi = sols.len() > 1;
    if json {
        let reports: Vec<_> = sols.iter().map(sculta_fem::report_json).collect();
        let s = if multi {
            serde_json::to_string_pretty(&reports)
        } else {
            serde_json::to_string_pretty(&sculta_fem::report_json(sol))
        }
        .map_err(|e| CliErr::runtime(e.to_string()))?;
        println!("{s}");
    } else {
        println!("{}", cases_summary(&sols));
    }
    let which = if multi { format!(" (case {})", sol.report.case) } else { String::new() };

    if let Some(path) = heatmap {
        let png = render_stress_png(&mesh, sol, size, &view, scale_mpa)?;
        std::fs::write(&path, png).map_err(|e| CliErr::runtime(format!("writing {path}: {e}")))?;
        if !json {
            println!("heatmap: {path}{which} (0..{:.1} MPa blue->red)", heatmap_scale_mpa(sol, scale_mpa));
        }
    }
    if let Some(path) = vtk {
        sculta_fem::vtk::write_vtk(sol, &path).map_err(|e| CliErr::runtime(format!("writing {path}: {e}")))?;
        if !json {
            println!("vtk: {path}{which}");
        }
    }
    if let Some(path) = deformed {
        let (png, factor) = render_deformed_png(&mesh, sol, size, &view, scale_mpa)?;
        std::fs::write(&path, png).map_err(|e| CliErr::runtime(format!("writing {path}: {e}")))?;
        if !json {
            println!("deformed: {path}{which} (displacements x{factor:.1}, max {:.4} mm)", sol.report.umax_mm);
        }
    }

    let report = &sol.report;
    Ok(if report.safety_factor < 1.0 { YIELD_FAIL } else { OK })
}

/// `--modes N`: vibration modes, plus the static cases when loads are given.
#[expect(clippy::too_many_arguments, reason = "one parameter per CLI option group; a struct would only move the list")]
fn run_modal(
    src: &str,
    part: Option<&str>,
    opts: &FemOptions,
    json: bool,
    mode_png: Option<(usize, String)>,
    view: &str,
    size: usize,
    heatmap: Option<String>,
    deformed: Option<String>,
    scale_mpa: Option<f64>,
) -> Result<i32, CliErr> {
    let (mesh, a) = sculta_fem::analyze_script_full_with_roots(src, part, opts, &[])?;
    let modal = a.modal.as_ref().ok_or_else(|| CliErr::runtime("no modal result".to_string()))?;
    let sol = sculta_fem::worst_case(&a.cases);
    if json {
        let statics: Vec<_> = a.cases.iter().map(|s| &s.report).collect();
        let v = serde_json::json!({ "static": statics, "modal": modal.report });
        println!("{}", serde_json::to_string_pretty(&v).map_err(|e| CliErr::runtime(e.to_string()))?);
    } else {
        if !a.cases.is_empty() {
            println!("{}", cases_summary(&a.cases));
        }
        println!("{}", modal.report.summary());
    }
    if let Some(sol) = sol {
        if let Some(path) = heatmap {
            let png = render_stress_png(&mesh, sol, size, view, scale_mpa)?;
            std::fs::write(&path, png).map_err(|e| CliErr::runtime(format!("writing {path}: {e}")))?;
            if !json {
                println!("heatmap: {path} (0..{:.1} MPa blue->red)", heatmap_scale_mpa(sol, scale_mpa));
            }
        }
        if let Some(path) = deformed {
            let (png, factor) = render_deformed_png(&mesh, sol, size, view, scale_mpa)?;
            std::fs::write(&path, png).map_err(|e| CliErr::runtime(format!("writing {path}: {e}")))?;
            if !json {
                println!("deformed: {path} (displacements x{factor:.1}, max {:.4} mm)", sol.report.umax_mm);
            }
        }
    } else if heatmap.is_some() || deformed.is_some() {
        return Err(CliErr::usage("--heatmap/--deformed need loads (a static solution); use --mode-png K OUT for a mode shape"));
    }
    if let Some((k, path)) = mode_png {
        if k == 0 || k > modal.report.modes.len() {
            return Err(CliErr::usage(format!("--mode-png {k}: modes are numbered 1..{}", modal.report.modes.len())));
        }
        let (png, factor) = sculta_fem::render_mode_png(&mesh, modal, k - 1, size, view)?;
        std::fs::write(&path, png).map_err(|e| CliErr::runtime(format!("writing {path}: {e}")))?;
        if !json {
            let _ = factor;
            println!("mode {k}: {path} (largest motion drawn at 5% of the part diagonal; blue=still, red=largest)");
        }
    }
    Ok(match sol {
        Some(s) if s.report.safety_factor < 1.0 => YIELD_FAIL,
        _ => OK,
    })
}

fn materials() -> i32 {
    println!("{:<12} {:>7} {:>5} {:>9} {:>8} {:>9}  label", "id", "E[GPa]", "nu", "Re[MPa]", "rho", "alpha[1/K]");
    for m in list_materials() {
        println!(
            "{:<12} {:>7.1} {:>5.2} {:>9.0} {:>8.0} {:>9.1e}  {}",
            m.id, m.e_gpa, m.poisson, m.yield_mpa, m.density, m.alpha, m.label
        );
    }
    OK
}

/// Spec text of `frame` / `shell`: a file, `-` for stdin or inline `{..}` JSON; plus the `--json` flag.
fn read_spec(args: &[String], what: &str) -> Result<(String, bool), CliErr> {
    let json_out = args.iter().any(|a| a == "--json");
    let src = args.iter().find(|a| *a != "--json").ok_or_else(|| CliErr::usage(format!("{what} needs a JSON spec (file, '-' for stdin, or inline {{..}})")))?;
    let text = if src == "-" {
        let mut s = String::new();
        std::io::Read::read_to_string(&mut std::io::stdin(), &mut s).map_err(|e| CliErr::runtime(format!("reading stdin: {e}")))?;
        s
    } else if src.trim_start().starts_with('{') {
        src.clone()
    } else {
        std::fs::read_to_string(src).map_err(|e| CliErr::runtime(format!("reading {src}: {e}")))?
    };
    Ok((text, json_out))
}

fn print_report<T: serde::Serialize>(rep: &T, summary: String, json_out: bool) -> Result<(), CliErr> {
    if json_out {
        println!("{}", serde_json::to_string_pretty(rep).map_err(|e| CliErr::runtime(e.to_string()))?);
    } else {
        println!("{summary}");
    }
    Ok(())
}

/// `sculta-fem frame <file|-|inline json> [--json]`: 1-D beam/frame analysis.
fn frame_cmd(args: &[String]) -> Result<(), CliErr> {
    let (text, json_out) = read_spec(args, "frame")?;
    let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| CliErr::usage(format!("invalid JSON: {e}")))?;
    let rep = sculta_fem::frame::analyze_frame_json(&v).map_err(|e| CliErr::runtime(e.to_string()))?;
    print_report(&rep, rep.summary(), json_out)
}

/// `sculta-fem shell <file|-|inline json> [--json]`: linear-static shell analysis of plates / sheet metal.
fn shell_cmd(args: &[String]) -> Result<(), CliErr> {
    let (text, json_out) = read_spec(args, "shell")?;
    let rep = sculta_fem::shell::solve_shell_json(&text)?;
    print_report(&rep, rep.summary(), json_out)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let code = match args.first().map(String::as_str) {
        None | Some("-h" | "--help" | "help") => {
            println!("{HELP}");
            OK
        }
        Some("materials") => materials(),
        Some("frame") => match frame_cmd(&args[1..]) {
            Ok(()) => OK,
            Err(e) => {
                eprintln!("error: {}", e.message);
                e.code
            }
        },
        Some("shell") => match shell_cmd(&args[1..]) {
            Ok(()) => OK,
            Err(e) => {
                eprintln!("error: {}", e.message);
                e.code
            }
        },
        Some("mcp") => {
            let roots = sculta_core::fs_roots::parse_mcp_root_args(
                &args[1..],
                std::env::var(sculta_core::fs_roots::ROOT_ENV).ok(),
            );
            match roots.map_err(std::io::Error::other).and_then(|r| mcp::run_mcp_stdio_with_roots(&r)) {
                Ok(()) => OK,
                Err(e) => {
                    eprintln!("error: {e}");
                    USAGE_ERR
                }
            }
        }
        Some("run") => match run(&args[1..]) {
            Ok(c) => c,
            Err(e) => {
                eprintln!("error: {}", e.message);
                e.code
            }
        },
        Some(other) => {
            eprintln!("error: unknown command '{other}' (try `sculta-fem --help`)");
            USAGE_ERR
        }
    };
    process::exit(code);
}
