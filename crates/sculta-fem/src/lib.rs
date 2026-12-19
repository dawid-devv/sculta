//! sculta-fem: opt-in pure-Rust linear-elastic voxel FEM for Sculta parts.
//!
//! Pipeline: watertight `PolyMesh` → cubic voxel grid → 8-node hexahedra with incompatible
//! modes → matrix-free Jacobi-PCG → centre stresses → compact report (+ optional heatmap).
//!
//! Scope: linear statics, small displacements, isotropic material, bonded single part.
//! Accuracy is that of a pre-sizing check (voxel stair-steps on curved/sloped faces); the
//! report states the robust p99 von Mises stress as the headline number and flags peaks.

// The MCP tool schemas are large `json!` literals.
#![recursion_limit = "256"]

pub mod bc;
pub mod buckling;
pub mod design;
pub mod element;
pub mod frame;
pub mod heatmap;
pub mod loads;
pub mod material;
pub mod mcp;
pub mod modal;
pub mod multigrid;
pub mod profiles;
pub mod shell;
pub mod shellgen;
pub mod solver;
pub mod tet10;
pub mod tetfem;
pub mod tetmesh;
pub mod tetrefine;
pub mod vtk;
pub mod tetprecond;
pub mod voxel;
pub mod wall;

pub use heatmap::{heatmap_scale_mpa, render_deformed_png, render_stress_png, stress_heatmap_mesh};
pub use loads::{Load, LoadSummary};
pub use material::{get_material, list_materials, FemMaterial};

use crate::bc::{face_nodes, parse_selector, select_boundary_faces, DIRS};
use crate::loads::{assemble, Model};
use crate::element::{von_mises, HexElement};
use crate::solver::{solve_pcg_with, HexOperator};
use crate::voxel::{voxelize, voxelize_frac_moments, voxelize_parts, VoxelGrid};
use sculta_core::math::Vec3;
use sculta_core::{PolyMesh, Scene, Unit};
use sculta_lang::{eval_script, Dialect};
use serde::Serialize;
use std::collections::VecDeque;

#[derive(Debug, thiserror::Error)]
pub enum FemError {
    #[error("fem input: {0}")]
    Input(String),
    #[error("fem mesh: {0}")]
    Mesh(String),
    #[error("fem model: {0}")]
    Model(String),
    #[error("sculta-lang: {0}")]
    Lang(String),
    #[error("render: {0}")]
    Render(String),
}

pub type Result<T> = std::result::Result<T, FemError>;

/// Partial support: clamp only some displacement axes on the faces of `sel` (e.g. a bearing seat that
/// holds a shaft radially: `AxisFix::parse("r>11&z<15:xy")`).
#[derive(Debug, Clone)]
pub struct AxisFix {
    pub sel: String,
    pub axes: [bool; 3],
    /// Radial constraint about the Z axis (`u·r̂ = 0`, enforced by a penalty): a bearing seat that holds the
    /// shaft radially but leaves it free to turn and slide.
    pub radial: bool,
}

impl AxisFix {
    /// Parse `SEL:AXES` where `AXES` is a non-empty subset of `x`, `y`, `z` and `r` (radial about Z).
    pub fn parse(s: &str) -> std::result::Result<Self, String> {
        let (sel, axes) = s.rsplit_once(':').ok_or_else(|| format!("expected SEL:AXES (e.g. 'r>11:xy'), got '{s}'"))?;
        let a = axes.trim().to_ascii_lowercase();
        if a.is_empty() || !a.chars().all(|c| matches!(c, 'x' | 'y' | 'z' | 'r')) {
            return Err(format!("axes must be a subset of x, y, z, r (got '{axes}')"));
        }
        if sel.trim().is_empty() {
            return Err("empty selector".into());
        }
        Ok(AxisFix { sel: sel.trim().to_string(), axes: [a.contains('x'), a.contains('y'), a.contains('z')], radial: a.contains('r') })
    }

    fn label(&self) -> String {
        let mut a: String = ['x', 'y', 'z'].iter().zip(self.axes).filter(|(_, on)| *on).map(|(c, _)| *c).collect();
        if self.radial {
            a.push('r');
        }
        format!("{}:{a}", self.sel)
    }
}

/// One named load case (solved on the same assembled model; only the right-hand side changes).
#[derive(Debug, Clone, Default)]
pub struct LoadCase {
    pub name: String,
    /// Face selector receiving `force` (empty = none).
    pub load: String,
    pub force: [f64; 3],
    /// Further loads of this case.
    pub loads: Vec<Load>,
}

/// One part of a bonded assembly: its scene name and optionally its own material preset (`None` = the default
/// `FemOptions.material` with its overrides).
#[derive(Debug, Clone, Default)]
pub struct PartSpec {
    pub name: String,
    pub mat: Option<String>,
}

impl PartSpec {
    /// Parse `NAME` or `NAME:MAT` (CLI `--part`).
    pub fn parse(s: &str) -> std::result::Result<Self, String> {
        let (name, mat) = match s.split_once(':') {
            Some((n, m)) => (n.trim(), Some(m.trim().to_string())),
            None => (s.trim(), None),
        };
        if name.is_empty() {
            return Err(format!("empty part name in '{s}'"));
        }
        if matches!(&mat, Some(m) if m.is_empty()) {
            return Err(format!("empty material in '{s}' (use NAME or NAME:MAT)"));
        }
        Ok(PartSpec { name: name.to_string(), mat })
    }
}

/// CG preconditioner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Precond {
    /// Diagonal (Jacobi) scaling.
    Jacobi,
    /// Geometric multigrid V(1,1) cycle (see [`multigrid`]).
    Mg,
}

impl Precond {
    pub fn parse(s: &str) -> std::result::Result<Precond, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "jacobi" => Ok(Precond::Jacobi),
            "mg" | "multigrid" => Ok(Precond::Mg),
            o => Err(format!("unknown preconditioner '{o}' (use jacobi or mg)")),
        }
    }
}

/// Element form of the analysis.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ElemKind {
    /// Cubic voxel grid with 8-node hexahedra (default; fastest, stair-stepped on curved/sloped faces).
    #[default]
    Voxel,
    /// Body-fitted quadratic tetrahedra (isosurface-stuffed BCC lattice, 10-node elements): smooth curved
    /// surfaces, more accurate surface stresses, slower. Static analysis of a single part only.
    Tet10,
}

impl ElemKind {
    pub fn parse(s: &str) -> std::result::Result<ElemKind, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "voxel" | "hex" | "hex8" => Ok(ElemKind::Voxel),
            "tet10" | "tet" | "tets" => Ok(ElemKind::Tet10),
            o => Err(format!("unknown element form '{o}' (use voxel or tet10)")),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            ElemKind::Voxel => "voxel",
            ElemKind::Tet10 => "tet10",
        }
    }
}

/// Analysis request. Coordinates in selectors and `voxel` use the part's model units;
/// `force` is the total load in newtons, spread over the `load` faces by area.
#[derive(Debug, Clone)]
pub struct FemOptions {
    /// Face selector clamped in all directions (`min_x`, `bottom`, `tag:mount`, `a|b`, `a&b`, `!a`).
    pub fix: String,
    /// Partial (per-axis) supports in addition to `fix`; `fix` may be empty when this is not.
    pub fix_axes: Vec<AxisFix>,
    /// Face selector receiving `force` (empty = no total-force load).
    pub load: String,
    /// Total force vector in N spread over the `load` faces.
    pub force: [f64; 3],
    /// Further loads (pressure, torque, gravity, more forces), superposed with `load`/`force`.
    pub loads: Vec<Load>,
    /// Density override in kg/m³ (needed for gravity with a `custom` material).
    pub density: Option<f64>,
    /// Thermal expansion coefficient override in 1/K (needed for `custom` materials with thermal loads).
    pub alpha: Option<f64>,
    /// Material preset id (see [`list_materials`]) or `custom` with explicit values.
    pub material: String,
    pub e_gpa: Option<f64>,
    pub poisson: Option<f64>,
    pub yield_mpa: Option<f64>,
    /// Voxel edge in model units; `None` picks one automatically.
    pub voxel: Option<f64>,
    /// Upper bound on solid cells when picking the voxel size automatically.
    pub max_cells: usize,
    /// Relative CG residual target.
    pub tol: f64,
    pub max_iter: usize,
    /// CG preconditioner (default multigrid: ~10-20x fewer iterations than Jacobi).
    pub precond: Precond,
    /// Load cases solved on one model. When non-empty, `load`/`force`/`loads` act as loads common to every
    /// case (e.g. self-weight) and each case adds its own; use [`analyze_cases`] to get one solution per case.
    pub cases: Vec<LoadCase>,
    /// Number of vibration modes to compute (0 = none); see [`analyze_full`]. Needs a material density.
    pub modes: usize,
    /// Parts of an assembly with their materials (see [`analyze_assembly`] and the script wrappers). Empty = the
    /// single part analysed with `material`.
    pub parts: Vec<PartSpec>,
    /// Element form (default voxel). With `Tet10`, `voxel` is the BCC lattice spacing and `max_cells` budgets
    /// the node count; modes and assemblies are not supported.
    pub elem: ElemKind,
    /// Also solve at 1.5x the spacing and report how far the peak stress and displacement move (mesh-convergence
    /// check with a verdict). Single parts only; costs about 30 % extra for voxels.
    pub converge: bool,
    /// tet10 only: up to this many adaptive refinement cycles (solve, estimate the stress error per element,
    /// bisect the worst ~30 % of the error, re-solve; stops early once the peak stress moves < 2 %). 0 = off.
    pub adapt: usize,
    /// Required safety factor for the design verdict (default 1.5).
    pub required_sf: f64,
    /// Tresca instead of von Mises for the design safety factor.
    pub tresca: bool,
}

impl Default for FemOptions {
    fn default() -> Self {
        Self {
            fix: "bottom".into(),
            fix_axes: Vec::new(),
            load: String::new(),
            force: [0.0; 3],
            loads: Vec::new(),
            density: None,
            alpha: None,
            material: "steel".into(),
            e_gpa: None,
            poisson: None,
            yield_mpa: None,
            voxel: None,
            max_cells: 60_000,
            tol: 1e-7,
            max_iter: 20_000,
            precond: Precond::Mg,
            cases: Vec::new(),
            modes: 0,
            parts: Vec::new(),
            elem: ElemKind::Voxel,
            converge: false,
            adapt: 0,
            required_sf: 1.5,
            tresca: false,
        }
    }
}

/// Mesh-convergence check: the same model solved at `h` and at the coarser `h_coarse` (1.5 x `h`).
#[derive(Debug, Clone, Serialize)]
pub struct ConvergenceReport {
    pub h_coarse: f64,
    /// Change fine vs coarse in percent (positive = the finer mesh is higher).
    pub umax_change_pct: f64,
    pub vm_max_change_pct: f64,
    pub vm_p99_change_pct: f64,
    /// `stable` (< 5 %), `check` (5..15 %) or `singular?` (> 15 %, or a rising peak at stable displacement).
    pub verdict: String,
}

impl ConvergenceReport {
    fn compare(fine: &FemReport, coarse: &FemReport) -> ConvergenceReport {
        let ch = |a: f64, b: f64| if b.abs() > 0.0 { 100.0 * (a - b) / b.abs() } else { 0.0 };
        let peak = |r: &FemReport| r.vm_max_mpa.max(r.vm_surf_max_mpa);
        let du = ch(fine.umax_mm, coarse.umax_mm);
        let dmax = ch(peak(fine), peak(coarse));
        let dp99 = ch(fine.vm_headline_mpa, coarse.vm_headline_mpa);
        let worst = du.abs().max(dmax.abs());
        let verdict = if worst > 15.0 || (dmax > 5.0 && du.abs() < 2.0 && dmax > 3.0 * du.abs()) {
            "singular?"
        } else if worst >= 5.0 {
            "check"
        } else {
            "stable"
        };
        ConvergenceReport { h_coarse: coarse.h, umax_change_pct: du, vm_max_change_pct: dmax, vm_p99_change_pct: dp99, verdict: verdict.into() }
    }
}

/// Result of one part of an assembly.
#[derive(Debug, Clone, Serialize)]
pub struct PartReport {
    pub name: String,
    pub material: String,
    pub e_gpa: f64,
    pub yield_mpa: f64,
    pub cells: usize,
    pub mass_kg: f64,
    pub vm_p50_mpa: f64,
    /// p99 von Mises (max of cell and surface values) of this part.
    pub vm_p99_mpa: f64,
    /// Largest surface von Mises of this part.
    pub vm_max_mpa: f64,
    pub safety_factor: f64,
    /// True for the part with the lowest safety factor.
    pub worst: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct FemReport {
    /// Load case name (empty for the single-case API).
    pub case: String,
    pub part: Option<String>,
    pub material: String,
    pub e_gpa: f64,
    pub poisson: f64,
    pub yield_mpa: f64,
    pub unit: String,
    /// Element form (`voxel` or `tet10`).
    pub elem: String,
    /// Voxel edge (or tet lattice spacing) in model units.
    pub h: f64,
    /// Elements (voxel cells or tetrahedra).
    pub cells: usize,
    pub nodes: usize,
    pub dofs: usize,
    /// Voxel volume / mesh volume.
    pub voxel_volume_ratio: f64,
    pub mass_kg: f64,
    pub fix: String,
    pub fix_faces: usize,
    pub fixed_nodes: usize,
    pub loaded_nodes: usize,
    /// Each load as applied to the free nodes.
    pub loads: Vec<LoadSummary>,
    /// Total applied force (N) after clamped nodes dropped their share.
    pub force_n: [f64; 3],
    /// Total applied moment (N·m) about the model origin.
    pub moment_nm: [f64; 3],
    pub reaction_n: [f64; 3],
    /// `|R + F| / Σ|f_i|` after the solve (`Σ|f_i|` = |F| for a single directional force).
    pub equilibrium_error: f64,
    pub umax_mm: f64,
    /// Location of the largest displacement (model units).
    pub umax_at: [f64; 3],
    pub vm_p50_mpa: f64,
    pub vm_p99_mpa: f64,
    pub vm_max_mpa: f64,
    pub vm_max_at: [f64; 3],
    /// p99 / maximum of the von Mises stress recovered at the exposed surface (MPa), see [`recover_surface`].
    pub vm_surf_p99_mpa: f64,
    pub vm_surf_max_mpa: f64,
    pub vm_surf_max_at: [f64; 3],
    /// Headline stress: `max(p99 cell, p99 surface)` (MPa).
    pub vm_headline_mpa: f64,
    /// Per-part results of an assembly (empty for a single part). The top-level stress and safety-factor
    /// fields describe the part with the lowest safety factor.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub parts: Vec<PartReport>,
    /// `yield / vm_headline`.
    pub safety_factor: f64,
    pub iterations: usize,
    /// Preconditioner actually used (`jacobi` or `mg:<levels>`).
    pub precond: String,
    pub rel_residual: f64,
    pub converged: bool,
    pub solve_ms: f64,
    pub warnings: Vec<String>,
    /// Set with `converge`: the h vs 1.5 h comparison.
    pub convergence: Option<ConvergenceReport>,
    /// Design value outside the load/support zones, Tresca, required SF and mesh rules (single parts).
    pub design: Option<design::DesignCheck>,
}

fn fmt_g(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 {
        "0".into()
    } else if !(1e-3..1e5).contains(&a) {
        format!("{v:.3e}")
    } else if a >= 100.0 {
        format!("{v:.1}")
    } else if a >= 1.0 {
        format!("{v:.3}")
    } else {
        format!("{v:.4}")
    }
}

fn fmt_v(v: [f64; 3]) -> String {
    format!("({},{},{})", fmt_g(v[0]), fmt_g(v[1]), fmt_g(v[2]))
}

impl FemReport {
    /// One line per part of an assembly (empty string for a single part).
    fn parts_text(&self, indent: &str) -> String {
        let mut s = String::new();
        for p in &self.parts {
            s.push_str(&format!(
                "{indent}part {}{} [{} E={}GPa Re={}MPa, {} cells, {}kg]: vm p99={} max={} MPa SF={}\n",
                p.name,
                if p.worst { " (WORST)" } else { "" },
                p.material,
                fmt_g(p.e_gpa),
                fmt_g(p.yield_mpa),
                p.cells,
                fmt_g(p.mass_kg),
                fmt_g(p.vm_p99_mpa),
                fmt_g(p.vm_max_mpa),
                fmt_g(p.safety_factor)
            ));
        }
        s
    }

    /// Compact multi-line summary for agents.
    pub fn summary(&self) -> String {
        // Verdict first: the design verdict (outside the support/load zones, with the convergence and mesh rules)
        // when there is one, else the plain p99 safety factor.
        let (status, sf_head) = match (&self.design, self.converged) {
            (_, false) => ("FEM UNCONVERGED".to_string(), self.safety_factor),
            (Some(d), true) if d.verdict == "OK" && self.safety_factor < 1.0 => {
                ("FEM CHECK (design OK, but p99 yields near a support/load: see design note)".to_string(), d.sf_design)
            }
            (Some(d), true) => (format!("FEM {}", d.verdict), d.sf_design),
            (None, true) if self.safety_factor < 1.0 => ("FEM YIELD".to_string(), self.safety_factor),
            (None, true) => ("FEM OK".to_string(), self.safety_factor),
        };
        // A units mix-up makes every number meaningless: say so in the verdict, not only in a trailing warning.
        let status = if self.warnings.iter().any(|w| w.starts_with("the script has no units(")) {
            format!("{status} - UNITS? script has no units(...), metres assumed")
        } else {
            status
        };
        let req = self.design.as_ref().map_or(1.5, |d| d.required_sf);
        let u = &self.unit;
        let mat_label = if self.parts.is_empty() {
            format!("{} (E={}GPa nu={:.2} Re={}MPa)", self.material, fmt_g(self.e_gpa), self.poisson, fmt_g(self.yield_mpa))
        } else {
            format!("assembly of {} parts", self.parts.len())
        };
        let mut s = format!(
            "{status} | SF={} (req {}) | surface vm max={} MPa | u_max={}mm | {mat_label} h={}{u} cells={} dofs={} vox={:.1}% mass={}kg [{:.0}ms]\n",
            fmt_g(sf_head),
            fmt_g(req),
            fmt_g(self.vm_surf_max_mpa),
            fmt_g(self.umax_mm),
            fmt_g(self.h),
            self.cells,
            self.dofs,
            100.0 * self.voxel_volume_ratio,
            fmt_g(self.mass_kg),
            self.solve_ms
        );
        s.push_str(&format!(
            "  fix={} ({} faces, {} nodes) | R={}N\n",
            self.fix,
            self.fix_faces,
            self.fixed_nodes,
            fmt_v(self.reaction_n)
        ));
        let parts: Vec<String> = self
            .loads
            .iter()
            .map(|l| {
                let mut p = match &l.selector {
                    Some(sel) => format!("{}@{sel} ({}f) F={}N", l.kind, l.faces, fmt_v(l.force_n)),
                    None => format!("{} F={}N", l.kind, fmt_v(l.force_n)),
                };
                if l.kind == "torque" {
                    p.push_str(&format!(" M={}N*m", fmt_v(l.moment_nm)));
                }
                p
            })
            .collect();
        s.push_str(&format!("  loads: {}", parts.join("; ")));
        if self.loads.len() > 1 {
            s.push_str(&format!(" | total F={}N M={}N*m", fmt_v(self.force_n), fmt_v(self.moment_nm)));
        }
        s.push('\n');
        s.push_str(&format!(
            "  u_max={}mm @{}{u}\n  vm cell p50={} p99={} max={} | surf p99={} max={} MPa (surf max @{}{u}) | SF=Re/max(p99)={}\n",
            fmt_g(self.umax_mm),
            fmt_v(self.umax_at),
            fmt_g(self.vm_p50_mpa),
            fmt_g(self.vm_p99_mpa),
            fmt_g(self.vm_max_mpa),
            fmt_g(self.vm_surf_p99_mpa),
            fmt_g(self.vm_surf_max_mpa),
            fmt_v(self.vm_surf_max_at),
            fmt_g(self.safety_factor)
        ));
        s.push_str(&self.parts_text("  "));
        s.push_str(&format!(
            "  cg: {} it ({}) res={:.1e} eq_err={:.1e}",
            self.iterations, self.precond, self.rel_residual, self.equilibrium_error
        ));
        if let Some(d) = &self.design {
            s.push('\n');
            s.push_str(&d.text(u));
        }
        if let Some(c) = &self.convergence {
            s.push_str(&format!(
                "\n  converge: h={} vs {}{u}: u_max {:+.1}% vm_max {:+.1}% p99 {:+.1}% -> {}",
                fmt_g(self.h),
                fmt_g(c.h_coarse),
                c.umax_change_pct,
                c.vm_max_change_pct,
                c.vm_p99_change_pct,
                c.verdict
            ));
        }
        for w in &self.warnings {
            s.push_str("\n  warn: ");
            s.push_str(w);
        }
        s
    }
}

/// Full solution: grid, per-node displacements and per-element stresses (SI units).
pub struct FemSolution {
    pub grid: VoxelGrid,
    pub unit: Unit,
    /// Element index per grid cell (`u32::MAX` for empty cells).
    pub cell_elem: Vec<u32>,
    /// Grid cell of each element.
    pub elem_cell: Vec<usize>,
    /// Compact node id per grid node (`u32::MAX` if unused).
    pub node_map: Vec<u32>,
    /// Grid node of each compact node.
    pub node_grid: Vec<usize>,
    /// Displacements in metres, 3 per compact node.
    pub disp: Vec<f64>,
    /// Centre stress per element in Pa (Voigt xx, yy, zz, xy, yz, zx).
    pub stress: Vec<[f64; 6]>,
    /// Von Mises stress per element in Pa (cell centre).
    pub vm: Vec<f64>,
    /// Stress extrapolated to the exposed surface per element in Pa (cell value for interior elements).
    pub stress_surf: Vec<[f64; 6]>,
    /// Von Mises of `stress_surf` per element in Pa.
    pub vm_surf: Vec<f64>,
    /// Tetrahedral model and nodal results (`Some` for `elem = tet10`; the voxel fields above are then empty
    /// except `disp` (per node, metres), `stress`/`vm` (per element centre) and `stress_surf`/`vm_surf`).
    pub tet: Option<tetfem::TetSolution>,
    pub report: FemReport,
}

impl FemSolution {
    /// Element stress (Pa) of the solid cell containing `p` (model units).
    pub fn stress_at(&self, p: Vec3) -> Option<[f64; 6]> {
        if let Some(t) = &self.tet {
            return t.nearest_node(p, false, 1.5 * t.mesh.h).map(|n| t.node_stress[n]);
        }
        let (i, j, k) = self.grid.cell_coords_of(p);
        if !self.grid.is_solid_signed(i, j, k) {
            return None;
        }
        let c = self.grid.cell_index(i as usize, j as usize, k as usize);
        self.stress.get(self.cell_elem[c] as usize).copied()
    }

    /// Displacement (m) of the mesh node nearest to `p` (model units), if within one cell.
    pub fn displacement_at(&self, p: Vec3) -> Option<[f64; 3]> {
        if let Some(t) = &self.tet {
            return t.nearest_node(p, false, t.mesh.h).map(|n| [self.disp[3 * n], self.disp[3 * n + 1], self.disp[3 * n + 2]]);
        }
        let q = (p - self.grid.origin) / self.grid.h;
        let (i, j, k) = (q.x.round(), q.y.round(), q.z.round());
        if i < 0.0 || j < 0.0 || k < 0.0 {
            return None;
        }
        let (i, j, k) = (i as usize, j as usize, k as usize);
        if i > self.grid.nx || j > self.grid.ny || k > self.grid.nz {
            return None;
        }
        let n = self.node_map[self.grid.node_index(i, j, k)];
        if n == u32::MAX {
            return None;
        }
        let b = 3 * n as usize;
        Some([self.disp[b], self.disp[b + 1], self.disp[b + 2]])
    }

    /// Trilinearly interpolated displacement (m) at a point (model units) from the surrounding existing
    /// nodes (weights renormalised near the surface); zeros outside the grid.
    pub fn displacement_interp(&self, p: Vec3) -> [f64; 3] {
        if let Some(t) = &self.tet {
            let w = t.idw(p, true);
            if w.is_empty() {
                return t
                    .nearest_node(p, false, 4.0 * t.mesh.h)
                    .map_or([0.0; 3], |n| [self.disp[3 * n], self.disp[3 * n + 1], self.disp[3 * n + 2]]);
            }
            let mut acc = [0.0f64; 3];
            for (n, wn) in w {
                for (c, a) in acc.iter_mut().enumerate() {
                    *a += wn * self.disp[3 * n + c];
                }
            }
            return acc;
        }
        let q = (p - self.grid.origin) / self.grid.h;
        let (bi, bj, bk) = (q.x.floor(), q.y.floor(), q.z.floor());
        let (fx, fy, fz) = (q.x - bi, q.y - bj, q.z - bk);
        let mut acc = [0.0f64; 3];
        let mut wsum = 0.0;
        for dk in 0..2isize {
            for dj in 0..2isize {
                for di in 0..2isize {
                    let (i, j, k) = (bi as isize + di, bj as isize + dj, bk as isize + dk);
                    if i < 0 || j < 0 || k < 0 || i > self.grid.nx as isize || j > self.grid.ny as isize || k > self.grid.nz as isize {
                        continue;
                    }
                    let n = self.node_map[self.grid.node_index(i as usize, j as usize, k as usize)];
                    if n == u32::MAX {
                        continue;
                    }
                    let w = (if di == 0 { 1.0 - fx } else { fx })
                        * (if dj == 0 { 1.0 - fy } else { fy })
                        * (if dk == 0 { 1.0 - fz } else { fz });
                    let b = 3 * n as usize;
                    for (c, a) in acc.iter_mut().enumerate() {
                        *a += w * self.disp[b + c];
                    }
                    wsum += w;
                }
            }
        }
        if wsum > 1e-12 {
            [acc[0] / wsum, acc[1] / wsum, acc[2] / wsum]
        } else {
            self.displacement_at(p).unwrap_or([0.0; 3])
        }
    }

    /// Surface-recovered von Mises (Pa) of the solid cell nearest to a surface point `p` (model units).
    pub fn vm_near(&self, p: Vec3) -> Option<f64> {
        if let Some(t) = &self.tet {
            let w = t.idw(p, true);
            if w.is_empty() {
                return t.nearest_node(p, true, 3.0 * t.mesh.h).map(|n| t.node_vm[n]);
            }
            return Some(w.iter().map(|&(n, wn)| wn * t.node_vm[n]).sum());
        }
        let (ci, cj, ck) = self.grid.cell_coords_of(p);
        for r in 0..=2isize {
            let mut best: Option<(f64, usize)> = None;
            for dk in -r..=r {
                for dj in -r..=r {
                    for di in -r..=r {
                        let (i, j, k) = (ci + di, cj + dj, ck + dk);
                        if !self.grid.is_solid_signed(i, j, k) {
                            continue;
                        }
                        let c = self.grid.cell_index(i as usize, j as usize, k as usize);
                        let d = (self.grid.cell_center(c) - p).len_sq();
                        if best.is_none_or(|(bd, _)| d < bd) {
                            best = Some((d, c));
                        }
                    }
                }
            }
            if let Some((_, c)) = best {
                return self.vm_surf.get(self.cell_elem[c] as usize).copied();
            }
        }
        None
    }
}

fn now_ms() -> f64 {
    #[cfg(not(target_arch = "wasm32"))]
    {
        use std::time::{SystemTime, UNIX_EPOCH};
        SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_secs_f64() * 1e3).unwrap_or(0.0)
    }
    #[cfg(target_arch = "wasm32")]
    {
        0.0
    }
}

fn resolve_material(opts: &FemOptions) -> Result<FemMaterial> {
    let mut m = if opts.material.eq_ignore_ascii_case("custom") {
        FemMaterial {
            id: "custom".into(),
            label: "custom".into(),
            e_gpa: 0.0,
            poisson: 0.3,
            yield_mpa: 0.0,
            density: 0.0,
            alpha: 0.0,
        }
    } else {
        get_material(&opts.material).ok_or_else(|| {
            let ids: Vec<String> = list_materials().into_iter().map(|m| m.id).collect();
            FemError::Input(format!(
                "unknown material '{}' (presets: {}, or 'custom' with e_gpa/poisson/yield_mpa)",
                opts.material,
                ids.join(", ")
            ))
        })?
    };
    if let Some(e) = opts.e_gpa {
        m.e_gpa = e;
    }
    if let Some(nu) = opts.poisson {
        m.poisson = nu;
    }
    if let Some(y) = opts.yield_mpa {
        m.yield_mpa = y;
    }
    if let Some(d) = opts.density {
        m.density = d;
    }
    if let Some(a) = opts.alpha {
        m.alpha = a;
    }
    if !(m.e_gpa.is_finite() && m.e_gpa > 0.0) {
        return Err(FemError::Input("Young's modulus e_gpa must be > 0".into()));
    }
    if !(m.yield_mpa.is_finite() && m.yield_mpa > 0.0) {
        return Err(FemError::Input("yield_mpa must be > 0".into()));
    }
    if !(m.density.is_finite() && m.density >= 0.0) {
        return Err(FemError::Input(format!("density must be finite and >= 0 kg/m3 (got {})", m.density)));
    }
    Ok(m)
}

/// Upper bound on the voxel grid size (bounding box cells) when the voxel is chosen automatically.
const MAX_GRID_CELLS: f64 = 30e6;

/// Run a linear static analysis of one closed part (single load case; with `opts.cases` use [`analyze_cases`]).
pub fn analyze(mesh: &PolyMesh, unit: Unit, opts: &FemOptions) -> Result<FemSolution> {
    if !opts.cases.is_empty() {
        return Err(FemError::Input("load cases given: use analyze_cases (one solution per case)".into()));
    }
    Ok(analyze_cases(mesh, unit, opts)?.remove(0))
}

/// Analyse one closed part for every load case of `opts.cases` (or the single top-level load case) on one
/// voxel model: grid, operator and multigrid hierarchy are built once, only the loads change.
pub fn analyze_cases(mesh: &PolyMesh, unit: Unit, opts: &FemOptions) -> Result<Vec<FemSolution>> {
    if !opts.parts.is_empty() {
        return Err(FemError::Input("parts given: use analyze_assembly".into()));
    }
    let mut sols = run_analysis(mesh, unit, opts, false, None)?.0;
    if opts.converge {
        convergence_check(mesh, unit, opts, &mut sols)?;
    }
    design::design_checks(mesh, opts, &mut sols);
    Ok(sols)
}

/// Warning for walls with fewer than [`wall::MIN_CELLS`] cells through them, measured along the surface normal on
/// area-weighted points; names the share of the surface, the wall thickness, where it is and the voxel to use.
/// For an assembly the part with the largest thin share is reported.
fn thin_wall_warning(meshes: &[&PolyMesh], h: f64, mesh_vol: f64) -> Option<String> {
    let worst = meshes
        .iter()
        .filter_map(|m| wall::WallSamples::of(m)?.thinner_than(wall::MIN_CELLS * h))
        .filter(|t| wall::worth_warning(t, h))
        .max_by(|a, b| a.area_frac.total_cmp(&b.area_frac))?;
    let rec = worst.t_med / wall::WANT_CELLS;
    let est = (mesh_vol / (rec * rec * rec)) as u64;
    let (lo, hi) = (worst.lo, worst.hi);
    Some(format!(
        "thin walls: {:.0} % of the surface (x {}..{}, y {}..{}, z {}..{}) is on walls ~{} thick, measured along the normal, with only {:.1} cells through them (want >= 3); bending deflection and stresses there can be ~10 % off. Recommended voxel {} (~{} cells; raise max_cells to allow it)",
        100.0 * worst.area_frac,
        fmt_g(lo.x),
        fmt_g(hi.x),
        fmt_g(lo.y),
        fmt_g(hi.y),
        fmt_g(lo.z),
        fmt_g(hi.z),
        fmt_g(worst.t_med),
        worst.t_med / h,
        fmt_g(rec),
        est
    ))
}

/// Solve again at about 1.5 x the spacing and attach the comparison to every case. A coarse grid that does not fit
/// the geometry changes the modelled volume (a staircase, not discretisation error), so when its volume differs
/// from the fine model's by more than 2 % a few neighbouring factors are tried and the best one is kept.
fn convergence_check(mesh: &PolyMesh, unit: Unit, opts: &FemOptions, sols: &mut [FemSolution]) -> Result<()> {
    let h = sols[0].report.h;
    let vol0 = sols[0].report.voxel_volume_ratio;
    let mut o = opts.clone();
    o.converge = false;
    o.max_cells = usize::MAX / 4;
    let mut best: Option<(f64, Vec<FemSolution>)> = None;
    let mut last_err = None;
    for factor in [1.5, 1.25, 1.75, 1.4, 1.6, 2.0] {
        o.voxel = Some(h * factor);
        match run_analysis(mesh, unit, &o, false, None) {
            Ok((coarse, _)) if coarse.len() == sols.len() => {
                let dv = (coarse[0].report.voxel_volume_ratio - vol0).abs();
                let better = best.as_ref().is_none_or(|(d, _)| dv < *d);
                if better {
                    best = Some((dv, coarse));
                }
                if dv < 0.02 {
                    break;
                }
            }
            Ok(_) => {}
            Err(e) => last_err = Some(e),
        }
    }
    match best {
        Some((dv, coarse)) => {
            // A coarse grid with walls under the limit (that the fine grid resolves) moves the result through the
            // wall resolution, not only through discretisation: say so next to the verdict.
            let hc = coarse[0].report.h;
            let wall_note = wall::WallSamples::of(mesh).and_then(|ws| {
                let c = ws.thinner_than(wall::MIN_CELLS * hc).filter(|t| wall::worth_warning(t, hc))?;
                let fine_ok = ws.thinner_than(wall::MIN_CELLS * h).is_none_or(|t| !wall::worth_warning(&t, h));
                fine_ok.then(|| {
                    format!(
                        "converge: at the coarse voxel {} walls ~{} thick ({:.0} % of the surface) have only {:.1} cells through them while the fine model resolves them; part of the change is wall resolution, judge by the fine result",
                        fmt_g(hc),
                        fmt_g(c.t_med),
                        100.0 * c.area_frac,
                        c.t_med / hc
                    )
                })
            });
            for (f, c) in sols.iter_mut().zip(&coarse) {
                f.report.convergence = Some(ConvergenceReport::compare(&f.report, &c.report));
                if let Some(n) = &wall_note {
                    f.report.warnings.push(n.clone());
                }
                if dv >= 0.02 {
                    f.report.warnings.push(format!(
                        "converge: the coarse model's volume differs by {:.1} % from the fine one (the grid does not fit the geometry); treat the verdict with care",
                        dv * 100.0
                    ));
                }
            }
        }
        None => {
            let why = last_err.map_or_else(String::new, |e| format!(": {e}"));
            for f in sols.iter_mut() {
                f.report.warnings.push(format!("converge: the coarse solve failed{why}; refine or coarsen --voxel"));
            }
        }
    }
    Ok(())
}

/// Bonded multi-part assembly with per-part materials on one shared voxel grid. `parts` are `(name, closed
/// mesh)` in priority order (where two parts overlap, the later one owns the cell); `opts.parts` gives their
/// materials (parts without a spec use `opts.material`). Selectors are global (model coordinates) and
/// `part:NAME` / `part:NAME:SEL` restricts one to the faces of a part. Returns the combined surface mesh (for
/// rendering) and the analysis; the top-level report numbers describe the part with the lowest safety factor.
pub fn analyze_assembly(parts: &[(String, PolyMesh)], unit: Unit, opts: &FemOptions) -> Result<(PolyMesh, Analysis)> {
    if parts.is_empty() {
        return Err(FemError::Input("assembly needs at least one part".into()));
    }
    if opts.converge {
        return Err(FemError::Input("converge works on a single part, not on assemblies".into()));
    }
    if parts.len() >= u8::MAX as usize {
        return Err(FemError::Input(format!("too many parts ({}); at most {}", parts.len(), u8::MAX - 1)));
    }
    for (i, (n, _)) in parts.iter().enumerate() {
        if parts[..i].iter().any(|(m, _)| m == n) {
            return Err(FemError::Input(format!("part '{n}' given twice")));
        }
    }
    for sp in &opts.parts {
        if !parts.iter().any(|(n, _)| *n == sp.name) {
            return Err(FemError::Input(format!("part spec '{}' matches no part of the assembly", sp.name)));
        }
    }
    let mut mats = Vec::with_capacity(parts.len());
    for (name, m) in parts {
        let own = opts.parts.iter().find(|sp| sp.name == *name).and_then(|sp| sp.mat.as_deref());
        mats.push(match own {
            Some(id) => get_material(id).ok_or_else(|| {
                FemError::Input(format!("part '{name}': unknown material '{id}' (see fem_materials)"))
            })?,
            None => resolve_material(opts)?,
        });
        let vol = m.signed_volume().abs();
        if vol.is_nan() || vol <= 0.0 {
            return Err(FemError::Mesh(format!("part '{name}' has zero volume (is it closed?)")));
        }
    }
    let mut combined = PolyMesh::new();
    for (name, m) in parts {
        let start = combined.faces.len();
        combined.append_mesh(m);
        let tag = bc::part_tag(name);
        for f in &mut combined.faces[start..] {
            f.add_tag(tag.as_str());
        }
    }
    let asm = Assembly { names: parts.iter().map(|(n, _)| n.clone()).collect(), meshes: parts.iter().map(|(_, m)| m).collect(), mats };
    let (cases, modal) = run_analysis(&combined, unit, opts, true, Some(&asm))?;
    Ok((combined, Analysis { cases, modal }))
}

/// Parts of an assembly with their resolved materials (priority order; the later part wins an overlap).
struct Assembly<'a> {
    names: Vec<String>,
    meshes: Vec<&'a PolyMesh>,
    mats: Vec<FemMaterial>,
}

/// Static load cases (when loads are given) and/or the lowest `opts.modes` vibration modes (when `modes > 0`)
/// on one voxel model. A modal-only call needs neither loads nor supports (free-free bodies report their
/// rigid-body modes).
pub fn analyze_full(mesh: &PolyMesh, unit: Unit, opts: &FemOptions) -> Result<Analysis> {
    if !opts.parts.is_empty() {
        return Err(FemError::Input("parts given: use analyze_assembly".into()));
    }
    let (mut cases, modal) = run_analysis(mesh, unit, opts, true, None)?;
    if opts.converge && !cases.is_empty() {
        convergence_check(mesh, unit, opts, &mut cases)?;
    }
    design::design_checks(mesh, opts, &mut cases);
    Ok(Analysis { cases, modal })
}

fn run_analysis(
    mesh: &PolyMesh,
    unit: Unit,
    opts: &FemOptions,
    allow_modal: bool,
    assy: Option<&Assembly<'_>>,
) -> Result<(Vec<FemSolution>, Option<ModalSolution>)> {
    let want_modal = allow_modal && opts.modes > 0;
    let t0 = now_ms();
    let mat = resolve_material(opts)?;
    if !(opts.tol.is_finite() && opts.tol > 0.0 && opts.tol < 1.0) {
        return Err(FemError::Input(format!("tol must be in (0, 1) (got {}); the default is 1e-7", opts.tol)));
    }
    if opts.max_iter == 0 {
        return Err(FemError::Input("max_iter must be >= 1".into()));
    }
    if opts.max_cells == 0 {
        return Err(FemError::Input("max_cells must be >= 1".into()));
    }
    // Common loads (the top-level load/force/loads) and the case list.
    let mut common: Vec<Load> = Vec::new();
    if !opts.load.trim().is_empty() {
        common.push(Load::Force { sel: opts.load.clone(), force: opts.force });
    } else if opts.force.iter().any(|v| *v != 0.0) {
        return Err(FemError::Input("force given without a load selector".into()));
    }
    common.extend(opts.loads.iter().cloned());
    let mut case_defs: Vec<(String, Vec<Load>)> = Vec::new();
    if opts.cases.is_empty() {
        if !(want_modal && common.is_empty()) {
            case_defs.push((String::new(), common));
        }
    } else {
        for (i, c) in opts.cases.iter().enumerate() {
            let name = if c.name.trim().is_empty() { format!("case{}", i + 1) } else { c.name.trim().to_string() };
            if case_defs.iter().any(|(n, _)| *n == name) {
                return Err(FemError::Input(format!("duplicate load case name '{name}'")));
            }
            let mut l = common.clone();
            if !c.load.trim().is_empty() {
                l.push(Load::Force { sel: c.load.clone(), force: c.force });
            } else if c.force.iter().any(|v| *v != 0.0) {
                return Err(FemError::Input(format!("case '{name}': force given without a load selector")));
            }
            l.extend(c.loads.iter().cloned());
            if l.is_empty() {
                return Err(FemError::Input(format!("case '{name}' has no loads (and there are no common loads)")));
            }
            case_defs.push((name, l));
        }
    }
    for (name, ls) in &case_defs {
        if ls.is_empty() {
            return Err(FemError::Input("no loads: give load+force, or a pressure, torque or gravity load".into()));
        }
        for l in ls {
            l.validate().map_err(|e| match e {
                FemError::Input(m) if !name.is_empty() => FemError::Input(format!("case '{name}': {m}")),
                o => o,
            })?;
        }
    }
    let modal_only = want_modal && case_defs.is_empty();
    if opts.fix.trim().is_empty() && opts.fix_axes.is_empty() && !modal_only {
        return Err(FemError::Input("no supports: give fix and/or fix_axes".into()));
    }
    let fix_sel = if opts.fix.trim().is_empty() {
        None
    } else {
        Some(parse_selector(&opts.fix).map_err(|e| FemError::Input(format!("fix: {e}")))?)
    };

    let s = unit.meters_per_unit();
    let bb = mesh.aabb();
    if !bb.is_valid() {
        return Err(FemError::Mesh("part is empty".into()));
    }
    let size = bb.size();
    let min_dim = size.x.min(size.y).min(size.z);
    let mesh_vol = match assy {
        Some(a) => a.meshes.iter().map(|m| m.signed_volume().abs()).sum(),
        None => mesh.signed_volume().abs(),
    };
    if mesh_vol.is_nan() || mesh_vol <= 0.0 {
        return Err(FemError::Mesh("part has zero volume (is it closed?)".into()));
    }
    let mut warnings = Vec::new();
    // Thin-wall reference thickness from the core's opposite-wall raycast screen (1st percentile, so a few
    // sharp tips do not dominate; falls back to the minimum).
    let wall_of = |m: &PolyMesh| -> Option<f64> {
        sculta_core::features::extract_features(m)
            .wall_thickness
            .map(|w| if w.p01 > 0.0 { w.p01 } else { w.min })
            .filter(|w| w.is_finite() && *w > 0.0)
    };
    let wall_ref: Option<f64> = match assy {
        Some(a) => a.meshes.iter().filter_map(|m| wall_of(m)).fold(None, |acc: Option<f64>, w| Some(acc.map_or(w, |a| a.min(w)))),
        None => wall_of(mesh),
    };

    if opts.elem == ElemKind::Tet10 {
        if want_modal {
            return Err(FemError::Input("elem tet10 supports static analysis only: modal analysis (modes) needs elem voxel".into()));
        }
        if assy.is_some() {
            return Err(FemError::Input("elem tet10 supports a single part only: assemblies (parts) need elem voxel".into()));
        }
        let sols = tetfem::run_tet(&tetfem::TetInput {
            mesh,
            unit,
            opts,
            mat: &mat,
            case_defs: &case_defs,
            fix_sel,
            wall_ref,
            mesh_vol,
            size,
            t0,
        })?;
        return Ok((sols, None));
    }

    // Voxel size.
    let h = match opts.voxel {
        Some(v) => {
            if !(v.is_finite() && v > 0.0) {
                return Err(FemError::Input(format!("voxel must be > 0 (got {v})")));
            }
            v
        }
        None => {
            // Ideal: 6 cells across the smallest bbox dimension and >= 3 cells through the thin walls; the
            // finest allowed is set by the cell budget (and by the size of the voxel grid itself).
            let h_bulk = min_dim / 6.0;
            let h_ideal = match wall_ref {
                Some(w) => h_bulk.min(w / 3.0),
                None => h_bulk,
            };
            let h_cap = (mesh_vol / opts.max_cells.max(100) as f64).cbrt();
            let h_grid = (size.x * size.y * size.z / MAX_GRID_CELLS).cbrt();
            h_ideal.max(h_cap).max(h_grid)
        }
    };
    // Cut cells (finite-cell volume fractions) are the default for one part; `SCULTA_FC=off` restores the
    // plain cell-centre occupancy, `SCULTA_FC=SUB,MINFRAC` tunes the sub-sampling and the smallest kept fill.
    let fc_cfg: Option<(usize, f64)> = match std::env::var("SCULTA_FC").ok().as_deref() {
        Some("off" | "0") => None,
        Some(v) => v.split_once(',').and_then(|(a, b)| Some((a.parse().ok()?, b.parse().ok()?))).or(Some((8, 0.05))),
        None => Some((8, 0.05)),
    };
    let mut frac_cells: Vec<f32> = Vec::new();
    let mut cell_slab: Vec<Option<crate::voxel::CellShape>> = Vec::new();
    let (grid, owner, overlaps) = match assy {
        Some(a) => voxelize_parts(&a.meshes, h).map_err(FemError::Mesh)?,
        None => match fc_cfg {
            Some((sub, thr)) => {
                let (g, mut f, c) = voxelize_frac_moments(mesh, h, sub, thr).map_err(FemError::Mesh)?;
                if !matches!(std::env::var("SCULTA_SLAB").ok().as_deref(), Some("off" | "0")) {
                    cell_slab = crate::voxel::cut_cell_slabs(mesh, &g, sub, &mut f, &c).map_err(FemError::Mesh)?;
                }
                frac_cells = f;
                (g, Vec::new(), 0)
            }
            None => (voxelize(mesh, h).map_err(FemError::Mesh)?, Vec::new(), 0),
        },
    };
    let n_cells = grid.solid_count();
    if overlaps > 0 {
        warnings.push(format!(
            "{overlaps} cells lie inside more than one part; the later part in the list owns them (check the parts do not overlap, e.g. a pin and its bore)"
        ));
    }
    if n_cells == 0 {
        return Err(FemError::Mesh(format!(
            "no solid voxels at h={} (part thinner than the voxel size)",
            fmt_g(h)
        )));
    }
    if unit == Unit::Meter && size.x.max(size.y).max(size.z) > 5.0 {
        warnings.push(format!(
            "the script has no units(...) so coordinates are metres: this part is {} m long (mass {} kg). If you meant millimetres put units(\"mm\") first; loads and stresses are wrong otherwise",
            fmt_g(size.x.max(size.y).max(size.z)),
            fmt_g(mesh_vol * s * s * s * 7800.0)
        ));
    }
    let through = min_dim / h;
    if through < 4.0 {
        warnings.push(format!(
            "only {through:.1} cells across the thinnest bbox dimension; bending results unreliable (pass voxel <= {})",
            fmt_g(min_dim / 4.0)
        ));
    }
    let wall_meshes: Vec<&PolyMesh> = match assy {
        Some(a) => a.meshes.clone(),
        None => vec![mesh],
    };
    if let Some(w) = thin_wall_warning(&wall_meshes, h, mesh_vol) {
        warnings.push(w);
    }
    let vox_cells = if frac_cells.is_empty() {
        n_cells as f64
    } else {
        grid.solid.iter().zip(&frac_cells).filter(|(s, _)| **s).map(|(_, f)| *f as f64).sum()
    };
    let vox_ratio = vox_cells * h * h * h / mesh_vol;
    if (vox_ratio - 1.0).abs() > 0.05 {
        warnings.push(format!(
            "voxel volume deviates {:+.1}% from the mesh; refine voxel for thin or curved features",
            100.0 * (vox_ratio - 1.0)
        ));
    }

    // Elements and compact nodes.
    let mut cell_elem = vec![u32::MAX; grid.solid.len()];
    let mut elem_cell = Vec::with_capacity(n_cells);
    let mut node_map = vec![u32::MAX; grid.node_count()];
    let mut node_grid = Vec::new();
    let mut elems: Vec<[u32; 8]> = Vec::with_capacity(n_cells);
    let mut elem_part: Vec<u8> = Vec::with_capacity(n_cells);
    for c in 0..grid.solid.len() {
        if !grid.solid[c] {
            continue;
        }
        let (i, j, k) = grid.cell_ijk(c);
        let gn = grid.cell_nodes(i, j, k);
        let mut en = [0u32; 8];
        for (slot, &g) in en.iter_mut().zip(gn.iter()) {
            if node_map[g] == u32::MAX {
                node_map[g] = node_grid.len() as u32;
                node_grid.push(g);
            }
            *slot = node_map[g];
        }
        cell_elem[c] = elems.len() as u32;
        elem_cell.push(c);
        elem_part.push(if owner.is_empty() { 0 } else { owner[c] });
        elems.push(en);
    }
    let n_nodes = node_grid.len();
    let n_dofs = 3 * n_nodes;

    // Boundary conditions.
    let mut fix_bs = bc::BoundarySelection { faces: Vec::new(), mesh_faces: 0 };
    let mut fixed_node = vec![false; n_nodes];
    if let Some(sel) = &fix_sel {
        fix_bs = select_boundary_faces(mesh, &grid, sel);
        if fix_bs.faces.is_empty() {
            return Err(FemError::Model(bc::no_faces_with_extent(mesh, "fix", &opts.fix, fix_bs.mesh_faces, h)));
        }
        for &(cell, d) in &fix_bs.faces {
            let (i, j, k) = grid.cell_ijk(cell);
            for g in face_nodes(&grid, i, j, k, d) {
                let n = node_map[g];
                if n != u32::MAX {
                    fixed_node[n as usize] = true;
                }
            }
        }
    }
    let dir_tag = opts.fix.split(|c: char| !c.is_ascii_alphanumeric() && c != '_').any(|t| matches!(t, "top" | "bottom" | "left" | "right" | "front" | "back" | "side"));
    if dir_tag {
        // A support that is a thick 3D region (not a face, a ring or a bore wall) is usually a tag such as
        // `bottom`/`top`, which select by face NORMAL (every downward-facing face), not by position.
        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
        for n in (0..n_nodes).filter(|&n| fixed_node[n]) {
            let p = grid.node_pos(node_grid[n]).to_array();
            for a in 0..3 {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
        }
        let sz = size.to_array();
        if (0..3).all(|a| sz[a] > 0.0 && (hi[a] - lo[a]) / sz[a] > 0.4) {
            warnings.push(format!(
                "the fix selection '{}' spans {:.0}% x {:.0}% x {:.0}% of the part: tags like bottom/top select every face by normal direction, not just the end face; use min_z/max_z or a coordinate selector (z<0.1) for an end support",
                opts.fix,
                100.0 * (hi[0] - lo[0]) / sz[0],
                100.0 * (hi[1] - lo[1]) / sz[1],
                100.0 * (hi[2] - lo[2]) / sz[2]
            ));
        }
    }
    // Per-axis supports: DOF-level mask on top of the fully fixed nodes.
    let mut axis_fixed = vec![[false; 3]; n_nodes];
    let mut axis_faces: Vec<(usize, usize)> = Vec::new();
    let mut radial_node = vec![false; n_nodes];
    for af in &opts.fix_axes {
        let sel = parse_selector(&af.sel).map_err(|e| FemError::Input(format!("fix_axes: {e}")))?;
        let bs = select_boundary_faces(mesh, &grid, &sel);
        if bs.faces.is_empty() {
            return Err(FemError::Model(bc::no_faces_with_extent(mesh, "fix_axes", &af.sel, bs.mesh_faces, h)));
        }
        for &(cell, d) in &bs.faces {
            let (i, j, k) = grid.cell_ijk(cell);
            for g in face_nodes(&grid, i, j, k, d) {
                let n = node_map[g];
                if n != u32::MAX {
                    for (fixed, on) in axis_fixed[n as usize].iter_mut().zip(af.axes.iter()) {
                        *fixed |= *on;
                    }
                    if af.radial {
                        radial_node[n as usize] = true;
                    }
                }
            }
        }
        axis_faces.extend(bs.faces);
    }
    let any_fix: Vec<bool> =
        (0..n_nodes).map(|n| fixed_node[n] || radial_node[n] || axis_fixed[n].iter().any(|&b| b)).collect();
    let n_fixed = any_fix.iter().filter(|&&f| f).count();

    // Rigid-body checks: every face-connected body must touch a fixed node; fixed set not collinear.
    let mut comp = vec![u32::MAX; grid.solid.len()];
    let mut n_comp = 0u32;
    let mut comp_fixed = Vec::new();
    let mut queue = VecDeque::new();
    for start in 0..grid.solid.len() {
        if !grid.solid[start] || comp[start] != u32::MAX {
            continue;
        }
        comp[start] = n_comp;
        queue.push_back(start);
        let mut has_fixed = false;
        while let Some(c) = queue.pop_front() {
            let e = cell_elem[c] as usize;
            if elems[e].iter().any(|&n| any_fix[n as usize]) {
                has_fixed = true;
            }
            let (i, j, k) = grid.cell_ijk(c);
            for dv in DIRS {
                let (ni, nj, nk) = (i as isize + dv[0], j as isize + dv[1], k as isize + dv[2]);
                if grid.is_solid_signed(ni, nj, nk) {
                    let nc = grid.cell_index(ni as usize, nj as usize, nk as usize);
                    if comp[nc] == u32::MAX {
                        comp[nc] = n_comp;
                        queue.push_back(nc);
                    }
                }
            }
        }
        comp_fixed.push(has_fixed);
        n_comp += 1;
    }
    let floating = if modal_only { 0 } else { comp_fixed.iter().filter(|&&f| !f).count() };
    if floating > 0 {
        return Err(FemError::Model(format!(
            "{floating} of {n_comp} voxel bodies are not connected to the fixed faces (floating part or thin bridge below voxel size; refine voxel or fix them)"
        )));
    }
    let fixed_pos: Vec<Vec3> = (0..n_nodes)
        .filter(|&n| any_fix[n])
        .map(|n| grid.node_pos(node_grid[n]))
        .collect();
    if !modal_only && !fixed_set_is_stable(&fixed_pos, h) {
        return Err(FemError::Model(
            "fixed nodes are collinear; the part could rotate (fix a face, not an edge)".into(),
        ));
    }

    // Solve.
    // One FemMaterial per part (a single part uses `mat`); one HexElement per distinct Poisson ratio.
    let part_mats: Vec<FemMaterial> = match assy {
        Some(a) => a.mats.clone(),
        None => vec![mat.clone()],
    };
    let mut els: Vec<HexElement> = Vec::new();
    let mut nus: Vec<f64> = Vec::new();
    let mut part_set: Vec<usize> = Vec::with_capacity(part_mats.len());
    for pm in &part_mats {
        let idx = match nus.iter().position(|&n| n == pm.poisson) {
            Some(i) => i,
            None => {
                els.push(HexElement::new(pm.poisson).map_err(FemError::Input)?);
                nus.push(pm.poisson);
                nus.len() - 1
            }
        };
        part_set.push(idx);
    }
    let e_pa_of = |pi: usize| part_mats[pi].e_gpa * 1e9;
    let e_ref = (0..part_mats.len()).map(e_pa_of).fold(0.0, f64::max);
    let h_m = h * s;
    // Cut cells carry only their filled volume: mass and thermal load scale with the fill fraction.
    let elem_fill: Vec<f64> = elem_cell.iter().map(|&c| if frac_cells.is_empty() { 1.0 } else { frac_cells[c] as f64 }).collect();
    let elem_rho: Vec<f64> = elem_part.iter().zip(&elem_fill).map(|(&p, f)| part_mats[p as usize].density * f).collect();
    let elem_thermal: Vec<[f64; 3]> = elem_part
        .iter()
        .zip(&elem_fill)
        .map(|(&p, f)| {
            let m = &part_mats[p as usize];
            [m.e_gpa * 1e9 * f, m.poisson, m.alpha]
        })
        .collect();
    // Radial bearing seats: u·r̂ = 0 about the Z axis, by a stiff penalty (100 · E·h, i.e. ~1 % leak).
    let radial: Vec<(u32, [f64; 3])> = (0..n_nodes)
        .filter(|&n| radial_node[n] && !fixed_node[n])
        .filter_map(|n| {
            let p = grid.node_pos(node_grid[n]);
            let r = p.x.hypot(p.y);
            (r > 1e-9 * h.max(1.0)).then(|| (n as u32, [p.x / r, p.y / r, 0.0]))
        })
        .collect();
    let mut op = HexOperator::new(&els[0].k, &elems, e_pa_of(0) * h_m, n_dofs)
        .with_threads(solver::default_threads(), solver::PARALLEL_MIN_ELEMS)
        .with_radial_constraints(radial, 1e2 * e_ref * h_m);
    // Per-element stress operator of slab cut cells (palette index, operators); empty = centre of the full cell.
    let mut slab_stress: (Vec<u8>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
    if assy.is_none() && !frac_cells.is_empty() {
        let (kes, set, sops) = cut_cell_palette(&els[0].k, part_mats[0].poisson, &elem_cell, &cell_slab).map_err(FemError::Input)?;
        slab_stress = (set.clone(), sops);
        op = op.with_materials(solver::ElemMaterials {
            kes,
            set,
            scale: elem_cell.iter().map(|&c| e_pa_of(0) * h_m * frac_cells[c] as f64).collect(),
        });
    }
    if assy.is_some() {
        op = op.with_materials(solver::ElemMaterials {
            kes: els.iter().map(|e| e.k.clone()).collect(),
            set: elem_part.iter().map(|&p| part_set[p as usize] as u8).collect(),
            scale: elem_part.iter().map(|&p| e_pa_of(p as usize) * h_m).collect(),
        });
    }
    let mut fixed_dof = vec![false; n_dofs];
    for n in 0..n_nodes {
        for a in 0..3 {
            if fixed_node[n] || axis_fixed[n][a] {
                fixed_dof[3 * n + a] = true;
            }
        }
    }
    if op.has_radial_constraints() {
        warnings.push(
            "radial supports leave rotation about Z free: u_max may include an arbitrary rigid rotation; judge stresses and relative deflections".into(),
        );
    }
    let mg = if opts.precond == Precond::Mg {
        let m = multigrid::Multigrid::build(&op, &grid, &node_grid, &elem_cell, &fixed_dof);
        if m.is_none() && n_dofs > multigrid::COARSEST_DOFS {
            warnings.push("multigrid skipped (model too small or coarse level not factorisable): using Jacobi".into());
        }
        m
    } else {
        None
    };
    let modal_sol = if want_modal {
        let t_modal = now_ms();
        if !part_mats.iter().all(|m| m.density.is_finite() && m.density > 0.0) {
            return Err(FemError::Input(
                "modal analysis needs a density > 0 kg/m3 (material has none: pass density)".into(),
            ));
        }
        if opts.modes > MAX_MODES {
            return Err(FemError::Input(format!("modes must be <= {MAX_MODES} (got {})", opts.modes)));
        }
        let mut mass = vec![0.0; n_dofs];
        for (e, el) in elems.iter().enumerate() {
            let m_corner = elem_rho[e] * h_m * h_m * h_m / 8.0;
            for &n in el {
                for c in 0..3 {
                    mass[3 * n as usize + c] += m_corner;
                }
            }
        }
        let pos: Vec<[f64; 3]> = node_grid
            .iter()
            .map(|&g| {
                let p = grid.node_pos(g) * s;
                [p.x, p.y, p.z]
            })
            .collect();
        let n_fixed_dof = fixed_dof.iter().filter(|&&f| f).count();
        let rigid_hint = if op.has_radial_constraints() {
            1
        } else if n_fixed_dof < 6 {
            6
        } else {
            0
        };
        let out = modal::compute(&modal::ModalInput {
            op: &op,
            mg: mg.as_ref(),
            fixed: &fixed_dof,
            mass: &mass,
            pos: &pos,
            n_modes: opts.modes,
            rigid_hint,
            tol: MODAL_TOL,
            max_iter: opts.max_iter.min(500),
        });
        let mut w = warnings.clone();
        if !out.converged {
            w.push(format!(
                "modal solver stopped after {} iterations at residual {:.1e}; frequencies approximate",
                out.iterations, out.residual
            ));
        }
        let n_rigid = out.modes.iter().filter(|m| m.rigid).count();
        if n_rigid > rigid_hint {
            w.push(format!("{n_rigid} rigid-body modes found (the supports leave the part free to move); fewer than {} elastic modes shown", opts.modes));
        }
        let report = ModalReport {
            part: None,
            material: part_mats.iter().map(|m| m.id.as_str()).collect::<Vec<_>>().join("+"),
            e_gpa: part_mats[0].e_gpa,
            poisson: part_mats[0].poisson,
            density: part_mats[0].density,
            unit: unit.symbol().to_string(),
            h,
            cells: n_cells,
            nodes: n_nodes,
            dofs: n_dofs,
            mass_kg: out.total_mass_kg,
            fix: {
                let mut parts = Vec::new();
                if !opts.fix.trim().is_empty() {
                    parts.push(opts.fix.clone());
                }
                parts.extend(opts.fix_axes.iter().map(AxisFix::label));
                if parts.is_empty() { "none (free-free)".to_string() } else { parts.join(" + ") }
            },
            fixed_nodes: n_fixed,
            modes: out.modes.clone(),
            iterations: out.iterations,
            precond: match &mg {
                Some(m) => format!("mg:{}", m.n_levels()),
                None => "jacobi".to_string(),
            },
            residual: out.residual,
            converged: out.converged,
            solve_ms: now_ms() - t_modal,
            warnings: w,
        };
        Some(ModalSolution {
            grid: grid.clone(),
            unit,
            cell_elem: cell_elem.clone(),
            elem_cell: elem_cell.clone(),
            node_map: node_map.clone(),
            node_grid: node_grid.clone(),
            elems: elems.clone(),
            shapes: out.shapes,
            report,
        })
    } else {
        None
    };
    let base_warnings = warnings;
    let mut outs = Vec::with_capacity(case_defs.len());
    for (ci, (case_name, case_loads)) in case_defs.iter().enumerate() {
    let t_case = if ci == 0 { t0 } else { now_ms() };
    let mut warnings = base_warnings.clone();
    let model = Model {
        mesh,
        grid: &grid,
        node_map: &node_map,
        node_grid: &node_grid,
        elems: &elems,
        fixed: &fixed_node,
        unit_m: s,
        density: mat.density,
        elem_density: Some(&elem_rho),
        elem_thermal: Some(&elem_thermal),
        elem_fill: &elem_fill,
        elem_cell: &elem_cell,
    };
    let asm = assemble(&model, case_loads)?;
    warnings.extend(asm.warnings.iter().cloned());
    let f_total: Vec<f64> = asm.f.iter().zip(&asm.f_thermal).map(|(a, b)| a + b).collect();
    let f = &f_total;
    let n_loaded = asm.loaded_nodes;
    let thermal = loads::thermal_field(case_loads);
    if op.has_radial_constraints() {
        let mz = asm.moment_nm[2];
        if mz.abs() > 1e-4 * asm.abs_sum * size.x.max(size.y).max(size.z) * s + 1e-9 {
            warnings.push(format!(
                "net moment about Z is {} N*m but radial supports let the part rotate freely about Z: no equilibrium, the solve will not converge. Balance the torque (e.g. an equal and opposite torque) or pin the rotation with a point support",
                fmt_g(mz)
            ));
        }
    }
    let mut u = vec![0.0; n_dofs];
    let precond_label = match &mg {
        Some(m) => format!("mg:{}", m.n_levels()),
        None => "jacobi".to_string(),
    };
    let mut cg = solve_pcg_with(&op, f, &fixed_dof, opts.tol, opts.max_iter, &mut u, mg.as_ref());
    let mut precond_label = precond_label;
    if cg.mg_dropped {
        warnings.push("multigrid converged poorly (thin or weakly connected geometry); continued with Jacobi".into());
        precond_label = "jacobi (mg dropped)".to_string();
    }
    if mg.is_some() && !cg.converged {
        // Safety net (e.g. an almost singular coarse level): redo the solve with the plain Jacobi CG.
        warnings.push(format!(
            "multigrid CG did not converge ({} it, residual {:.1e}); re-solved with Jacobi",
            cg.iterations, cg.rel_residual
        ));
        cg = solve_pcg_with(&op, f, &fixed_dof, opts.tol, opts.max_iter, &mut u, None);
        precond_label = "jacobi".to_string();
    }
    if !cg.converged {
        warnings.push(format!(
            "CG stopped after {} iterations at residual {:.1e}; results approximate",
            cg.iterations, cg.rel_residual
        ));
    }

    // Reactions and equilibrium.
    let mut ku = vec![0.0; n_dofs];
    op.apply_elastic(&u, &mut ku);
    let mut reaction = [0.0f64; 3];
    for n in 0..n_nodes {
        for c in 0..3 {
            if fixed_dof[3 * n + c] {
                reaction[c] += ku[3 * n + c] - asm.f_thermal[3 * n + c];
            }
        }
    }
    for (r, p) in reaction.iter_mut().zip(op.radial_reaction(&u)) {
        *r -= p;
    }
    let eq_err = ((reaction[0] + asm.force_n[0]).powi(2)
        + (reaction[1] + asm.force_n[1]).powi(2)
        + (reaction[2] + asm.force_n[2]).powi(2))
    .sqrt()
        / asm.abs_sum;

    // Stresses.
    let mut stress = Vec::with_capacity(elems.len());
    let mut vm = Vec::with_capacity(elems.len());
    for (e, en) in elems.iter().enumerate() {
        let pi = elem_part[e] as usize;
        let sig_scale = e_pa_of(pi) / h_m;
        let el = &els[part_set[pi]];
        let s_op: &[f64] = match slab_stress.0.get(e) {
            Some(&id) if id > 0 => &slab_stress.1[id as usize],
            _ => &el.s_center,
        };
        let mut ue = [0.0f64; 24];
        for (n, &node) in en.iter().enumerate() {
            let b = 3 * node as usize;
            ue[3 * n..3 * n + 3].copy_from_slice(&u[b..b + 3]);
        }
        let mut sv = [0.0f64; 6];
        for (r, out) in sv.iter_mut().enumerate() {
            let row = &s_op[r * 24..(r + 1) * 24];
            *out = sig_scale * row.iter().zip(ue.iter()).map(|(a, b)| a * b).sum::<f64>();
        }
        if let Some(tf) = &thermal {
            // sigma = D (eps - alpha dT I): subtract the free-expansion stress E alpha dT / (1 - 2 nu)
            let pm = &part_mats[pi];
            let dt = tf.at(grid.cell_center(elem_cell[e]).to_array());
            let sth = pm.e_gpa * 1e9 * pm.alpha * dt / (1.0 - 2.0 * pm.poisson);
            for v in sv.iter_mut().take(3) {
                *v -= sth;
            }
        }
        vm.push(von_mises(&sv));
        stress.push(sv);
    }
    // Faces carrying a fixity or a load keep the raw extrapolation; every other exposed face is traction
    // free, so its stress is projected onto the tangent plane of the true mesh normal.
    let skip: std::collections::HashSet<usize> = fix_bs
        .faces
        .iter()
        .chain(axis_faces.iter())
        .chain(asm.loaded_faces.iter())
        .map(|&(cell, d)| cell * 6 + d)
        .collect();
    let free_normals = bc::free_face_normals(mesh, &grid, &skip);
    let (stress_surf, vm_surf) =
        recover_surface(&grid, &cell_elem, &elem_cell, &stress, &vm, &free_normals);
    let ne = elems.len();
    // Peak value: neighbour-confirmed surface value (single-part voxel analyses), see
    // `confirmed_surface_vm`. `SCULTA_PEAK=raw` keeps the single-cell value (also reported as `peak_raw`).
    let smooth_peak = assy.is_none() && std::env::var("SCULTA_PEAK").map_or(true, |v| v != "raw");
    let vm_surf_s: Vec<f64> = if smooth_peak {
        (0..ne).map(|e| voxel::confirmed_surface_vm(&grid, &cell_elem, &elem_cell, &vm_surf, e)).collect()
    } else {
        vm_surf.clone()
    };
    struct PartStats {
        cells: usize,
        p50: f64,
        p99_cell: f64,
        p99_surf: f64,
        p99: f64,
        imax: usize,
        vmax_cell: f64,
        imax_s: usize,
        vmax: f64,
        yield_pa: f64,
        sf: f64,
    }
    let stats_for = |pi: usize| -> Option<PartStats> {
        let idx: Vec<usize> =
            if assy.is_some() { (0..ne).filter(|&e| elem_part[e] as usize == pi).collect() } else { (0..ne).collect() };
        if idx.is_empty() {
            return None;
        }
        let v: Vec<f64> = idx.iter().map(|&e| vm[e]).collect();
        let vs: Vec<f64> = idx.iter().map(|&e| vm_surf[e]).collect();
        let argmax = |a: &[f64]| a.iter().enumerate().fold((0usize, 0.0f64), |acc, (i, &x)| if x > acc.1 { (i, x) } else { acc });
        let (i1, vmax_cell) = argmax(&v);
        let vs_s: Vec<f64> = idx.iter().map(|&e| vm_surf_s[e]).collect();
        let (i2, vmax) = argmax(&vs_s);
        let (p99_cell, p99_surf) = (percentile(&v, 0.99), percentile(&vs, 0.99));
        let p99 = p99_cell.max(p99_surf);
        let yield_pa = part_mats[pi].yield_mpa * 1e6;
        Some(PartStats {
            cells: idx.len(),
            p50: percentile(&v, 0.5),
            p99_cell,
            p99_surf,
            p99,
            imax: idx[i1],
            vmax_cell,
            imax_s: idx[i2],
            vmax,
            yield_pa,
            sf: if p99 > 0.0 { yield_pa / p99 } else { f64::INFINITY },
        })
    };
    let all_stats: Vec<Option<PartStats>> = (0..part_mats.len()).map(stats_for).collect();
    let worst = all_stats
        .iter()
        .enumerate()
        .filter_map(|(i, st)| st.as_ref().map(|st| (i, st.sf)))
        .fold(None, |acc: Option<(usize, f64)>, (i, sf)| if acc.is_none_or(|(_, b)| sf < b) { Some((i, sf)) } else { acc })
        .map(|(i, _)| i)
        .ok_or_else(|| FemError::Model("no solid elements".into()))?;
    let hs = all_stats[worst].as_ref().expect("worst part has elements");
    for (pi, st) in all_stats.iter().enumerate() {
        if st.is_none() {
            let nm = assy.map(|a| a.names[pi].as_str()).unwrap_or("?");
            warnings.push(format!("part '{nm}' has no voxel cells at h={} (thinner than the voxel size); it is not in the model", fmt_g(h)));
        }
    }
    let (p50, p99_cell, p99_surf, p99) = (hs.p50, hs.p99_cell, hs.p99_surf, hs.p99);
    let (imax, vmax_cell, imax_s, vmax) = (hs.imax, hs.vmax_cell, hs.imax_s, hs.vmax);
    let vm_max_at = grid.cell_center(elem_cell[imax]).to_array();
    let vm_surf_max_at = grid.cell_center(elem_cell[imax_s]).to_array();
    let part_reports: Vec<PartReport> = match assy {
        None => Vec::new(),
        Some(a) => all_stats
            .iter()
            .enumerate()
            .filter_map(|(pi, st)| {
                st.as_ref().map(|st| PartReport {
                    name: a.names[pi].clone(),
                    material: part_mats[pi].id.clone(),
                    e_gpa: part_mats[pi].e_gpa,
                    yield_mpa: part_mats[pi].yield_mpa,
                    cells: st.cells,
                    mass_kg: st.cells as f64 * h_m * h_m * h_m * part_mats[pi].density,
                    vm_p50_mpa: st.p50 / 1e6,
                    vm_p99_mpa: st.p99 / 1e6,
                    vm_max_mpa: st.vmax / 1e6,
                    safety_factor: st.sf,
                    worst: pi == worst,
                })
            })
            .collect(),
    };

    let mut umax = 0.0f64;
    let mut umax_node = 0usize;
    for n in 0..n_nodes {
        let m = (u[3 * n].powi(2) + u[3 * n + 1].powi(2) + u[3 * n + 2].powi(2)).sqrt();
        if m > umax {
            umax = m;
            umax_node = n;
        }
    }
    let umax_at = grid.node_pos(node_grid[umax_node]).to_array();

    let (yield_pa, sf) = (hs.yield_pa, hs.sf);
    if vmax > 1.5 * p99 && p99 > 0.0 {
        warnings.push(format!(
            "surface peak {} MPa is {:.1}x p99: likely a stress singularity (sharp re-entrant corner, clamp edge, load edge) or voxel stair-step; judge by p99 or add a fillet",
            fmt_g(vmax / 1e6),
            vmax / p99
        ));
    }
    if vmax > yield_pa && sf >= 1.0 {
        warnings.push("local peak exceeds yield (p99 does not): check that spot".into());
    }
    if sf < 1.0 {
        warnings.push(format!("p99 von Mises exceeds yield (SF={:.2}): part yields", sf));
    }
    let max_dim = size.x.max(size.y).max(size.z);
    if umax > 0.01 * max_dim * s {
        warnings.push(
            "displacement > 1% of the largest dimension: rotations matter, linear result is approximate"
                .into(),
        );
    }

    let report = FemReport {
        case: case_name.clone(),
        part: None,
        material: part_mats[worst].id.clone(),
        e_gpa: part_mats[worst].e_gpa,
        poisson: part_mats[worst].poisson,
        yield_mpa: part_mats[worst].yield_mpa,
        unit: unit.symbol().to_string(),
        elem: "voxel".into(),
        h,
        cells: n_cells,
        nodes: n_nodes,
        dofs: n_dofs,
        voxel_volume_ratio: vox_ratio,
        mass_kg: match assy {
            Some(a) => a.meshes.iter().zip(&part_mats).map(|(m, pm)| m.signed_volume().abs() * s * s * s * pm.density).sum(),
            None => mesh_vol * s * s * s * mat.density,
        },
        fix: {
            let mut parts: Vec<String> = Vec::new();
            if !opts.fix.trim().is_empty() {
                parts.push(opts.fix.clone());
            }
            parts.extend(opts.fix_axes.iter().map(AxisFix::label));
            parts.join(" + ")
        },
        fix_faces: fix_bs.mesh_faces + axis_faces.len(),
        fixed_nodes: n_fixed,
        loaded_nodes: n_loaded,
        loads: asm.summaries.clone(),
        force_n: asm.force_n,
        moment_nm: asm.moment_nm,
        reaction_n: reaction,
        equilibrium_error: eq_err,
        umax_mm: umax * 1e3,
        umax_at,
        vm_p50_mpa: p50 / 1e6,
        vm_p99_mpa: p99_cell / 1e6,
        vm_max_mpa: vmax_cell / 1e6,
        vm_max_at,
        vm_surf_p99_mpa: p99_surf / 1e6,
        vm_surf_max_mpa: vmax / 1e6,
        vm_surf_max_at,
        vm_headline_mpa: p99 / 1e6,
        parts: part_reports,
        safety_factor: sf,
        iterations: cg.iterations,
        precond: precond_label,
        rel_residual: cg.rel_residual,
        converged: cg.converged,
        solve_ms: now_ms() - t_case,
        warnings,
        convergence: None,
        design: None,
    };
    outs.push((u, stress, vm, stress_surf, vm_surf, report));
    }

    let last = outs.len().saturating_sub(1);
    let mut tail = Some((grid, cell_elem, elem_cell, node_map, node_grid));
    let mut sols = Vec::with_capacity(outs.len());
    for (i, (disp, stress, vm, stress_surf, vm_surf, report)) in outs.into_iter().enumerate() {
        let (grid, cell_elem, elem_cell, node_map, node_grid) =
            if i == last { tail.take() } else { tail.clone() }.expect("grid data is kept until the last case");
        sols.push(FemSolution { grid, unit, cell_elem, elem_cell, node_map, node_grid, disp, stress, vm, stress_surf, vm_surf, tet: None, report });
    }
    Ok((sols, modal_sol))
}

impl ModalSolution {
    /// Mode `k` (0-based, as listed in `report.modes`) as a displacement field wrapped in a [`FemSolution`]:
    /// `vm_surf` holds the displacement magnitude per element so the heatmap colours it blue → red; the
    /// stresses are zero. Used by [`render_mode_png`].
    pub fn mode_solution(&self, k: usize) -> Result<FemSolution> {
        let phi = self.shapes.get(k).ok_or_else(|| {
            FemError::Input(format!("mode {} requested but only {} modes were computed", k + 1, self.shapes.len()))
        })?;
        let mag = |n: u32| {
            let b = 3 * n as usize;
            (phi[b] * phi[b] + phi[b + 1] * phi[b + 1] + phi[b + 2] * phi[b + 2]).sqrt()
        };
        let vm_surf: Vec<f64> = self.elems.iter().map(|el| el.iter().map(|&n| mag(n)).sum::<f64>() / 8.0).collect();
        let umax = (0..self.node_grid.len()).map(|n| mag(n as u32)).fold(0.0, f64::max);
        let ne = self.elems.len();
        let mut report = FemReport::blank();
        report.umax_mm = umax * 1e3;
        report.vm_headline_mpa = umax * 1e-6;
        report.vm_surf_max_mpa = umax * 1e-6;
        Ok(FemSolution {
            grid: self.grid.clone(),
            unit: self.unit,
            cell_elem: self.cell_elem.clone(),
            elem_cell: self.elem_cell.clone(),
            node_map: self.node_map.clone(),
            node_grid: self.node_grid.clone(),
            disp: phi.clone(),
            stress: vec![[0.0; 6]; ne],
            vm: vec![0.0; ne],
            stress_surf: vec![[0.0; 6]; ne],
            vm_surf,
            tet: None,
            report,
        })
    }
}

/// Render mode `k` (0-based) of a modal result as a PNG: the surface displaced by the mode shape, scaled so that
/// the largest displacement is about 5 % of the bounding-box diagonal, coloured by displacement magnitude
/// (blue = none, red = largest). Returns the PNG and the magnification factor.
pub fn render_mode_png(mesh: &PolyMesh, ms: &ModalSolution, k: usize, size: usize, view: &str) -> Result<(Vec<u8>, f64)> {
    let sol = ms.mode_solution(k)?;
    render_deformed_png(mesh, &sol, size, view, None)
}

impl FemReport {
    /// All-zero report (used for pseudo solutions that only carry a displacement field).
    fn blank() -> FemReport {
        FemReport {
            case: String::new(),
            part: None,
            material: String::new(),
            e_gpa: 0.0,
            poisson: 0.0,
            yield_mpa: 0.0,
            unit: String::new(),
            elem: "voxel".into(),
            h: 0.0,
            cells: 0,
            nodes: 0,
            dofs: 0,
            voxel_volume_ratio: 1.0,
            mass_kg: 0.0,
            fix: String::new(),
            fix_faces: 0,
            fixed_nodes: 0,
            loaded_nodes: 0,
            loads: Vec::new(),
            force_n: [0.0; 3],
            moment_nm: [0.0; 3],
            reaction_n: [0.0; 3],
            equilibrium_error: 0.0,
            umax_mm: 0.0,
            umax_at: [0.0; 3],
            vm_p50_mpa: 0.0,
            vm_p99_mpa: 0.0,
            vm_max_mpa: 0.0,
            vm_max_at: [0.0; 3],
            vm_surf_p99_mpa: 0.0,
            vm_surf_max_mpa: 0.0,
            vm_surf_max_at: [0.0; 3],
            vm_headline_mpa: 0.0,
            parts: Vec::new(),
            safety_factor: f64::INFINITY,
            iterations: 0,
            precond: String::new(),
            rel_residual: 0.0,
            converged: true,
            solve_ms: 0.0,
            warnings: Vec::new(),
            convergence: None,
            design: None,
        }
    }
}

/// Upper limit of `FemOptions.modes`.
pub const MAX_MODES: usize = 40;
/// Relative residual target of the eigensolver.
const MODAL_TOL: f64 = 1e-5;

/// Result of [`analyze_full`]: static load cases (empty for a modal-only run) and the modal result.
pub struct Analysis {
    pub cases: Vec<FemSolution>,
    pub modal: Option<ModalSolution>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ModalReport {
    pub part: Option<String>,
    pub material: String,
    pub e_gpa: f64,
    pub poisson: f64,
    /// kg/m³.
    pub density: f64,
    pub unit: String,
    pub h: f64,
    pub cells: usize,
    pub nodes: usize,
    pub dofs: usize,
    pub mass_kg: f64,
    pub fix: String,
    pub fixed_nodes: usize,
    /// Rigid-body modes (if any) first, then the elastic modes in ascending frequency.
    pub modes: Vec<modal::ModeInfo>,
    pub iterations: usize,
    pub precond: String,
    pub residual: f64,
    pub converged: bool,
    pub solve_ms: f64,
    pub warnings: Vec<String>,
}

/// Vibration modes of one voxel model; shapes are `M`-normalised displacement fields in SI units.
pub struct ModalSolution {
    pub grid: VoxelGrid,
    pub unit: Unit,
    pub cell_elem: Vec<u32>,
    pub elem_cell: Vec<usize>,
    pub node_map: Vec<u32>,
    pub node_grid: Vec<usize>,
    pub elems: Vec<[u32; 8]>,
    /// One displacement vector (3 per compact node) per entry of `report.modes`.
    pub shapes: Vec<Vec<f64>>,
    pub report: ModalReport,
}

impl ModalReport {
    /// Compact text: header, one line per mode, solver line, warnings.
    pub fn summary(&self) -> String {
        let u = &self.unit;
        let mut s = format!(
            "MODAL {} (E={}GPa nu={:.2} rho={}kg/m3) h={}{u} cells={} dofs={} mass={}kg [{:.0}ms]\n  fix={} ({} nodes)\n",
            self.material,
            fmt_g(self.e_gpa),
            self.poisson,
            fmt_g(self.density),
            fmt_g(self.h),
            self.cells,
            self.dofs,
            fmt_g(self.mass_kg),
            self.solve_ms,
            self.fix,
            self.fixed_nodes
        );
        for m in &self.modes {
            if m.rigid {
                s.push_str(&format!("  mode {}: rigid-body motion (f~0)\n", m.index));
            } else {
                s.push_str(&format!(
                    "  mode {}: {} Hz | {} {} | eff mass x/y/z = {:.2}/{:.2}/{:.2}\n",
                    m.index,
                    fmt_g(m.freq_hz),
                    m.kind,
                    if m.kind.starts_with("twist") || m.kind == "axial" { String::new() } else { format!("along {}", m.dir) },
                    m.eff_mass[0],
                    m.eff_mass[1],
                    m.eff_mass[2]
                ));
            }
        }
        if let Some(m) = self.modes.iter().find(|m| !m.rigid) {
            s.push_str(&format!(
                "  lowest critical speed n=60*f1={} rpm (rotating parts: only a rough bound, the supports and gyroscopic effects matter)\n",
                fmt_g(60.0 * m.freq_hz)
            ));
        }
        s.push_str(&format!(
            "  eigensolver: {} it ({}) residual={:.1e}{}\n",
            self.iterations,
            self.precond,
            self.residual,
            if self.converged { "" } else { " NOT CONVERGED" }
        ));
        for w in &self.warnings {
            s.push_str(&format!("  warn: {w}\n"));
        }
        s.trim_end().to_string()
    }
}

/// In-plane part `P σ P` (`P = I − n nᵀ`) of a Voigt stress `(xx, yy, zz, xy, yz, zx)`.
fn project_tangential(s: &[f64; 6], n: [f64; 3]) -> [f64; 6] {
    let m = [[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]];
    let p = |i: usize, j: usize| (if i == j { 1.0 } else { 0.0 }) - n[i] * n[j];
    let mut t = [[0.0f64; 3]; 3];
    for (i, ti) in t.iter_mut().enumerate() {
        for (j, tij) in ti.iter_mut().enumerate() {
            for (a, ma) in m.iter().enumerate() {
                for (b, mab) in ma.iter().enumerate() {
                    *tij += p(i, a) * mab * p(b, j);
                }
            }
        }
    }
    [t[0][0], t[1][1], t[2][2], t[0][1], t[1][2], t[2][0]]
}

fn percentile(v: &[f64], p: f64) -> f64 {
    let mut sorted = v.to_vec();
    sorted.sort_by(f64::total_cmp);
    let idx = ((sorted.len() as f64 - 1.0) * p).round() as usize;
    sorted.get(idx).copied().unwrap_or(0.0)
}

/// Linear extrapolation of the element-centre stress to the exposed surface.
///
/// For every exposed face of an element the stress tensor (per Voigt component) is extrapolated
/// along the inward direction from the cell centre `σ_c` and the next cell inward `σ_n`:
/// `σ_surf = σ_c + t (σ_c − σ_n)`, where `t` is the distance from the cell centre to the TRUE surface along
/// the face axis in cells (0.5 for a voxel face lying on the surface; the offset to the nearest CAD triangle
/// corrects it for cut cells and staircase steps, clamped to −0.25…1). With an empty neighbour (thin wall) the
/// cell value is used. An element with several
/// exposed faces takes the face with the largest von Mises stress — the conservative choice, since a
/// strength check cares about the worst surface point and a corner cell touches several surfaces.
/// Interior elements keep their cell value. The cell-centre fields are left unchanged.
pub fn recover_surface(
    grid: &VoxelGrid,
    cell_elem: &[u32],
    elem_cell: &[usize],
    stress: &[[f64; 6]],
    vm: &[f64],
    free_normals: &std::collections::HashMap<usize, (Vec3, f64)>,
) -> (Vec<[f64; 6]>, Vec<f64>) {
    let mut out = stress.to_vec();
    let mut out_vm = vm.to_vec();
    for (e, &c) in elem_cell.iter().enumerate() {
        let (i, j, k) = grid.cell_ijk(c);
        let (i, j, k) = (i as isize, j as isize, k as isize);
        let mut best: Option<(f64, [f64; 6])> = None;
        for (d, dv) in DIRS.iter().enumerate() {
            if grid.is_solid_signed(i + dv[0], j + dv[1], k + dv[2]) {
                continue;
            }
            let (oi, oj, ok) = (i - dv[0], j - dv[1], k - dv[2]);
            let mut sv = stress[e];
            let geo = free_normals.get(&(c * 6 + d));
            if grid.is_solid_signed(oi, oj, ok) {
                let o = cell_elem[grid.cell_index(oi as usize, oj as usize, ok as usize)] as usize;
                // distance (in cells) from the cell centre to the true surface along the face axis: 0.5 for a
                // voxel face on the surface; cut cells put the surface closer to / farther from the centre
                let t = match geo {
                    Some((n, off)) => {
                        let cosa = n.dot(Vec3::new(dv[0] as f64, dv[1] as f64, dv[2] as f64)).max(0.3);
                        (0.5 - off / (cosa * grid.h)).clamp(-0.25, 1.0)
                    }
                    _ => 0.5,
                };
                for (a, b) in sv.iter_mut().zip(stress[o].iter()) {
                    *a += t * (*a - b);
                }
            }
            if let Some((n, _)) = geo {
                sv = project_tangential(&sv, n.to_array());
            }
            let v = von_mises(&sv);
            if best.is_none_or(|(bv, _)| v > bv) {
                best = Some((v, sv));
            }
        }
        if let Some((v, sv)) = best {
            out[e] = sv;
            out_vm[e] = v;
        }
    }
    (out, out_vm)
}

/// The fixed node set must span a plane (≥ 3 non-collinear points).
fn fixed_set_is_stable(pts: &[Vec3], h: f64) -> bool {
    if pts.len() < 3 {
        return false;
    }
    let a = pts[0];
    let Some(b) = pts.iter().copied().max_by(|p, q| (*p - a).len_sq().total_cmp(&(*q - a).len_sq()))
    else {
        return false;
    };
    let ab = b - a;
    if ab.len() < 0.5 * h {
        return false;
    }
    let dir = ab.normalized();
    pts.iter().any(|&p| {
        let ap = p - a;
        (ap - dir * ap.dot(dir)).len() > 0.5 * h
    })
}

/// Evaluate a Sculta-Pipe script and analyse one part (`part = None` → the only/last part).
pub fn analyze_script(
    src: &str,
    part: Option<&str>,
    opts: &FemOptions,
) -> Result<(PolyMesh, FemSolution)> {
    analyze_script_with_roots(src, part, opts, &[])
}

/// Like [`analyze_script`], but script file imports must stay inside `roots` (empty = unrestricted).
pub fn analyze_script_with_roots(
    src: &str,
    part: Option<&str>,
    opts: &FemOptions,
    roots: &[std::path::PathBuf],
) -> Result<(PolyMesh, FemSolution)> {
    if !opts.cases.is_empty() {
        return Err(FemError::Input("load cases given: use analyze_script_cases_with_roots (or analyze_cases) to get one solution per case".into()));
    }
    let (mesh, mut sols) = analyze_script_cases_with_roots(src, part, opts, roots)?;
    Ok((mesh, sols.remove(0)))
}

/// Evaluate a script and analyse one part for every load case of `opts.cases` (or the single case). With
/// `opts.parts` the named parts are analysed as a bonded assembly instead (the returned mesh is then the
/// combined surface of all parts).
pub fn analyze_script_cases_with_roots(
    src: &str,
    part: Option<&str>,
    opts: &FemOptions,
    roots: &[std::path::PathBuf],
) -> Result<(PolyMesh, Vec<FemSolution>)> {
    if !opts.parts.is_empty() {
        let mut o = opts.clone();
        o.modes = 0;
        let (mesh, a) = analyze_script_full_with_roots(src, part, &o, roots)?;
        return Ok((mesh, a.cases));
    }
    let (mesh, unit, name) = script_part(src, part, roots)?;
    let mut sols = analyze_cases(&mesh, unit, opts)?;
    for sol in &mut sols {
        sol.report.part = Some(name.clone());
    }
    Ok((mesh, sols))
}

/// Evaluate a script and run [`analyze_full`] on one part (static cases and/or `opts.modes` vibration modes), or
/// [`analyze_assembly`] on the parts named in `opts.parts`.
pub fn analyze_script_full_with_roots(
    src: &str,
    part: Option<&str>,
    opts: &FemOptions,
    roots: &[std::path::PathBuf],
) -> Result<(PolyMesh, Analysis)> {
    if !opts.parts.is_empty() {
        if part.is_some() {
            return Err(FemError::Input("give either 'part' (one part) or 'parts' (an assembly), not both".into()));
        }
        let scene = eval_scene(src, roots)?;
        let mut parts = Vec::with_capacity(opts.parts.len());
        for sp in &opts.parts {
            let m = scene.get_part(&sp.name).map_err(|e| FemError::Input(e.to_string()))?;
            parts.push((sp.name.clone(), m.as_ref().clone()));
        }
        let label = opts.parts.iter().map(|p| p.name.as_str()).collect::<Vec<_>>().join("+");
        let (mesh, mut a) = analyze_assembly(&parts, scene.unit, opts)?;
        for sol in &mut a.cases {
            sol.report.part = Some(label.clone());
        }
        if let Some(m) = a.modal.as_mut() {
            m.report.part = Some(label);
        }
        return Ok((mesh, a));
    }
    let (mesh, unit, name) = script_part(src, part, roots)?;
    let mut a = analyze_full(&mesh, unit, opts)?;
    for sol in &mut a.cases {
        sol.report.part = Some(name.clone());
    }
    if let Some(m) = a.modal.as_mut() {
        m.report.part = Some(name);
    }
    Ok((mesh, a))
}

fn eval_scene(src: &str, roots: &[std::path::PathBuf]) -> Result<Scene> {
    let mut scene = Scene::new();
    scene.set_fs_import_roots(roots.to_vec());
    eval_script(&mut scene, Dialect::Pipe, src).map_err(FemError::Lang)?;
    Ok(scene)
}

/// Evaluate a script and pick the part to analyse (the only one, or `part`).
fn script_part(src: &str, part: Option<&str>, roots: &[std::path::PathBuf]) -> Result<(PolyMesh, Unit, String)> {
    let scene = eval_scene(src, roots)?;
    let names = scene.part_names();
    let name = match part {
        Some(p) => p.to_string(),
        None => match names.as_slice() {
            [] => return Err(FemError::Input("script produced no parts".into())),
            [one] => one.clone(),
            _ => {
                return Err(FemError::Input(format!(
                    "script has {} parts ({}); pass part:\"NAME\" to pick one (e.g. part:\"{}\"), or parts:[{{name,mat}}] to analyse several bonded. Prefix helper solids with _ (_tmp = ...) so they are not parts",
                    names.len(),
                    names.join(", "),
                    names.last().map(String::as_str).unwrap_or("NAME")
                )))
            }
        },
    };
    let mesh = scene
        .get_part(&name)
        .map_err(|e| FemError::Input(e.to_string()))?
        .as_ref()
        .clone();
    Ok((mesh, scene.unit, name))
}

/// Largest single-cell surface von Mises (MPa) of a solution, before the neighbour-confirmed value that the report's
/// `vm_surf_max_mpa` uses for voxel analyses. Equal to `vm_surf_max_mpa` on tet and shell results.
pub fn peak_raw_mpa(sol: &FemSolution) -> f64 {
    if sol.tet.is_some() || sol.vm_surf.is_empty() {
        return sol.report.vm_surf_max_mpa;
    }
    sol.vm_surf.iter().copied().fold(0.0f64, f64::max) / 1e6
}

/// The report as JSON with the extra key `peak_raw` (see [`peak_raw_mpa`]).
pub fn report_json(sol: &FemSolution) -> serde_json::Value {
    let mut v = serde_json::to_value(&sol.report).unwrap_or(serde_json::Value::Null);
    if let Some(o) = v.as_object_mut() {
        o.insert("peak_raw".into(), serde_json::json!(peak_raw_mpa(sol)));
    }
    v
}

/// The case with the lowest safety factor; unconverged cases rank before converged ones. `None` for an empty slice.
pub fn worst_case(sols: &[FemSolution]) -> Option<&FemSolution> {
    sols.iter().min_by(|a, b| {
        let key = |s: &FemSolution| (s.report.converged, s.report.safety_factor);
        let (ka, kb) = (key(a), key(b));
        ka.0.cmp(&kb.0).then(ka.1.total_cmp(&kb.1))
    })
}

/// Compact multi-case summary: model line once, one block per case, then `worst: <case> SF=…`.
pub fn cases_summary(sols: &[FemSolution]) -> String {
    let Some(first) = sols.first() else { return String::new() };
    if sols.len() == 1 && first.report.case.is_empty() {
        return first.report.summary();
    }
    let r0 = &first.report;
    let u = &r0.unit;
    let common: Vec<&String> =
        r0.warnings.iter().filter(|w| sols.iter().all(|s| s.report.warnings.contains(*w))).collect();
    let mut s = format!(
        "FEM {} cases {} (E={}GPa nu={:.2} Re={}MPa) h={}{u} cells={} dofs={} mass={}kg [{:.0}ms]\n  fix={} ({} faces, {} nodes)\n",
        sols.len(),
        r0.material,
        fmt_g(r0.e_gpa),
        r0.poisson,
        fmt_g(r0.yield_mpa),
        fmt_g(r0.h),
        r0.cells,
        r0.dofs,
        fmt_g(r0.mass_kg),
        sols.iter().map(|x| x.report.solve_ms).sum::<f64>(),
        r0.fix,
        r0.fix_faces,
        r0.fixed_nodes
    );
    for w in &common {
        s.push_str(&format!("  warn: {w}\n"));
    }
    for sol in sols {
        let r = &sol.report;
        let status = if !r.converged {
            "UNCONVERGED"
        } else if r.safety_factor < 1.0 {
            "YIELD"
        } else {
            "OK"
        };
        for line in r.parts_text("  ").lines() {
            s.push_str(&format!("case {} {}\n", r.case, line.trim_start()));
        }
        let loads: Vec<String> = r.loads.iter().map(|l| format!("{} F={}N", l.kind, fmt_v(l.force_n))).collect();
        s.push_str(&format!(
            "case {}: {status} SF={} | u_max={}mm | vm cell p99={} | surf p99={} max={} MPa @{}{u} | R={}N | {} | cg {} it ({}) eq_err={:.0e}\n",
            r.case,
            fmt_g(r.safety_factor),
            fmt_g(r.umax_mm),
            fmt_g(r.vm_p99_mpa),
            fmt_g(r.vm_surf_p99_mpa),
            fmt_g(r.vm_surf_max_mpa),
            fmt_v(r.vm_surf_max_at),
            fmt_v(r.reaction_n),
            loads.join("; "),
            r.iterations,
            r.precond,
            r.equilibrium_error
        ));
        for w in r.warnings.iter().filter(|w| !common.contains(w)) {
            s.push_str(&format!("  warn[{}]: {w}\n", r.case));
        }
    }
    if let Some(w) = worst_case(sols) {
        let r = &w.report;
        s.push_str(&format!("worst: {} SF={}{}", r.case, fmt_g(r.safety_factor), if r.converged { "" } else { " (unconverged)" }));
    }
    s
}

/// Element stiffness palette, per-element palette index and per-entry stress operator (see [`cut_cell_palette`]).
type CutCellPalette = (Vec<Vec<f64>>, Vec<u8>, Vec<Vec<f64>>);

/// Stiffness palette for cut cells: entry 0 is the full cell; a partly filled cell whose material is a box or a
/// union of slabs ([`voxel::cut_cell_slabs`]) gets the element integrated over that region only
/// ([`HexElement::boxes`]), stored divided by its fill so that the per-element scale stays `E · h · fill`. Other cut
/// cells keep the scaled full cell. Returns the palette, each element's entry and each entry's stress operator
/// (empty for the full cell). `SCULTA_SLAB=off` restores the scaled full cell for every cut cell (comparison only).
fn cut_cell_palette(
    k_full: &[f64],
    nu: f64,
    elem_cell: &[usize],
    cell_shape: &[Option<voxel::CellShape>],
) -> std::result::Result<CutCellPalette, String> {
    let mut kes: Vec<Vec<f64>> = vec![k_full.to_vec()];
    let mut sops: Vec<Vec<f64>> = vec![Vec::new()];
    let mut set = vec![0u8; elem_cell.len()];
    if cell_shape.is_empty() {
        return Ok((kes, set, sops));
    }
    let mut index: std::collections::HashMap<Vec<[i32; 6]>, u8> = std::collections::HashMap::new();
    for (e, &c) in elem_cell.iter().enumerate() {
        let Some((boxes, fill)) = &cell_shape[c] else { continue };
        let key: Vec<[i32; 6]> = boxes
            .iter()
            .map(|(lo, hi)| {
                let r = |v: f64| (v * 128.0).round() as i32;
                [r(lo[0]), r(lo[1]), r(lo[2]), r(hi[0]), r(hi[1]), r(hi[2])]
            })
            .collect();
        let id = match index.get(&key) {
            Some(&id) => id,
            None => {
                if kes.len() >= 255 {
                    continue;
                }
                let el = HexElement::boxes(nu, boxes)?;
                let f = *fill as f64;
                kes.push(el.k.iter().map(|v| v / f).collect());
                sops.push(el.s_center);
                let id = (kes.len() - 1) as u8;
                index.insert(key, id);
                id
            }
        };
        set[e] = id;
    }
    Ok((kes, set, sops))
}
