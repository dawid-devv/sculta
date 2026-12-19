//! Legacy ASCII VTK (`.vtk`, DATASET UNSTRUCTURED_GRID) export of a solved model: mesh, displacement and von Mises.
//!
//! Voxel models become `VTK_HEXAHEDRON` cells on the used grid nodes; tet10 models become `VTK_QUADRATIC_TETRA`
//! cells (edge order of both element families already matches VTK). Points are in model units, displacement in
//! mm, stresses in MPa. Open the file in ParaView or VisIt.

use crate::FemSolution;
use std::fmt::Write;

const VTK_HEXAHEDRON: u8 = 12;
const VTK_QUADRATIC_TETRA: u8 = 24;

/// Points, cell connectivity, VTK cell type and optional per-node von Mises (Pa) of a solution.
type Geometry<'a> = (Vec<[f64; 3]>, Vec<Vec<usize>>, u8, Option<&'a [f64]>);

/// Render the solution as a legacy ASCII VTK document.
pub fn vtk_string(sol: &FemSolution) -> String {
    let mut s = String::new();
    let unit = &sol.report.unit;
    let _ = writeln!(s, "# vtk DataFile Version 3.0");
    let _ = writeln!(s, "sculta-fem {} {} (points in {unit}, displacement mm, stress MPa)", sol.report.elem, sol.report.case);
    let _ = writeln!(s, "ASCII\nDATASET UNSTRUCTURED_GRID");

    let (points, conn, cell_type, per_node_vm): Geometry = if let Some(t) = &sol.tet {
        let m = &t.mesh;
        let pts = m.nodes.iter().map(|p| p.to_array()).collect();
        let conn = m.tet10.iter().map(|e| e.iter().map(|&n| n as usize).collect()).collect();
        (pts, conn, VTK_QUADRATIC_TETRA, Some(t.node_vm.as_slice()))
    } else {
        let pts = sol.node_grid.iter().map(|&g| sol.grid.node_pos(g).to_array()).collect();
        let conn = sol
            .elem_cell
            .iter()
            .map(|&c| {
                let (i, j, k) = sol.grid.cell_ijk(c);
                sol.grid.cell_nodes(i, j, k).iter().map(|&g| sol.node_map[g] as usize).collect()
            })
            .collect();
        (pts, conn, VTK_HEXAHEDRON, None)
    };

    let _ = writeln!(s, "POINTS {} double", points.len());
    for p in &points {
        let _ = writeln!(s, "{:e} {:e} {:e}", p[0], p[1], p[2]);
    }
    let width = conn.first().map_or(0, Vec::len);
    let _ = writeln!(s, "CELLS {} {}", conn.len(), conn.len() * (width + 1));
    for c in &conn {
        let _ = write!(s, "{width}");
        for n in c {
            let _ = write!(s, " {n}");
        }
        s.push('\n');
    }
    let _ = writeln!(s, "CELL_TYPES {}", conn.len());
    for _ in &conn {
        let _ = writeln!(s, "{cell_type}");
    }

    let _ = writeln!(s, "POINT_DATA {}", points.len());
    let _ = writeln!(s, "VECTORS displacement_mm double");
    for n in 0..points.len() {
        let d = &sol.disp[3 * n..3 * n + 3];
        let _ = writeln!(s, "{:e} {:e} {:e}", d[0] * 1e3, d[1] * 1e3, d[2] * 1e3);
    }
    if let Some(vm) = per_node_vm {
        let _ = writeln!(s, "SCALARS von_mises_mpa double 1\nLOOKUP_TABLE default");
        for v in vm {
            let _ = writeln!(s, "{:e}", v * 1e-6);
        }
    }
    let _ = writeln!(s, "CELL_DATA {}", conn.len());
    let _ = writeln!(s, "SCALARS von_mises_cell_mpa double 1\nLOOKUP_TABLE default");
    for v in &sol.vm {
        let _ = writeln!(s, "{:e}", v * 1e-6);
    }
    let _ = writeln!(s, "SCALARS von_mises_surface_mpa double 1\nLOOKUP_TABLE default");
    for v in &sol.vm_surf {
        let _ = writeln!(s, "{:e}", v * 1e-6);
    }
    s
}

/// Write [`vtk_string`] to `path`.
pub fn write_vtk(sol: &FemSolution, path: &str) -> std::io::Result<()> {
    std::fs::write(path, vtk_string(sol))
}
