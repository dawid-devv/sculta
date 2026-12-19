//! Legacy VTK export: the file parses and its counts are consistent (voxel hexahedra and tet10 quadratic tets).

#![expect(clippy::unwrap_used, reason = "test helpers")]

use sculta_fem::vtk::vtk_string;
use sculta_fem::{analyze_script, ElemKind, FemOptions};

fn check(text: &str, width: usize, cell_type: &str) {
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[0], "# vtk DataFile Version 3.0");
    assert_eq!(lines[2], "ASCII");
    assert_eq!(lines[3], "DATASET UNSTRUCTURED_GRID");
    let find = |p: &str| lines.iter().position(|l| l.starts_with(p)).unwrap_or_else(|| panic!("missing {p}"));
    let count = |l: &str| -> usize { l.split_whitespace().nth(1).unwrap().parse().unwrap() };
    let ip = find("POINTS ");
    let n = count(lines[ip]);
    let ic = find("CELLS ");
    let m = count(lines[ic]);
    assert_eq!(lines[ic].split_whitespace().nth(2).unwrap().parse::<usize>().unwrap(), m * (width + 1));
    for l in &lines[ip + 1..ip + 1 + n] {
        assert_eq!(l.split_whitespace().count(), 3);
        assert!(l.split_whitespace().all(|t| t.parse::<f64>().unwrap().is_finite()));
    }
    for l in &lines[ic + 1..ic + 1 + m] {
        let v: Vec<usize> = l.split_whitespace().map(|t| t.parse().unwrap()).collect();
        assert_eq!(v[0], width);
        assert_eq!(v.len(), width + 1);
        assert!(v[1..].iter().all(|&i| i < n), "connectivity out of range");
    }
    let it = find("CELL_TYPES ");
    assert_eq!(count(lines[it]), m);
    assert!(lines[it + 1..it + 1 + m].iter().all(|l| *l == cell_type));
    let ipd = find("POINT_DATA ");
    assert_eq!(count(lines[ipd]), n);
    let iv = find("VECTORS displacement_mm");
    assert!(lines[iv + 1..iv + 1 + n].iter().all(|l| l.split_whitespace().count() == 3));
    let icd = find("CELL_DATA ");
    assert_eq!(count(lines[icd]), m);
    let is = find("SCALARS von_mises_cell_mpa");
    assert!(lines[is + 2..is + 2 + m].iter().all(|l| l.parse::<f64>().unwrap() >= 0.0));
    assert_eq!(lines.len(), find("SCALARS von_mises_surface_mpa") + 2 + m);
}

fn solve(elem: ElemKind, h: f64) -> sculta_fem::FemSolution {
    let o = FemOptions { fix: "min_x".into(), load: "max_x".into(), force: [0.0, 0.0, -100.0], voxel: Some(h), elem, ..FemOptions::default() };
    analyze_script("units(\"mm\")\nbeam = box(60, 20, 10)\n", None, &o).unwrap().1
}

#[test]
fn voxel_vtk_is_consistent() {
    let sol = solve(ElemKind::Voxel, 2.5);
    let text = vtk_string(&sol);
    check(&text, 8, "12");
    assert!(text.contains(&format!("CELLS {} ", sol.report.cells)));
}

#[test]
fn tet10_vtk_is_consistent() {
    let sol = solve(ElemKind::Tet10, 4.0);
    let text = vtk_string(&sol);
    check(&text, 10, "24");
    assert!(text.contains("SCALARS von_mises_mpa"));
}
