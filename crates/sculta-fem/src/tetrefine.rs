//! Local refinement of an isosurface-stuffed tet mesh by conforming longest-edge (Rivara) bisection.
//!
//! The stuffed BCC lattice of [`crate::tetmesh`] is uniform. Labelle-Shewchuk's quality proof covers uniform
//! and graded *lattices*; instead of regenerating an octree-graded lattice we refine the finished mesh: a
//! marked tet is split at its longest edge, and every tet around that edge is split with it. If the edge is not
//! the longest one of some neighbour, that neighbour is refined first (terminal-edge propagation, with ties
//! broken by node ids so the order is strict). The result is always conforming, no hanging nodes. Rivara
//! bisection has no worst-case dihedral-angle bound in 3D, so the caller reports the measured minimum
//! (`TetMesh::quality`). New nodes on boundary edges are projected back onto the CAD surface unless that would
//! invert a sub-tet.

use crate::tetmesh::{TetMesh, TriGrid, TET_EDGES};
use sculta_core::math::Vec3;
use std::collections::{HashMap, HashSet};

type Edge = (u32, u32);

fn ekey(a: u32, b: u32) -> Edge {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

fn skey(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

fn vol6(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> f64 {
    (b - a).cross(c - a).dot(d - a)
}

struct Refiner<'g> {
    nodes: Vec<Vec3>,
    tets: Vec<[u32; 4]>,
    alive: Vec<bool>,
    edge_tets: HashMap<Edge, Vec<u32>>,
    bfaces: HashSet<[u32; 3]>,
    grid: &'g TriGrid,
    projected: usize,
    kept_straight: usize,
}

impl Refiner<'_> {
    fn add_tet(&mut self, t: [u32; 4]) -> u32 {
        let id = self.tets.len() as u32;
        self.tets.push(t);
        self.alive.push(true);
        for e in TET_EDGES {
            self.edge_tets.entry(ekey(t[e[0]], t[e[1]])).or_default().push(id);
        }
        id
    }

    fn kill(&mut self, id: u32) {
        self.alive[id as usize] = false;
        let t = self.tets[id as usize];
        for e in TET_EDGES {
            if let Some(v) = self.edge_tets.get_mut(&ekey(t[e[0]], t[e[1]])) {
                v.retain(|&x| x != id);
            }
        }
    }

    /// Longest edge of a tet under the strict order (squared length, then node ids).
    fn longest(&self, id: u32) -> Edge {
        let t = self.tets[id as usize];
        let mut best: Option<(f64, Edge)> = None;
        for e in TET_EDGES {
            let k = ekey(t[e[0]], t[e[1]]);
            let l2 = (self.nodes[k.0 as usize] - self.nodes[k.1 as usize]).len_sq();
            if best.is_none_or(|(bl, bk)| l2.total_cmp(&bl).then(k.cmp(&bk)).is_gt()) {
                best = Some((l2, k));
            }
        }
        best.map_or((0, 0), |b| b.1)
    }

    /// Boundary triangles that contain edge `e`, found through the tets around it.
    fn boundary_faces_of(&self, e: Edge) -> Vec<[u32; 3]> {
        let mut out: Vec<[u32; 3]> = Vec::new();
        if let Some(ts) = self.edge_tets.get(&e) {
            for &u in ts {
                for &c in &self.tets[u as usize] {
                    if c != e.0 && c != e.1 {
                        let k = skey([e.0, e.1, c]);
                        if self.bfaces.contains(&k) && !out.contains(&k) {
                            out.push(k);
                        }
                    }
                }
            }
        }
        out
    }

    fn split_edge(&mut self, e: Edge) {
        let (a, b) = e;
        let around: Vec<u32> = self.edge_tets.get(&e).cloned().unwrap_or_default();
        let (pa, pb) = (self.nodes[a as usize], self.nodes[b as usize]);
        let mid = (pa + pb) * 0.5;
        let hit = self.boundary_faces_of(e);
        let try_pos = |pos: Vec3, s: &Self| -> bool {
            // Both children of every tet around the edge must keep a healthy positive volume.
            around.iter().all(|&u| {
                let t = s.tets[u as usize];
                let p: [Vec3; 4] = t.map(|v| s.nodes[v as usize]);
                let v0 = vol6(p[0], p[1], p[2], p[3]);
                let (ia, ib) = (t.iter().position(|&v| v == a), t.iter().position(|&v| v == b));
                let (Some(ia), Some(ib)) = (ia, ib) else { return false };
                let mut q1 = p;
                q1[ib] = pos;
                let mut q2 = p;
                q2[ia] = pos;
                let min = 0.05 * 0.5 * v0.abs();
                (vol6(q1[0], q1[1], q1[2], q1[3]) * v0.signum()) > min && (vol6(q2[0], q2[1], q2[2], q2[3]) * v0.signum()) > min
            })
        };
        let mut pos = mid;
        if !hit.is_empty() {
            let len = (pb - pa).len();
            match self.grid.closest(mid, 0.5 * len, None) {
                Some((q, _, _, _)) if try_pos(q, self) => {
                    pos = q;
                    self.projected += 1;
                }
                _ => self.kept_straight += 1,
            }
        }
        let m = self.nodes.len() as u32;
        self.nodes.push(pos);
        for u in around {
            let t = self.tets[u as usize];
            self.kill(u);
            let (Some(ia), Some(ib)) = (t.iter().position(|&v| v == a), t.iter().position(|&v| v == b)) else { continue };
            let mut t1 = t;
            t1[ib] = m;
            let mut t2 = t;
            t2[ia] = m;
            self.add_tet(t1);
            self.add_tet(t2);
        }
        // Boundary triangles containing the edge are split with it.
        for f in hit {
            self.bfaces.remove(&f);
            if let Some(&c) = f.iter().find(|&&v| v != a && v != b) {
                self.bfaces.insert(skey([a, m, c]));
                self.bfaces.insert(skey([m, b, c]));
            }
        }
    }

    /// Refine tet `id` (and whatever must be refined first) by terminal-edge bisection.
    fn refine_tet(&mut self, id: u32) {
        let mut stack = vec![id];
        while let Some(&t) = stack.last() {
            if !self.alive[t as usize] {
                stack.pop();
                continue;
            }
            let e = self.longest(t);
            let blocker = self.edge_tets.get(&e).and_then(|ts| ts.iter().copied().find(|&u| self.alive[u as usize] && self.longest(u) != e));
            match blocker {
                Some(u) => stack.push(u),
                None => self.split_edge(e),
            }
        }
    }
}

/// Outcome of one refinement pass.
pub struct RefineStats {
    pub tets_before: usize,
    pub tets_after: usize,
    pub projected: usize,
    pub kept_straight: usize,
}

/// Bisect the `marked` tets (indexed like `tm.tets`) and everything needed for conformity. The returned mesh has
/// no TET10 nodes yet (call `upgrade_tet10`). `grid` is the CAD surface used to project new boundary nodes.
pub fn refine(tm: &TetMesh, marked: &[bool], grid: &TriGrid) -> Result<(TetMesh, RefineStats), String> {
    let mut r = Refiner {
        nodes: tm.nodes[..tm.n_corner].to_vec(),
        tets: Vec::with_capacity(tm.tets.len() * 2),
        alive: Vec::with_capacity(tm.tets.len() * 2),
        edge_tets: HashMap::with_capacity(tm.tets.len() * 4),
        bfaces: tm.bfaces.iter().map(|&f| skey(f)).collect(),
        grid,
        projected: 0,
        kept_straight: 0,
    };
    for &t in &tm.tets {
        r.add_tet(t);
    }
    let n0 = tm.tets.len();
    for id in 0..n0 {
        if marked.get(id).copied().unwrap_or(false) && r.alive[id] {
            r.refine_tet(id as u32);
        }
    }
    let tets: Vec<[u32; 4]> = (0..r.tets.len()).filter(|&i| r.alive[i]).map(|i| r.tets[i]).collect();
    let (projected, kept_straight) = (r.projected, r.kept_straight);
    let mut out = TetMesh {
        n_corner: r.nodes.len(),
        nodes: r.nodes,
        tets,
        h: tm.h,
        bfaces: Vec::new(),
        bface_tet: Vec::new(),
        tet10: Vec::new(),
        reverted_mid: 0,
        stats: tm.stats.clone(),
    };
    out.finish()?;
    let stats = RefineStats { tets_before: n0, tets_after: out.tets.len(), projected, kept_straight };
    Ok((out, stats))
}
