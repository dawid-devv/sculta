//! 8-node hexahedron with Wilson incompatible modes, statically condensed to 24×24.
//!
//! Plain trilinear hexahedra shear-lock in bending (a cantilever with a few elements through
//! the thickness comes out several times too stiff). The three bubble modes `1 − ξ²`, `1 − η²`,
//! `1 − ζ²` per displacement component fix that. On the perfect cubes of a voxel grid the
//! element passes the patch test, and because every element is identical the condensed
//! stiffness is computed once for `E = 1`, `h = 1` and scaled by `E · h`.

/// Natural coordinates of the 8 corner nodes in standard order (matches
/// [`crate::voxel::VoxelGrid::cell_nodes`]).
pub const NODES: [[f64; 3]; 8] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
];

/// Isotropic elasticity matrix (Voigt: xx, yy, zz, xy, yz, zx with engineering shear) for `E = 1`.
pub fn d_matrix(nu: f64) -> [[f64; 6]; 6] {
    let lam = nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = 1.0 / (2.0 * (1.0 + nu));
    let mut d = [[0.0; 6]; 6];
    for (i, row) in d.iter_mut().enumerate().take(3) {
        for (j, v) in row.iter_mut().enumerate().take(3) {
            *v = if i == j { lam + 2.0 * mu } else { lam };
        }
    }
    d[3][3] = mu;
    d[4][4] = mu;
    d[5][5] = mu;
    d
}

/// Strain-displacement block (6×3) for one scalar field with spatial gradient `g`.
#[inline]
fn b_block(g: [f64; 3]) -> [[f64; 3]; 6] {
    let [a, b, c] = g;
    [
        [a, 0.0, 0.0],
        [0.0, b, 0.0],
        [0.0, 0.0, c],
        [b, a, 0.0],
        [0.0, c, b],
        [c, 0.0, a],
    ]
}

/// Precomputed element data for a unit cube (`h = 1`) and `E = 1`.
#[derive(Debug, Clone)]
pub struct HexElement {
    /// Condensed stiffness, row-major 24×24 (DOF order: node0 x,y,z, node1 x,y,z, …).
    pub k: Vec<f64>,
    /// Stress at the element centre per unit displacement, row-major 6×24 (`σ = E/h · S·u`).
    pub s_center: Vec<f64>,
}

impl HexElement {
    pub fn new(nu: f64) -> Result<Self, String> {
        if !(nu > -1.0 && nu < 0.5) {
            return Err(format!("Poisson ratio must be in (-1, 0.5) (got {nu})"));
        }
        let d = d_matrix(nu);
        let g = 1.0 / 3f64.sqrt();
        let mut kuu = vec![0.0; 24 * 24];
        let mut kua = vec![0.0; 24 * 9];
        let mut kaa = vec![0.0; 9 * 9];
        // h = 1 → ∂/∂x = 2 ∂/∂ξ, det J = 1/8, Gauss weights 1.
        let w = 0.125;
        for &xi in &[-g, g] {
            for &eta in &[-g, g] {
                for &zeta in &[-g, g] {
                    let mut bu = [[0.0f64; 24]; 6];
                    for (n, p) in NODES.iter().enumerate() {
                        let dxi = 0.125 * p[0] * (1.0 + eta * p[1]) * (1.0 + zeta * p[2]);
                        let deta = 0.125 * p[1] * (1.0 + xi * p[0]) * (1.0 + zeta * p[2]);
                        let dzeta = 0.125 * p[2] * (1.0 + xi * p[0]) * (1.0 + eta * p[1]);
                        let blk = b_block([2.0 * dxi, 2.0 * deta, 2.0 * dzeta]);
                        for r in 0..6 {
                            for c in 0..3 {
                                bu[r][3 * n + c] = blk[r][c];
                            }
                        }
                    }
                    let mut ba = [[0.0f64; 9]; 6];
                    let mode_grads = [
                        [2.0 * (-2.0 * xi), 0.0, 0.0],
                        [0.0, 2.0 * (-2.0 * eta), 0.0],
                        [0.0, 0.0, 2.0 * (-2.0 * zeta)],
                    ];
                    for (m, mg) in mode_grads.iter().enumerate() {
                        let blk = b_block(*mg);
                        for r in 0..6 {
                            for c in 0..3 {
                                ba[r][3 * m + c] = blk[r][c];
                            }
                        }
                    }
                    // D·B products.
                    let mut dbu = [[0.0f64; 24]; 6];
                    let mut dba = [[0.0f64; 9]; 6];
                    for r in 0..6 {
                        for s in 0..6 {
                            let drs = d[r][s];
                            if drs == 0.0 {
                                continue;
                            }
                            for c in 0..24 {
                                dbu[r][c] += drs * bu[s][c];
                            }
                            for c in 0..9 {
                                dba[r][c] += drs * ba[s][c];
                            }
                        }
                    }
                    for i in 0..24 {
                        for r in 0..6 {
                            let bri = bu[r][i];
                            if bri == 0.0 {
                                continue;
                            }
                            for j in 0..24 {
                                kuu[i * 24 + j] += w * bri * dbu[r][j];
                            }
                            for j in 0..9 {
                                kua[i * 9 + j] += w * bri * dba[r][j];
                            }
                        }
                    }
                    for i in 0..9 {
                        for r in 0..6 {
                            let bri = ba[r][i];
                            if bri == 0.0 {
                                continue;
                            }
                            for j in 0..9 {
                                kaa[i * 9 + j] += w * bri * dba[r][j];
                            }
                        }
                    }
                }
            }
        }

        // Static condensation: K = Kuu − Kua · Kaa⁻¹ · Kauᵀ.
        // Solve Kaa · X = Kuaᵀ (9×24) by Gaussian elimination with partial pivoting.
        let mut a = kaa.clone();
        let mut x = vec![0.0; 9 * 24];
        for i in 0..9 {
            for j in 0..24 {
                x[i * 24 + j] = kua[j * 9 + i];
            }
        }
        for col in 0..9 {
            let mut piv = col;
            for r in col + 1..9 {
                if a[r * 9 + col].abs() > a[piv * 9 + col].abs() {
                    piv = r;
                }
            }
            if a[piv * 9 + col].abs() < 1e-14 {
                return Err("singular incompatible-mode block".into());
            }
            if piv != col {
                for c in 0..9 {
                    a.swap(col * 9 + c, piv * 9 + c);
                }
                for c in 0..24 {
                    x.swap(col * 24 + c, piv * 24 + c);
                }
            }
            let inv = 1.0 / a[col * 9 + col];
            for r in 0..9 {
                if r == col {
                    continue;
                }
                let f = a[r * 9 + col] * inv;
                if f == 0.0 {
                    continue;
                }
                for c in col..9 {
                    a[r * 9 + c] -= f * a[col * 9 + c];
                }
                for c in 0..24 {
                    x[r * 24 + c] -= f * x[col * 24 + c];
                }
            }
        }
        for r in 0..9 {
            let inv = 1.0 / a[r * 9 + r];
            for c in 0..24 {
                x[r * 24 + c] *= inv;
            }
        }
        let mut k = kuu;
        for i in 0..24 {
            for j in 0..24 {
                let mut s = 0.0;
                for m in 0..9 {
                    s += kua[i * 9 + m] * x[m * 24 + j];
                }
                k[i * 24 + j] -= s;
            }
        }
        // Symmetrize away round-off.
        for i in 0..24 {
            for j in i + 1..24 {
                let avg = 0.5 * (k[i * 24 + j] + k[j * 24 + i]);
                k[i * 24 + j] = avg;
                k[j * 24 + i] = avg;
            }
        }

        // Centre stress operator: bubble gradients vanish at ξ = η = ζ = 0.
        let mut b0 = [[0.0f64; 24]; 6];
        for (n, p) in NODES.iter().enumerate() {
            let blk = b_block([0.25 * p[0], 0.25 * p[1], 0.25 * p[2]]);
            for r in 0..6 {
                for c in 0..3 {
                    b0[r][3 * n + c] = blk[r][c];
                }
            }
        }
        let mut s_center = vec![0.0; 6 * 24];
        for r in 0..6 {
            for s in 0..6 {
                for c in 0..24 {
                    s_center[r * 24 + c] += d[r][s] * b0[s][c];
                }
            }
        }
        Ok(Self { k, s_center })
    }
}

/// Von Mises equivalent stress from Voigt stress `[xx, yy, zz, xy, yz, zx]`.
pub fn von_mises(s: &[f64; 6]) -> f64 {
    let [xx, yy, zz, xy, yz, zx] = *s;
    (0.5 * ((xx - yy).powi(2) + (yy - zz).powi(2) + (zz - xx).powi(2))
        + 3.0 * (xy * xy + yz * yz + zx * zx))
        .max(0.0)
        .sqrt()
}
