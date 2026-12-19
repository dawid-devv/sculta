//! 3-D beam / frame analysis of a polyline: Euler-Bernoulli beam elements (6 DOF per node), straight members
//! between the points, automatic subdivision, banded Cholesky solve. Output: displacements, support reactions,
//! section forces (N, Vy, Vz, T, My, Mz) and outer-fibre stresses at probe stations and over the whole frame.
//!
//! Local axes of a member: `x` along the member, `y = normalize(Z x x)`, `z = x x y` ("up" for a horizontal member;
//! a vertical member uses `y = Y`). `rect(b, h)` has width `b` along local `y` and height `h` along local `z`;
//! "top" is the `+z` fibre. Sign convention: tension positive, `sigma = N/A + My z/Iy - Mz y/Iz`.

use crate::material::get_material;
use crate::{FemError, Result};
use sculta_core::math::Vec3;
use sculta_core::Unit;
use serde::Serialize;
use serde_json::Value;

/// Cross-section of the members.
#[derive(Debug, Clone, Copy)]
pub enum Section {
    /// Round tube, outer / inner diameter.
    Tube { da: f64, di: f64 },
    /// Solid round bar.
    Rod { d: f64 },
    /// Solid rectangle: width `b` (local y), height `h` (local z).
    Rect { b: f64, h: f64 },
    /// Rectangular tube: outer width / height and wall thickness.
    RectTube { b: f64, h: f64, t: f64, ro: f64, ri: f64 },
    /// Doubly symmetric I / H profile: overall height `h` (local z), flange width `b` (local y), web `tw`, flange `tf`.
    /// Open thin-walled: carries a warping constant `Iw` (Vlasov) for lateral-torsional buckling.
    I { h: f64, b: f64, tw: f64, tf: f64, r: f64 },
    /// Channel (U): web along local z (height `h`), flanges reaching towards +y (width `b` from the web's outer face).
    U { h: f64, b: f64, tw: f64, tf: f64 },
    /// Angle (L): long leg `b`, short leg `h` (equal angle: `b == h`), thickness `t`, root radius `r1`, toe radius `r2`.
    /// The local axes are the principal axes (`y` = major `u`, `z` = minor `v`).
    L { b: f64, h: f64, t: f64, r1: f64, r2: f64 },
}

/// Geometry of an angle section in the legs' axes and in principal axes (units of the section).
#[derive(Debug, Clone, Copy)]
pub struct AngleGeometry {
    pub a: f64,
    /// Centroid distance from the back of the short leg (along the long leg) and from the back of the long leg.
    pub c_long: f64,
    pub c_short: f64,
    /// `iy = ∫x² dA` (x along the long leg), `iz = ∫y² dA`, product `iyz` about the centroid, tabulated as I y-y, I z-z.
    pub iy: f64,
    pub iz: f64,
    pub iyz: f64,
    /// Principal moments (major `iu`, minor `iv`) and tan α of the angle between the major axis and the y-y axis (parallel to the short leg), as tabulated.
    pub iu: f64,
    pub iv: f64,
    pub tan_alpha: f64,
    /// Corner points (principal `y`, `z`) relative to the centroid.
    corners: [[f64; 2]; 6],
}

fn angle_geometry(b: f64, h: f64, t: f64, r1: f64, r2: f64) -> AngleGeometry {
    use std::f64::consts::PI;
    // (area, x, y, own I(x-axis)=∫y², own ∫x², own ∫xy) of the pieces: two legs, root fillet (+), two toe radii (-)
    let sp = |r: f64, x: f64, y: f64, sg: f64| {
        let (a, i, ixy) = ((1.0 - PI / 4.0) * r * r, 0.12627 * r.powi(4), -0.004442 * r.powi(4));
        (sg * a, x, y, sg * i, sg * i, sg * ixy)
    };
    let d1 = 0.2234 * r1;
    let d2 = 0.2234 * r2;
    let parts = [
        (b * t, b / 2.0, t / 2.0, b * t.powi(3) / 12.0, t * b.powi(3) / 12.0, 0.0),
        (t * (h - t), t / 2.0, t + (h - t) / 2.0, t * (h - t).powi(3) / 12.0, (h - t) * t.powi(3) / 12.0, 0.0),
        sp(r1, t + d1, t + d1, 1.0),
        sp(r2, b - d2, t - d2, -1.0),
        sp(r2, t - d2, h - d2, -1.0),
    ];
    let (mut a, mut sx, mut sy) = (0.0, 0.0, 0.0);
    for p in &parts {
        a += p.0;
        sx += p.0 * p.1;
        sy += p.0 * p.2;
    }
    let (cx, cy) = (sx / a, sy / a);
    let (mut ixx, mut iyy, mut ixy) = (0.0, 0.0, 0.0);
    for p in &parts {
        ixx += p.3 + p.0 * (p.2 - cy).powi(2);
        iyy += p.4 + p.0 * (p.1 - cx).powi(2);
        ixy += p.5 + p.0 * (p.1 - cx) * (p.2 - cy);
    }
    // second-moment matrix of the coordinates (x along the long leg, y along the short leg)
    let (mxx, myy, mxy) = (iyy, ixx, ixy);
    let mean = 0.5 * (mxx + myy);
    let rad = (0.25 * (mxx - myy).powi(2) + mxy * mxy).sqrt();
    let phi = 0.5 * (2.0 * mxy).atan2(mxx - myy);
    // local z = direction of the largest second moment (bending about the major axis u), y = u axis, right-handed
    let (ez, ey) = ([phi.cos(), phi.sin()], [phi.sin(), -phi.cos()]);
    let pts = [[0.0, 0.0], [b, 0.0], [b, t], [t, t], [t, h], [0.0, h]];
    let mut corners = [[0.0; 2]; 6];
    for (c, p) in corners.iter_mut().zip(pts) {
        let (dx, dy) = (p[0] - cx, p[1] - cy);
        *c = [dx * ey[0] + dy * ey[1], dx * ez[0] + dy * ez[1]];
    }
    AngleGeometry { a, c_long: cx, c_short: cy, iy: mxx, iz: myy, iyz: mxy, iu: mean + rad, iv: mean - rad, tan_alpha: (ey[0] / ey[1]).abs(), corners }
}

/// Section properties in SI (m, m², m⁴).
#[derive(Debug, Clone, Copy, Default)]
pub struct SectionProps {
    pub a: f64,
    pub iy: f64,
    pub iz: f64,
    pub j: f64,
    /// Extreme fibre distances along local z and y.
    pub cz: f64,
    pub cy: f64,
    round: bool,
    /// Warping constant `Iw` (m^6) of open thin-walled sections (0 for closed / compact ones).
    pub iw: f64,
    /// Local y coordinate of the shear centre relative to the centroid (channel); 0 for symmetric sections.
    pub ys: f64,
    /// Torsional shear stress per unit torque (1/m³) and transverse shear factor (tau = k V / A).
    tau_t: f64,
    k_shear: f64,
    /// Shear areas for transverse force along local y / z (Timoshenko).
    pub asy: f64,
    pub asz: f64,
    /// Corner points `(y, z)` of an angle section relative to its centroid, in principal axes (`npts == 0` otherwise).
    pts: [[f64; 2]; 6],
    npts: usize,
}

impl Section {
    pub fn label(&self) -> String {
        match *self {
            Section::Tube { da, di } => format!("tube da={da} di={di}"),
            Section::Rod { d } => format!("rod d={d}"),
            Section::Rect { b, h } => format!("rect b={b} (y) h={h} (z)"),
            Section::RectTube { b, h, t, .. } => format!("rect_tube b={b} h={h} t={t}"),
            Section::I { h, b, tw, tf, .. } => format!("i h={h} b={b} tw={tw} tf={tf}"),
            Section::U { h, b, tw, tf } => format!("u h={h} b={b} tw={tw} tf={tf}"),
            Section::L { b, h, t, .. } => format!("l {b}x{h}x{t}"),
        }
    }

    fn scaled(&self, s: f64) -> Section {
        match *self {
            Section::Tube { da, di } => Section::Tube { da: da * s, di: di * s },
            Section::Rod { d } => Section::Rod { d: d * s },
            Section::Rect { b, h } => Section::Rect { b: b * s, h: h * s },
            Section::RectTube { b, h, t, ro, ri } => Section::RectTube { b: b * s, h: h * s, t: t * s, ro: ro * s, ri: ri * s },
            Section::I { h, b, tw, tf, r } => Section::I { h: h * s, b: b * s, tw: tw * s, tf: tf * s, r: r * s },
            Section::U { h, b, tw, tf } => Section::U { h: h * s, b: b * s, tw: tw * s, tf: tf * s },
            Section::L { b, h, t, r1, r2 } => Section::L { b: b * s, h: h * s, t: t * s, r1: r1 * s, r2: r2 * s },
        }
    }

    /// Leg-axes and principal-axes geometry of an angle section (`None` for other sections).
    pub fn angle_geometry(&self) -> Option<AngleGeometry> {
        match *self {
            Section::L { b, h, t, r1, r2 } => Some(angle_geometry(b.max(h), b.min(h), t, r1, r2)),
            _ => None,
        }
    }

    /// Properties of the section with all dimensions in metres.
    pub fn props_si(&self, nu: f64) -> Result<SectionProps> {
        let mut p = self.props_base()?;
        // Shear areas: Cowper's coefficient for round sections (thick tube formula, rod for di = 0), 5/6 for a
        // rectangle, the two webs for a rectangular tube.
        match *self {
            Section::Tube { da, di } => {
                let m2 = (di / da).powi(2);
                let k = 6.0 * (1.0 + nu) * (1.0 + m2).powi(2) / ((7.0 + 6.0 * nu) * (1.0 + m2).powi(2) + (20.0 + 12.0 * nu) * m2);
                p.asy = k * p.a;
                p.asz = k * p.a;
            }
            Section::Rod { .. } => {
                let k = 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu);
                p.asy = k * p.a;
                p.asz = k * p.a;
            }
            Section::Rect { b, h } => {
                p.asy = 5.0 / 6.0 * b * h;
                p.asz = 5.0 / 6.0 * b * h;
            }
            Section::RectTube { b, h, t, .. } => {
                p.asy = 2.0 * t * (b - t);
                p.asz = 2.0 * t * (h - t);
            }
            Section::I { h, b, tw, tf, .. } => {
                p.asy = 5.0 / 6.0 * 2.0 * b * tf;
                p.asz = tw * (h - tf);
            }
            Section::U { h, b, tw, tf } => {
                p.asy = 5.0 / 6.0 * 2.0 * (b - tw / 2.0) * tf;
                p.asz = tw * (h - tf);
            }
            Section::L { .. } => {
                // both legs are inclined to the principal axes: about half the area carries each shear direction
                p.asy = 0.5 * p.a;
                p.asz = 0.5 * p.a;
            }
        }
        Ok(p)
    }

    fn props_base(&self) -> Result<SectionProps> {
        use std::f64::consts::PI;
        let bad = |m: &str| Err(FemError::Input(format!("section: {m}")));
        Ok(match *self {
            Section::Tube { da, di } => {
                if !(da > 0.0 && di >= 0.0 && di < da) {
                    return bad("tube needs da > di >= 0");
                }
                let i = PI * (da.powi(4) - di.powi(4)) / 64.0;
                let j = 2.0 * i;
                SectionProps { a: PI * (da * da - di * di) / 4.0, iy: i, iz: i, j, cz: da / 2.0, cy: da / 2.0, round: true, tau_t: da / 2.0 / j, k_shear: 2.0, asy: 0.0, asz: 0.0, iw: 0.0, ys: 0.0, ..Default::default() }
            }
            Section::Rod { d } => {
                if d.is_nan() || d <= 0.0 {
                    return bad("rod needs d > 0");
                }
                let i = PI * d.powi(4) / 64.0;
                let j = 2.0 * i;
                SectionProps { a: PI * d * d / 4.0, iy: i, iz: i, j, cz: d / 2.0, cy: d / 2.0, round: true, tau_t: d / 2.0 / j, k_shear: 4.0 / 3.0, asy: 0.0, asz: 0.0, iw: 0.0, ys: 0.0, ..Default::default() }
            }
            Section::Rect { b, h } => {
                if !(b > 0.0 && h > 0.0) {
                    return bad("rect needs b, h > 0");
                }
                let (lo, hi) = (b.min(h), b.max(h));
                let j = hi * lo.powi(3) / 3.0 * (1.0 - 0.63 * lo / hi + 0.052 * (lo / hi).powi(5));
                SectionProps {
                    a: b * h,
                    iy: b * h.powi(3) / 12.0,
                    iz: h * b.powi(3) / 12.0,
                    j,
                    cz: h / 2.0,
                    cy: b / 2.0,
                    round: false,
                    tau_t: (3.0 + 1.8 * lo / hi) / (hi * lo * lo),
                    k_shear: 1.5,
                    asy: 0.0,
                    asz: 0.0,
                    iw: 0.0,
                    ys: 0.0,
                    ..Default::default()
                }
            }
            Section::RectTube { b, h, t, ro, ri } => {
                if !(b > 0.0 && h > 0.0 && t > 0.0 && 2.0 * t < b.min(h)) {
                    return bad("rect_tube needs b, h > 2 t > 0");
                }
                if !(ro >= 0.0 && ri >= 0.0 && ro <= b.min(h) / 2.0 && ri <= b.min(h) / 2.0 - t) {
                    return bad("rect_tube corner radii need 0 <= ri <= min(b,h)/2 - t and 0 <= ro <= min(b,h)/2");
                }
                let (bi, hi) = (b - 2.0 * t, h - 2.0 * t);
                // corner spandrels (outer contour rounded off, inner contour rounded in): area, own inertia, centroid offset
                let sp = |r: f64| ((1.0 - PI / 4.0) * r * r, 0.12627 * r.powi(4), 0.2234 * r);
                let (ao, io, dout) = sp(ro);
                let (ai, ii, din) = sp(ri);
                let corners = |ho: f64, hin: f64| 4.0 * (ai * (hin / 2.0 - din).powi(2) + ii) - 4.0 * (ao * (ho / 2.0 - dout).powi(2) + io);
                let rc = 0.5 * (ro + ri);
                let am = (b - t) * (h - t) - rc * rc * (4.0 - PI);
                let pm = 2.0 * ((b - t) + (h - t)) - 2.0 * rc * (4.0 - PI);
                // Bredt closed-section term plus the open-section term t^3 pm / 3 (EN 10219 / 10210 convention)
                let j = t.powi(3) * pm / 3.0 + 2.0 * (2.0 * am * t / pm) * am;
                SectionProps {
                    a: b * h - bi * hi + 4.0 * (ai - ao),
                    iy: (b * h.powi(3) - bi * hi.powi(3)) / 12.0 + corners(h, hi),
                    iz: (h * b.powi(3) - hi * bi.powi(3)) / 12.0 + corners(b, bi),
                    j,
                    cz: h / 2.0,
                    cy: b / 2.0,
                    round: false,
                    tau_t: 1.0 / (2.0 * am * t),
                    k_shear: 2.0,
                    asy: 0.0,
                    asz: 0.0,
                    iw: 0.0,
                    ys: 0.0,
                    ..Default::default()
                }
            }
            Section::I { h, b, tw, tf, r } => {
                if !(h > 0.0 && b > 0.0 && tw > 0.0 && tf > 0.0 && 2.0 * tf < h && tw < b) {
                    return bad("i needs h > 2 tf > 0 and b > tw > 0");
                }
                if !(r >= 0.0 && r <= (b - tw) / 2.0 && r <= (h - 2.0 * tf) / 2.0) {
                    return bad("i root radius r must satisfy 0 <= r <= (b - tw)/2");
                }
                let hw = h - 2.0 * tf;
                // four root fillets (spandrels of radius r between web and flange)
                let (af, ic, d) = ((1.0 - PI / 4.0) * r * r, 0.12627 * r.powi(4), 0.2234 * r);
                let j = if r > 0.0 {
                    // rolled-section torsion constant incl. fillets (ArcelorMittal / Roark)
                    let alpha = (tw / tf) * (0.10 + 0.15 * r / tf);
                    let dd = ((tf + r).powi(2) + (r + 0.25 * tw) * tw) / (2.0 * r + tf);
                    2.0 / 3.0 * (b - 0.63 * tf) * tf.powi(3) + hw * tw.powi(3) / 3.0 + 2.0 * alpha * dd.powi(4) - 0.420 * tf.powi(4)
                } else {
                    (2.0 * b * tf.powi(3) + hw * tw.powi(3)) / 3.0
                };
                SectionProps {
                    a: 2.0 * b * tf + hw * tw + 4.0 * af,
                    iy: (b * h.powi(3) - (b - tw) * hw.powi(3)) / 12.0 + 4.0 * (ic + af * (hw / 2.0 - d).powi(2)),
                    iz: (2.0 * tf * b.powi(3) + hw * tw.powi(3)) / 12.0 + 4.0 * (ic + af * (tw / 2.0 + d).powi(2)),
                    j,
                    cz: h / 2.0,
                    cy: b / 2.0,
                    round: false,
                    iw: tf * b.powi(3) * (h - tf).powi(2) / 24.0,
                    ys: 0.0,
                    tau_t: tf.max(tw) / j,
                    k_shear: (2.0 * b * tf + hw * tw) / (tw * (h - tf)),
                    asy: 0.0,
                    asz: 0.0,
                    ..Default::default()
                }
            }
            Section::L { b, h, t, r1, r2 } => {
                if !(b > 0.0 && h > 0.0 && t > 0.0 && t < b.min(h) && r1 >= 0.0 && r2 >= 0.0 && r1 + r2 <= b.min(h) - t) {
                    return bad("l needs b, h > t > 0 and radii 0 <= r1 + r2 <= min(b,h) - t");
                }
                let g = angle_geometry(b.max(h), b.min(h), t, r1, r2);
                // thin-walled torsion constant (legs measured along their centre lines), warping neglected
                let j = (b + h - t) * t.powi(3) / 3.0;
                let (mut cy, mut cz) = (0.0f64, 0.0f64);
                for c in &g.corners {
                    cy = cy.max(c[0].abs());
                    cz = cz.max(c[1].abs());
                }
                SectionProps { a: g.a, iy: g.iu, iz: g.iv, j, cz, cy, tau_t: t / j, k_shear: 2.0, pts: g.corners, npts: 6, ..Default::default() }
            }
            Section::U { h, b, tw, tf } => {
                if !(h > 0.0 && b > 0.0 && tw > 0.0 && tf > 0.0 && 2.0 * tf < h && tw < b) {
                    return bad("u needs h > 2 tf > 0 and b > tw > 0");
                }
                // centre-line model: web height hs, flange length bf measured from the web's centre line
                let (hs, bf) = (h - tf, b - tw / 2.0);
                let a = hs * tw + 2.0 * bf * tf;
                let yc = bf * bf * tf / a;
                let j = (hs * tw.powi(3) + 2.0 * bf * tf.powi(3)) / 3.0;
                SectionProps {
                    a,
                    iy: tw * hs.powi(3) / 12.0 + 2.0 * (bf * tf.powi(3) / 12.0 + bf * tf * (hs / 2.0).powi(2)),
                    iz: hs * tw.powi(3) / 12.0 + hs * tw * yc * yc + 2.0 * (tf * bf.powi(3) / 12.0 + bf * tf * (bf / 2.0 - yc).powi(2)),
                    j,
                    cz: h / 2.0,
                    cy: (bf - yc).max(yc + tw / 2.0),
                    round: false,
                    iw: tf * hs * hs * bf.powi(3) / 12.0 * (3.0 * bf * tf + 2.0 * hs * tw) / (6.0 * bf * tf + hs * tw),
                    ys: -(yc + 3.0 * bf * bf * tf / (hs * tw + 6.0 * bf * tf)),
                    tau_t: tf.max(tw) / j,
                    k_shear: a / (hs * tw),
                    asy: 0.0,
                    asz: 0.0,
                    ..Default::default()
                }
            }
        })
    }

    /// Parse `{"type":"tube","da":30,"di":24}` etc. (dimensions in the frame's length unit).
    pub fn from_json(v: &Value) -> Result<Section> {
        Section::from_json_in(v, Unit::Millimeter)
    }

    /// Like [`Section::from_json`] but for a frame in length unit `unit`. Also accepts a standard-profile name
    /// (`"IPE200"`, `{"profile":"HEB200"}`, `{"type":"RHS100x50x5"}`, see [`crate::profiles`]); their
    /// catalogue dimensions (mm) are converted to `unit`.
    pub fn from_json_in(v: &Value, unit: Unit) -> Result<Section> {
        let name = v.as_str().or_else(|| v.get("profile").and_then(Value::as_str)).or_else(|| {
            v.get("type").and_then(Value::as_str).filter(|t| crate::profiles::looks_like_profile(t))
        });
        if let Some(n) = name {
            return crate::profiles::section(n, 0.001 / unit.meters_per_unit());
        }
        let opt = |k: &str| v.get(k).and_then(Value::as_f64).filter(|x| x.is_finite()).unwrap_or(0.0);
        let ty = v.get("type").and_then(Value::as_str).ok_or_else(|| FemError::Input("section.type missing (tube|rod|rect|rect_tube|i|u|l)".into()))?;
        let num = |k: &str| -> Result<f64> {
            v.get(k).and_then(Value::as_f64).filter(|x| x.is_finite()).ok_or_else(|| FemError::Input(format!("section.{k} (number) missing for '{ty}'")))
        };
        Ok(match ty.to_ascii_lowercase().as_str() {
            "tube" => Section::Tube { da: num("da")?, di: num("di")? },
            "rod" => Section::Rod { d: num("d")? },
            "rect" => Section::Rect { b: num("b")?, h: num("h")? },
            "rect_tube" => Section::RectTube { b: num("b")?, h: num("h")?, t: num("t")?, ro: opt("ro"), ri: opt("ri") },
            "i" | "ibeam" | "h" => Section::I { h: num("h")?, b: num("b")?, tw: num("tw")?, tf: num("tf")?, r: opt("r") },
            "u" | "channel" => Section::U { h: num("h")?, b: num("b")?, tw: num("tw")?, tf: num("tf")? },
            "l" | "angle" => Section::L { b: num("b")?, h: if v.get("h").is_some() { num("h")? } else { num("b")? }, t: num("t")?, r1: opt("r1"), r2: opt("r2") },
            o => return Err(FemError::Input(format!("unknown section type '{o}' (tube|rod|rect|rect_tube|i|u|l)"))),
        })
    }
}

impl SectionProps {
    /// `(sigma_max, sigma_min)` of the outer fibres for axial force `n` (N, tension +) and moments `my`, `mz` (N*m).
    pub fn fibre_stress(&self, n: f64, my: f64, mz: f64) -> (f64, f64) {
        let s0 = n / self.a;
        if self.npts > 0 {
            let (mut hi, mut lo) = (f64::MIN, f64::MAX);
            for p in &self.pts[..self.npts] {
                let s = s0 + my * p[1] / self.iy - mz * p[0] / self.iz;
                hi = hi.max(s);
                lo = lo.min(s);
            }
            (hi, lo)
        } else if self.round {
            let mb = my.hypot(mz) * self.cz / self.iy;
            (s0 + mb, s0 - mb)
        } else {
            let mut hi = f64::MIN;
            let mut lo = f64::MAX;
            for (sy, sz) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                let s = s0 + my * sz * self.cz / self.iy - mz * sy * self.cy / self.iz;
                hi = hi.max(s);
                lo = lo.min(s);
            }
            (hi, lo)
        }
    }

    /// Largest shear stress (Pa) from torque `t` (N*m) and shear force `v` (N).
    pub fn shear_stress(&self, t: f64, v: f64) -> f64 {
        t.abs() * self.tau_t + self.k_shear * v.abs() / self.a
    }
}

/// Internal forces at a station, local axes (N, Vy, Vz in N; T, My, Mz in N*m; tension +).
#[derive(Debug, Clone, Copy, Serialize, Default)]
pub struct SectionForces {
    pub n: f64,
    pub vy: f64,
    pub vz: f64,
    pub t: f64,
    pub my: f64,
    pub mz: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct StationReport {
    pub at: [f64; 3],
    pub forces: SectionForces,
    /// Stress (MPa) in the `+z` (top) and `-z` (bottom) local fibre at `y = 0`.
    pub sigma_top_mpa: f64,
    pub sigma_bottom_mpa: f64,
    /// Largest / smallest outer-fibre normal stress (MPa) and largest shear (MPa).
    pub sigma_max_mpa: f64,
    pub sigma_min_mpa: f64,
    pub tau_max_mpa: f64,
    pub vm_mpa: f64,
}

/// Buckling check of the most compressed member (axial force only; Euler or Johnson).
#[derive(Debug, Clone, Serialize)]
pub struct BucklingCheck {
    pub member: usize,
    pub compression_n: f64,
    pub slenderness: f64,
    pub transition_slenderness: f64,
    pub sigma_cr_mpa: f64,
    pub safety: f64,
    /// `euler` or `johnson`.
    pub method: String,
    pub ok: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct DeflectionCheck {
    pub limit_mm: f64,
    pub umax_mm: f64,
    pub ok: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct Reaction {
    pub at: [f64; 3],
    pub force_n: [f64; 3],
    pub moment_nm: [f64; 3],
}

#[derive(Debug, Clone, Serialize)]
pub struct FrameReport {
    pub material: String,
    pub e_gpa: f64,
    pub poisson: f64,
    pub yield_mpa: f64,
    pub unit: String,
    pub section: String,
    pub area_mm2: f64,
    pub iy_mm4: f64,
    pub iz_mm4: f64,
    pub j_mm4: f64,
    /// Warping constant of open sections (mm^6), 0 otherwise.
    pub iw_mm6: f64,
    pub length: f64,
    pub mass_kg: f64,
    pub nodes: usize,
    pub elements: usize,
    pub umax_mm: f64,
    pub umax_at: [f64; 3],
    pub reactions: Vec<Reaction>,
    /// Worst outer-fibre stresses over all element ends (MPa) with their locations.
    pub sigma_max_mpa: f64,
    pub sigma_max_at: [f64; 3],
    pub sigma_min_mpa: f64,
    pub sigma_min_at: [f64; 3],
    pub vm_max_mpa: f64,
    pub vm_max_at: [f64; 3],
    pub safety_factor: f64,
    pub required_sf: f64,
    /// `von_mises` or `tresca`: the equivalent stress behind `vm_max_mpa` and `safety_factor`.
    pub criterion: String,
    /// `OK`, or the failed checks (`SF`, `BUCKLING`, `DEFLECTION`).
    pub verdict: String,
    pub buckling: Option<BucklingCheck>,
    /// Linear (eigenvalue) buckling: load factors and mode shapes (`"buckling": N` in the input).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub linear_buckling: Option<crate::buckling::LinearBuckling>,
    pub deflection: Option<DeflectionCheck>,
    pub probes: Vec<StationReport>,
    /// `|sum reactions + sum loads| / sum |loads|`.
    pub equilibrium_error: f64,
    pub solve_ms: f64,
    pub warnings: Vec<String>,
}

fn fmt_g(v: f64) -> String {
    crate::fmt_g(v)
}

fn fmt_v(v: [f64; 3]) -> String {
    crate::fmt_v(v)
}

impl FrameReport {
    /// Compact multi-line summary.
    pub fn summary(&self) -> String {
        let status = if self.verdict == "OK" && self.safety_factor >= 1.0 {
            "FRAME OK".to_string()
        } else if self.verdict == "OK" {
            "FRAME YIELD".to_string()
        } else {
            format!("FRAME {}", self.verdict)
        };
        let status = if self.warnings.iter().any(|w| w.contains("goes straight into the support")) {
            format!("{status} - NOT CHECKED: a load sits on a fixed node")
        } else {
            status
        };
        let u = &self.unit;
        let mut s = format!(
            "{status} | SF={} | vm max={} MPa | u_max={}mm | {} (E={}GPa Re={}MPa) {} A={}mm2 Iy={}mm4 Iz={}mm4 | L={}{u} mass={}kg nodes={} elems={} [{:.0}ms]\n",
            fmt_g(self.safety_factor),
            fmt_g(self.vm_max_mpa),
            fmt_g(self.umax_mm),
            self.material,
            fmt_g(self.e_gpa),
            fmt_g(self.yield_mpa),
            self.section,
            fmt_g(self.area_mm2),
            fmt_g(self.iy_mm4),
            fmt_g(self.iz_mm4),
            fmt_g(self.length),
            fmt_g(self.mass_kg),
            self.nodes,
            self.elements,
            self.solve_ms
        );
        for r in &self.reactions {
            s.push_str(&format!("  support @{}{u}: R={}N M={}N*m\n", fmt_v(r.at), fmt_v(r.force_n), fmt_v(r.moment_nm)));
        }
        s.push_str(&format!(
            "  u_max={}mm @{}{u} | sigma max={} min={} MPa | vm max={} MPa @{}{u} | SF=Re/{}={} (required {}) | eq_err={:.1e}\n",
            fmt_g(self.umax_mm),
            fmt_v(self.umax_at),
            fmt_g(self.sigma_max_mpa),
            fmt_g(self.sigma_min_mpa),
            fmt_g(self.vm_max_mpa),
            fmt_v(self.vm_max_at),
            if self.criterion == "tresca" { "tresca" } else { "vm" },
            fmt_g(self.safety_factor),
            fmt_g(self.required_sf),
            self.equilibrium_error
        ));
        if let Some(b) = &self.buckling {
            s.push_str(&format!(
                "  buckling member {}: N=-{}N slenderness {} (transition {}) {} sigma_cr={}MPa S={} {}\n",
                b.member, fmt_g(b.compression_n), fmt_g(b.slenderness), fmt_g(b.transition_slenderness), b.method, fmt_g(b.sigma_cr_mpa), fmt_g(b.safety), if b.ok { "ok" } else { "FAIL" }
            ));
        }
        if let Some(lb) = &self.linear_buckling {
            let l: Vec<String> = lb.modes.iter().map(|m| fmt_g(m.load_factor)).collect();
            let ltb = if lb.modes.first().is_some_and(|m| m.twist > 0.5) { ", first mode twists the section (lateral-torsional / torsional)" } else { "" };
            s.push_str(&format!("  linear buckling: load factors lambda = [{}] (x applied loads{ltb}; first mode shape in JSON)\n", l.join(", ")));
        }
        if let Some(d) = &self.deflection {
            s.push_str(&format!("  deflection {}mm vs limit {}mm {}\n", fmt_g(d.umax_mm), fmt_g(d.limit_mm), if d.ok { "ok" } else { "FAIL" }));
        }
        s.push_str(&format!("  verdict: {}\n", self.verdict));
        for p in &self.probes {
            let f = &p.forces;
            s.push_str(&format!(
                "  probe @{}{u}: N={} Vy={} Vz={} N | T={} My={} Mz={} N*m | sigma top={} bottom={} MPa (max {} min {}) tau={} vm={}\n",
                fmt_v(p.at),
                fmt_g(f.n),
                fmt_g(f.vy),
                fmt_g(f.vz),
                fmt_g(f.t),
                fmt_g(f.my),
                fmt_g(f.mz),
                fmt_g(p.sigma_top_mpa),
                fmt_g(p.sigma_bottom_mpa),
                fmt_g(p.sigma_max_mpa),
                fmt_g(p.sigma_min_mpa),
                fmt_g(p.tau_max_mpa),
                fmt_g(p.vm_mpa)
            ));
        }
        for w in &self.warnings {
            s.push_str(&format!("  warn: {w}\n"));
        }
        s.trim_end().to_string()
    }
}

// ----------------------------------------------------------------------------------------------------------------
// Model

/// One point constraint: which of the 6 DOFs (ux uy uz rx ry rz) are fixed.
#[derive(Debug, Clone)]
pub struct FrameSupport {
    pub at: [f64; 3],
    pub fixed: [bool; 6],
}

#[derive(Debug, Clone)]
pub struct FramePointLoad {
    pub at: [f64; 3],
    /// N.
    pub force: [f64; 3],
    /// N*m.
    pub moment: [f64; 3],
    /// Height of the load point above the shear centre along the local z axis (`"top"` / `"bottom"` / number in
    /// the frame unit): a load on the top flange lowers the lateral-torsional buckling load.
    pub z_a: Option<LoadHeight>,
}

#[derive(Debug, Clone, Copy)]
pub enum LoadHeight {
    Top,
    Bottom,
    Abs(f64),
}

#[derive(Debug, Clone)]
pub struct FrameInput {
    pub unit: Unit,
    pub material: String,
    pub e_gpa: Option<f64>,
    pub poisson: Option<f64>,
    pub yield_mpa: Option<f64>,
    pub density: Option<f64>,
    pub section: Section,
    /// Polyline vertices (model units).
    pub points: Vec<[f64; 3]>,
    pub supports: Vec<FrameSupport>,
    pub loads: Vec<FramePointLoad>,
    /// Stations to report (snapped onto the polyline).
    pub probes: Vec<[f64; 3]>,
    /// Longest element (model units); default `total length / 24`.
    pub max_element: Option<f64>,
    /// Uniform line loads (N/m) on members.
    pub line_loads: Vec<LineLoad>,
    /// Add the self-weight `rho A g` of every member as a line load.
    pub self_weight: bool,
    /// Gravity (m/s2) for the self-weight.
    pub gravity: [f64; 3],
    /// Timoshenko beams (shear deformation, shear areas from the section; default) instead of Euler-Bernoulli.
    pub shear: bool,
    /// Required safety factor for yield and buckling (default 1.5).
    pub required_sf: f64,
    /// Tresca instead of von Mises as the equivalent stress.
    pub tresca: bool,
    /// Effective-length factor of the buckling check (1 = pinned-pinned, 0.5 clamped both, 2 cantilever).
    pub k_eff: f64,
    /// Deflection limit: absolute (model unit mm) or `L/x` of the longest member.
    pub max_deflection: Option<DeflectionLimit>,
    /// Number of linear-buckling modes to compute (0 = none).
    pub buckling_modes: usize,
    /// Thermal expansion coefficient override (1/K); default from the material.
    pub alpha: Option<f64>,
    /// Thermal loads per member (see [`MemberThermal`]).
    pub thermal: Vec<MemberThermal>,
}

/// Temperature change of one member (`member: None` = every member): `dt` is the mean change in K,
/// `dt_z` / `dt_y` the temperature difference between the +local-z / -z (resp. +y / -y) outer fibres, which bends the
/// member by `alpha * dt_z / h` (free curvature) when it is restrained.
#[derive(Debug, Clone, Copy, Default)]
pub struct MemberThermal {
    pub member: Option<usize>,
    pub dt: f64,
    pub dt_z: f64,
    pub dt_y: f64,
}

#[derive(Debug, Clone, Copy)]
pub enum DeflectionLimit {
    /// Millimetres.
    Abs(f64),
    /// Divisor `x` of `L/x`.
    Ratio(f64),
}

/// Uniform line load on one member (polyline segment) or on all of them.
#[derive(Debug, Clone)]
pub struct LineLoad {
    /// Segment index (0-based, between `points[i]` and `points[i+1]`); `None` = every member.
    pub member: Option<usize>,
    /// N/m.
    pub q: [f64; 3],
    /// `q` is given in the member's local axes (x along it, y, z "up") instead of global.
    pub local: bool,
}

fn vec3(v: &Value, what: &str) -> Result<[f64; 3]> {
    let a = v.as_array().filter(|a| a.len() == 3).ok_or_else(|| FemError::Input(format!("{what} must be [x, y, z]")))?;
    let mut o = [0.0; 3];
    for (i, x) in a.iter().enumerate() {
        o[i] = x.as_f64().filter(|x| x.is_finite()).ok_or_else(|| FemError::Input(format!("{what}[{i}] must be a finite number")))?;
    }
    Ok(o)
}

fn dof_names(s: &str) -> Result<[bool; 6]> {
    let mut f = [false; 6];
    let low = s.to_ascii_lowercase();
    let mut chars = low.chars();
    // "xyz" translations, "rx" "ry" "rz" rotations, e.g. "xyz,rz" or "x yz rx"
    while let Some(c) = chars.next() {
        match c {
            'x' => f[0] = true,
            'y' => f[1] = true,
            'z' => f[2] = true,
            'r' => match chars.next() {
                Some('x') => f[3] = true,
                Some('y') => f[4] = true,
                Some('z') => f[5] = true,
                _ => return Err(FemError::Input(format!("support dofs '{s}': 'r' must be followed by x, y or z"))),
            },
            ' ' | ',' | '+' => {}
            o => return Err(FemError::Input(format!("support dofs '{s}': unexpected '{o}' (use x y z rx ry rz)"))),
        }
    }
    Ok(f)
}

impl FrameInput {
    /// Parse the JSON document of `sculta-fem frame` / MCP `fem_frame`.
    ///
    /// `{ "unit":"mm", "material":"steel", "section":{"type":"tube","da":30,"di":24}, "points":[[0,0,0],[154,0,0]],
    ///    "supports":[{"at":[0,0,0],"type":"fixed"}], "loads":[{"at":[154,0,0],"force":[0,0,-100]}],
    ///    "probes":[[80,0,0]] }`
    pub fn from_json(v: &Value) -> Result<FrameInput> {
        let obj = v.as_object().ok_or_else(|| FemError::Input("frame input must be a JSON object".into()))?;
        let unit = match obj.get("unit").and_then(Value::as_str) {
            Some(u) => Unit::parse(u).map_err(FemError::Input)?,
            None => Unit::Millimeter,
        };
        let f = |k: &str| obj.get(k).and_then(Value::as_f64);
        let section = Section::from_json_in(obj.get("section").ok_or_else(|| FemError::Input("section missing".into()))?, unit)?;
        let points: Vec<[f64; 3]> = obj
            .get("points")
            .and_then(Value::as_array)
            .ok_or_else(|| FemError::Input("points missing (polyline [[x,y,z],...], at least 2)".into()))?
            .iter()
            .enumerate()
            .map(|(i, p)| vec3(p, &format!("points[{i}]")))
            .collect::<Result<_>>()?;
        if points.len() < 2 {
            return Err(FemError::Input("points needs at least 2 vertices".into()));
        }
        let mut supports = Vec::new();
        for (i, s) in obj.get("supports").and_then(Value::as_array).map(Vec::as_slice).unwrap_or(&[]).iter().enumerate() {
            let at = vec3(s.get("at").ok_or_else(|| FemError::Input(format!("supports[{i}].at missing")))?, &format!("supports[{i}].at"))?;
            let ty = s.get("type").and_then(Value::as_str).unwrap_or("fixed").to_ascii_lowercase();
            let mut fixed = match ty.as_str() {
                "fixed" | "clamped" => [true; 6],
                "pinned" | "pin" => [true, true, true, false, false, false],
                "roller" | "free" => [false; 6],
                o => return Err(FemError::Input(format!("supports[{i}].type '{o}' (fixed|pinned|roller)"))),
            };
            if let Some(d) = s.get("dofs").and_then(Value::as_str) {
                fixed = dof_names(d)?;
            }
            if !fixed.iter().any(|&b| b) {
                return Err(FemError::Input(format!("supports[{i}] fixes nothing (give type fixed|pinned or dofs like \"xyz\" / \"z\")")));
            }
            supports.push(FrameSupport { at, fixed });
        }
        let mut loads = Vec::new();
        for (i, l) in obj.get("loads").and_then(Value::as_array).map(Vec::as_slice).unwrap_or(&[]).iter().enumerate() {
            let at = vec3(l.get("at").ok_or_else(|| FemError::Input(format!("loads[{i}].at missing")))?, &format!("loads[{i}].at"))?;
            let force = l.get("force").map(|x| vec3(x, &format!("loads[{i}].force"))).transpose()?.unwrap_or([0.0; 3]);
            let moment = l.get("moment").map(|x| vec3(x, &format!("loads[{i}].moment (N*m)"))).transpose()?.unwrap_or([0.0; 3]);
            if force.iter().chain(moment.iter()).all(|x| *x == 0.0) {
                return Err(FemError::Input(format!("loads[{i}] has neither force nor moment")));
            }
            let z_a = match l.get("z_a") {
                None | Some(Value::Null) => None,
                Some(Value::String(t)) if t.eq_ignore_ascii_case("top") => Some(LoadHeight::Top),
                Some(Value::String(t)) if t.eq_ignore_ascii_case("bottom") => Some(LoadHeight::Bottom),
                Some(x) => Some(LoadHeight::Abs(x.as_f64().filter(|v| v.is_finite()).ok_or_else(|| FemError::Input(format!("loads[{i}].z_a: \"top\", \"bottom\" or a number (distance above the shear centre along local z)")))?)),
            };
            loads.push(FramePointLoad { at, force, moment, z_a });
        }
        let probes = obj
            .get("probes")
            .and_then(Value::as_array)
            .map(Vec::as_slice)
            .unwrap_or(&[])
            .iter()
            .enumerate()
            .map(|(i, p)| vec3(p, &format!("probes[{i}]")))
            .collect::<Result<Vec<_>>>()?;
        let mut line_loads = Vec::new();
        for (i, l) in obj.get("line_loads").and_then(Value::as_array).map(Vec::as_slice).unwrap_or(&[]).iter().enumerate() {
            let q = vec3(l.get("q").ok_or_else(|| FemError::Input(format!("line_loads[{i}].q (N/m) missing")))?, &format!("line_loads[{i}].q"))?;
            let member = match l.get("member") {
                None | Some(Value::Null) => None,
                Some(m) => Some(m.as_u64().ok_or_else(|| FemError::Input(format!("line_loads[{i}].member must be a segment index")))? as usize),
            };
            let local = match l.get("frame").and_then(Value::as_str).unwrap_or("global") {
                "global" => false,
                "local" => true,
                o => return Err(FemError::Input(format!("line_loads[{i}].frame '{o}' (global|local)"))),
            };
            line_loads.push(LineLoad { member, q, local });
        }
        let gravity = obj.get("gravity").map(|g| vec3(g, "gravity")).transpose()?.unwrap_or([0.0, 0.0, -9.81]);
        Ok(FrameInput {
            line_loads,
            self_weight: obj.get("self_weight").and_then(Value::as_bool).unwrap_or(false),
            gravity,
            shear: obj.get("shear").and_then(Value::as_bool).unwrap_or(true),
            required_sf: f("required_sf").unwrap_or(1.5),
            tresca: match obj.get("criterion").and_then(Value::as_str).unwrap_or("von_mises") {
                "von_mises" | "vm" => false,
                "tresca" => true,
                o => return Err(FemError::Input(format!("criterion '{o}' (von_mises|tresca)"))),
            },
            k_eff: f("k_eff").unwrap_or(1.0),
            max_deflection: match obj.get("max_deflection") {
                None | Some(Value::Null) => None,
                Some(Value::Number(n)) => Some(DeflectionLimit::Abs(n.as_f64().unwrap_or(f64::NAN))),
                Some(Value::String(t)) => {
                    let x = t.trim().strip_prefix("L/").or_else(|| t.trim().strip_prefix("l/")).and_then(|r| r.trim().parse::<f64>().ok());
                    Some(DeflectionLimit::Ratio(x.ok_or_else(|| FemError::Input(format!("max_deflection '{t}': use mm or \"L/300\"")))?))
                }
                Some(_) => return Err(FemError::Input("max_deflection: number (mm) or \"L/x\"".into())),
            },
            buckling_modes: obj.get("buckling").and_then(Value::as_u64).unwrap_or(0).min(20) as usize,
            alpha: f("alpha"),
            thermal: {
                let mut th = Vec::new();
                if let Some(d) = f("delta_t") {
                    th.push(MemberThermal { member: None, dt: d, dt_z: 0.0, dt_y: 0.0 });
                }
                for (i, t) in obj.get("thermal").and_then(Value::as_array).map(Vec::as_slice).unwrap_or(&[]).iter().enumerate() {
                    let g = |k: &str| t.get(k).and_then(Value::as_f64).unwrap_or(0.0);
                    let member = match t.get("member") {
                        None | Some(Value::Null) => None,
                        Some(m) => Some(m.as_u64().ok_or_else(|| FemError::Input(format!("thermal[{i}].member must be a segment index")))? as usize),
                    };
                    let mt = MemberThermal { member, dt: g("dt"), dt_z: g("dt_z"), dt_y: g("dt_y") };
                    if ![mt.dt, mt.dt_z, mt.dt_y].iter().all(|x| x.is_finite()) || (mt.dt == 0.0 && mt.dt_z == 0.0 && mt.dt_y == 0.0) {
                        return Err(FemError::Input(format!("thermal[{i}] needs finite, non-zero dt, dt_z or dt_y (K)")));
                    }
                    th.push(mt);
                }
                th
            },
            unit,
            material: obj.get("material").or_else(|| obj.get("mat")).and_then(Value::as_str).unwrap_or("steel").to_string(),
            e_gpa: f("e_gpa"),
            poisson: f("nu"),
            yield_mpa: f("yield_mpa"),
            density: f("density"),
            section,
            points,
            supports,
            loads,
            probes,
            max_element: f("max_element"),
        })
    }
}

// ----------------------------------------------------------------------------------------------------------------
// Element and solver

fn axes(p1: Vec3, p2: Vec3) -> (Vec3, Vec3, Vec3, f64) {
    let d = p2 - p1;
    let l = d.len();
    let ex = d / l;
    let ey = if ex.z.abs() > 0.999 { Vec3::from_array([0.0, 1.0, 0.0]) } else { Vec3::from_array([0.0, 0.0, 1.0]).cross(ex).normalized() };
    let ez = ex.cross(ey);
    (ex, ey, ez, l)
}

/// Local 12x12 stiffness (E, G in Pa; SI). With `shear` the bending terms are Timoshenko (shear flexibility
/// `phi = 12 E I / (G A_s L^2)` per plane), otherwise Euler-Bernoulli.
fn local_k(e: f64, g: f64, p: &SectionProps, l: f64, shear: bool) -> [[f64; 12]; 12] {
    let mut k = [[0.0; 12]; 12];
    let ea = e * p.a / l;
    k[0][0] = ea;
    k[6][6] = ea;
    k[0][6] = -ea;
    k[6][0] = -ea;
    let gj = g * p.j / l;
    k[3][3] = gj;
    k[9][9] = gj;
    k[3][9] = -gj;
    k[9][3] = -gj;
    let (l2, l3) = (l * l, l * l * l);
    // bending in x-y (v, theta_z) with Iz
    let phi = if shear { 12.0 * e * p.iz / (g * p.asy * l2) } else { 0.0 };
    let c = e * p.iz / (l3 * (1.0 + phi));
    let idx = [1, 5, 7, 11];
    let (d1, d2) = ((4.0 + phi) * l2, (2.0 - phi) * l2);
    let m = [[12.0, 6.0 * l, -12.0, 6.0 * l], [6.0 * l, d1, -6.0 * l, d2], [-12.0, -6.0 * l, 12.0, -6.0 * l], [6.0 * l, d2, -6.0 * l, d1]];
    for a in 0..4 {
        for b in 0..4 {
            k[idx[a]][idx[b]] = c * m[a][b];
        }
    }
    // bending in x-z (w, theta_y) with Iy
    let phi = if shear { 12.0 * e * p.iy / (g * p.asz * l2) } else { 0.0 };
    let c = e * p.iy / (l3 * (1.0 + phi));
    let idx = [2, 4, 8, 10];
    let (d1, d2) = ((4.0 + phi) * l2, (2.0 - phi) * l2);
    let m = [[12.0, -6.0 * l, -12.0, -6.0 * l], [-6.0 * l, d1, 6.0 * l, d2], [-12.0, 6.0 * l, 12.0, 6.0 * l], [-6.0 * l, d2, 6.0 * l, d1]];
    for a in 0..4 {
        for b in 0..4 {
            k[idx[a]][idx[b]] = c * m[a][b];
        }
    }
    k
}

/// Consistent end loads of a uniform line load `q` (N/m, local axes) on an element of length `l`.
fn equivalent_loads(q: [f64; 3], l: f64) -> [f64; 12] {
    let mut f = [0.0; 12];
    f[0] = q[0] * l / 2.0;
    f[6] = q[0] * l / 2.0;
    f[1] = q[1] * l / 2.0;
    f[7] = q[1] * l / 2.0;
    f[5] = q[1] * l * l / 12.0;
    f[11] = -q[1] * l * l / 12.0;
    f[2] = q[2] * l / 2.0;
    f[8] = q[2] * l / 2.0;
    f[4] = -q[2] * l * l / 12.0;
    f[10] = q[2] * l * l / 12.0;
    f
}

/// Rotation rows (ex, ey, ez) applied to each 3-vector of a 12-vector.
fn to_local(r: &[[f64; 3]; 3], v: &[f64; 12]) -> [f64; 12] {
    let mut o = [0.0; 12];
    for blk in 0..4 {
        for i in 0..3 {
            o[3 * blk + i] = (0..3).map(|j| r[i][j] * v[3 * blk + j]).sum();
        }
    }
    o
}

fn to_global(r: &[[f64; 3]; 3], v: &[f64; 12]) -> [f64; 12] {
    let mut o = [0.0; 12];
    for blk in 0..4 {
        for j in 0..3 {
            o[3 * blk + j] = (0..3).map(|i| r[i][j] * v[3 * blk + i]).sum();
        }
    }
    o
}

struct Elem {
    n1: usize,
    n2: usize,
    r: [[f64; 3]; 3],
    l: f64,
    k: [[f64; 12]; 12],
    /// Uniform load in local axes (N/m) and its consistent end loads.
    q: [f64; 3],
    feq: [f64; 12],
}

/// Banded SPD matrix (half bandwidth `bw`), `a[i][d] = A[i][i + d]`.
pub(crate) struct Band {
    n: usize,
    bw: usize,
    a: Vec<f64>,
}

#[expect(clippy::needless_range_loop, reason = "index arithmetic on the band layout")]
impl Band {
    pub(crate) fn new(n: usize, bw: usize) -> Band {
        Band { n, bw, a: vec![0.0; n * (bw + 1)] }
    }
    pub(crate) fn at(&mut self, i: usize, j: usize) -> &mut f64 {
        let (r, c) = if i <= j { (i, j) } else { (j, i) };
        &mut self.a[r * (self.bw + 1) + (c - r)]
    }
    /// In-place Cholesky `A = U^T U` (upper factor stored in the band); false if a pivot is not positive.
    pub(crate) fn factor(&mut self) -> bool {
        let (n, bw) = (self.n, self.bw);
        let w = bw + 1;
        let scale = (0..n).map(|i| self.a[i * w]).fold(0.0, f64::max);
        for j in 0..n {
            let mut s = self.a[j * w];
            for k in j.saturating_sub(bw)..j {
                let u = self.a[k * w + (j - k)];
                s -= u * u;
            }
            if s.is_nan() || s <= 1e-12 * scale {
                return false;
            }
            let d = s.sqrt();
            self.a[j * w] = d;
            for c in j + 1..(j + bw + 1).min(n) {
                let mut s = self.a[j * w + (c - j)];
                for k in c.saturating_sub(bw)..j {
                    s -= self.a[k * w + (j - k)] * self.a[k * w + (c - k)];
                }
                self.a[j * w + (c - j)] = s / d;
            }
        }
        true
    }
    pub(crate) fn solve(&self, b: &mut [f64]) {
        let (n, bw) = (self.n, self.bw);
        let w = bw + 1;
        // U^T y = b
        for j in 0..n {
            let mut s = b[j];
            for k in j.saturating_sub(bw)..j {
                s -= self.a[k * w + (j - k)] * b[k];
            }
            b[j] = s / self.a[j * w];
        }
        // U x = y
        for j in (0..n).rev() {
            let mut s = b[j];
            for c in j + 1..(j + bw + 1).min(n) {
                s -= self.a[j * w + (c - j)] * b[c];
            }
            b[j] = s / self.a[j * w];
        }
    }
}

/// Nearest point on the polyline: `(segment, parameter t in [0,1], distance, point)`.
fn project(points: &[Vec3], p: Vec3) -> (usize, f64, f64, Vec3) {
    let mut best = (0usize, 0.0, f64::MAX, points[0]);
    for i in 0..points.len() - 1 {
        let (a, b) = (points[i], points[i + 1]);
        let ab = b - a;
        let t = ((p - a).dot(ab) / ab.len_sq()).clamp(0.0, 1.0);
        let q = a + ab * t;
        let d = (p - q).len();
        if d < best.2 {
            best = (i, t, d, q);
        }
    }
    best
}

#[expect(clippy::needless_range_loop, reason = "index arithmetic on the band layout")]
pub fn analyze_frame(inp: &FrameInput) -> Result<FrameReport> {
    let t0 = crate::now_ms();
    let s = inp.unit.meters_per_unit();
    let mat = {
        let mut m = if inp.material.eq_ignore_ascii_case("custom") {
            crate::FemMaterial { id: "custom".into(), label: "custom".into(), e_gpa: 0.0, poisson: 0.3, yield_mpa: 0.0, density: 0.0, alpha: 0.0 }
        } else {
            get_material(&inp.material).ok_or_else(|| FemError::Input(format!("unknown material '{}' (see fem_materials, or 'custom' with e_gpa/nu/yield_mpa)", inp.material)))?
        };
        if let Some(v) = inp.e_gpa {
            m.e_gpa = v;
        }
        if let Some(v) = inp.poisson {
            m.poisson = v;
        }
        if let Some(v) = inp.yield_mpa {
            m.yield_mpa = v;
        }
        if let Some(v) = inp.density {
            m.density = v;
        }
        if let Some(v) = inp.alpha {
            m.alpha = v;
        }
        if !(m.e_gpa > 0.0 && m.yield_mpa > 0.0 && (-0.99..0.5).contains(&m.poisson) && m.density >= 0.0) {
            return Err(FemError::Input("material needs e_gpa > 0, yield_mpa > 0, -1 < nu < 0.5, density >= 0".into()));
        }
        m
    };
    let (e, g) = (mat.e_gpa * 1e9, mat.e_gpa * 1e9 / (2.0 * (1.0 + mat.poisson)));
    let props = inp.section.scaled(s).props_si(mat.poisson)?;
    let pts: Vec<Vec3> = inp.points.iter().map(|p| Vec3::from_array(*p)).collect();
    let seg_len: Vec<f64> = pts.windows(2).map(|w| (w[1] - w[0]).len()).collect();
    let total: f64 = seg_len.iter().sum();
    let min_seg = seg_len.iter().cloned().fold(f64::MAX, f64::min);
    if total <= 0.0 || min_seg <= 1e-9 * total {
        return Err(FemError::Input("polyline has a zero-length segment".into()));
    }
    let snap_tol = 2e-3 * total;
    let mut warnings = Vec::new();
    if let Some(m) = inp.line_loads.iter().filter_map(|l| l.member).find(|m| *m >= pts.len() - 1) {
        return Err(FemError::Input(format!("line load on member {m}: the polyline has only {} members (0..{})", pts.len() - 1, pts.len() - 2)));
    }
    if inp.loads.is_empty() && inp.line_loads.is_empty() && !inp.self_weight && inp.thermal.is_empty() {
        return Err(FemError::Input("no loads: give loads [{at, force, moment}], line_loads, self_weight or delta_t / thermal".into()));
    }
    if let Some(m) = inp.thermal.iter().filter_map(|t| t.member).find(|m| *m >= pts.len() - 1) {
        return Err(FemError::Input(format!("thermal load on member {m}: the polyline has only {} members (0..{})", pts.len() - 1, pts.len() - 2)));
    }
    if !inp.thermal.is_empty() && !(mat.alpha.is_finite() && mat.alpha > 0.0) {
        return Err(FemError::Input("thermal loads need a thermal expansion coefficient alpha > 0 (give alpha for custom materials)".into()));
    }
    if inp.supports.is_empty() {
        return Err(FemError::Input("no supports: give supports [{at, type}]".into()));
    }

    // Break points along the polyline: (segment, t) of every support / load; vertices are always nodes.
    let mut marks: Vec<(usize, f64)> = Vec::new();
    let mut snap = |p: [f64; 3], what: String, warnings: &mut Vec<String>| -> Result<(usize, f64)> {
        let (seg, t, d, _) = project(&pts, Vec3::from_array(p));
        if d > snap_tol {
            return Err(FemError::Input(format!("{what} at {p:?} lies {} {} off the polyline (tolerance {})", crate::fmt_g(d), inp.unit.symbol(), crate::fmt_g(snap_tol))));
        }
        if d > 1e-6 * total {
            warnings.push(format!("{what} at {p:?} snapped {} {} onto the polyline", crate::fmt_g(d), inp.unit.symbol()));
        }
        marks.push((seg, t));
        Ok((seg, t))
    };
    let mut sup_at = Vec::new();
    for (i, sp) in inp.supports.iter().enumerate() {
        sup_at.push(snap(sp.at, format!("support {i}"), &mut warnings)?);
    }
    let mut load_at = Vec::new();
    for (i, l) in inp.loads.iter().enumerate() {
        load_at.push(snap(l.at, format!("load {i}"), &mut warnings)?);
    }
    // Nodes: vertices + marks (dedup), subdivided to the element length.
    let max_el = inp.max_element.filter(|v| *v > 0.0).unwrap_or(total / 24.0);
    let mut node_pos: Vec<Vec3> = Vec::new();
    let mut seg_nodes: Vec<Vec<(f64, usize)>> = Vec::new(); // per segment: (t, node)
    for i in 0..pts.len() - 1 {
        let mut ts: Vec<f64> = vec![0.0, 1.0];
        ts.extend(marks.iter().filter(|m| m.0 == i).map(|m| m.1));
        ts.sort_by(f64::total_cmp);
        ts.dedup_by(|a, b| (*a - *b).abs() * seg_len[i] < 1e-7 * total);
        let mut full: Vec<f64> = Vec::new();
        for w in ts.windows(2) {
            let n = (((w[1] - w[0]) * seg_len[i] / max_el).ceil() as usize).max(1);
            for k in 0..n {
                full.push(w[0] + (w[1] - w[0]) * k as f64 / n as f64);
            }
        }
        full.push(1.0);
        let mut list = Vec::new();
        for (k, &t) in full.iter().enumerate() {
            let id = if k == 0 && i > 0 {
                node_pos.len() - 1 // shared vertex with the previous segment
            } else {
                node_pos.push(pts[i] + (pts[i + 1] - pts[i]) * t);
                node_pos.len() - 1
            };
            list.push((t, id));
        }
        seg_nodes.push(list);
    }
    let n_nodes = node_pos.len();
    if n_nodes > 5000 {
        return Err(FemError::Input(format!("{n_nodes} nodes: raise max_element")));
    }
    let node_of = |seg: usize, t: f64| -> usize { seg_nodes[seg].iter().min_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs())).expect("nodes").1 };

    let mut elems: Vec<Elem> = Vec::new();
    let mut elem_seg: Vec<usize> = Vec::new();
    for (si, list) in seg_nodes.iter().enumerate() {
        for w in list.windows(2) {
            let (n1, n2) = (w[0].1, w[1].1);
            let (ex, ey, ez, l_model) = axes(node_pos[n1], node_pos[n2]);
            let l = l_model * s;
            let r = [ex.to_array(), ey.to_array(), ez.to_array()];
            // local-axes line load of this member: given loads (global ones rotated) plus self-weight
            let mut q = [0.0; 3];
            for ll in inp.line_loads.iter().filter(|ll| ll.member.is_none_or(|m| m == si)) {
                for i in 0..3 {
                    q[i] += if ll.local { ll.q[i] } else { (0..3).map(|j| r[i][j] * ll.q[j]).sum::<f64>() };
                }
            }
            if inp.self_weight {
                let w = mat.density * props.a;
                for i in 0..3 {
                    q[i] += w * (0..3).map(|j| r[i][j] * inp.gravity[j]).sum::<f64>();
                }
            }
            let mut feq = equivalent_loads(q, l);
            for th in inp.thermal.iter().filter(|t| t.member.is_none_or(|m| m == si)) {
                // free thermal strain: axial alpha*dT, curvatures alpha*dT_fibre/h; equivalent end loads E A eps0 etc.
                let n0 = e * props.a * mat.alpha * th.dt;
                feq[0] -= n0;
                feq[6] += n0;
                let mz = e * props.iy * mat.alpha * th.dt_z / (2.0 * props.cz);
                feq[4] -= mz;
                feq[10] += mz;
                let my = e * props.iz * mat.alpha * th.dt_y / (2.0 * props.cy);
                feq[5] += my;
                feq[11] -= my;
            }
            elems.push(Elem { n1, n2, r, l, k: local_k(e, g, &props, l, inp.shear), q, feq });
            elem_seg.push(si);
        }
    }

    // Assemble (global DOF = 6 node + dof; nodes are numbered along the polyline -> small bandwidth).
    let nd = 6 * n_nodes;
    let bw = 11;
    let mut kb = Band::new(nd, bw);
    for el in &elems {
        // K_global = T^T K_local T with T = blockdiag(R,R,R,R); computed column by column.
        let mut kg = [[0.0; 12]; 12];
        for c in 0..12 {
            let mut unit = [0.0; 12];
            unit[c] = 1.0;
            let ul = to_local(&el.r, &unit);
            let mut fl = [0.0; 12];
            for (i, row) in el.k.iter().enumerate() {
                fl[i] = row.iter().zip(ul.iter()).map(|(a, b)| a * b).sum();
            }
            let fg = to_global(&el.r, &fl);
            for r_ in 0..12 {
                kg[r_][c] = fg[r_];
            }
        }
        let dofs: Vec<usize> = (0..6).map(|d| 6 * el.n1 + d).chain((0..6).map(|d| 6 * el.n2 + d)).collect();
        for a in 0..12 {
            for b in a..12 {
                *kb.at(dofs[a], dofs[b]) += 0.5 * (kg[a][b] + kg[b][a]);
            }
        }
    }

    // Loads and supports.
    let mut f = vec![0.0; nd];
    let mut abs_load = 0.0;
    let mut line_total = [0.0; 3];
    for el in &elems {
        let fg = to_global(&el.r, &el.feq);
        for d in 0..6 {
            f[6 * el.n1 + d] += fg[d];
            f[6 * el.n2 + d] += fg[6 + d];
        }
        for c in 0..3 {
            line_total[c] += fg[c] + fg[6 + c];
        }
    }
    abs_load += Vec3::from_array(line_total).len();
    for (i, (l, (seg, t))) in inp.loads.iter().zip(&load_at).enumerate() {
        let n = node_of(*seg, *t);
        let on_support = inp.supports.iter().zip(&sup_at).any(|(sp, (s2, t2))| {
            node_of(*s2, *t2) == n && sp.fixed[..3].iter().all(|&b| b)
        });
        if on_support && Vec3::from_array(l.force).len() > 0.0 {
            warnings.push(format!(
                "load {i} acts on a node whose translations are fixed: its force goes straight into the support and stresses nothing; move it to a free node (e.g. the free end or mid-span)"
            ));
        }
        for c in 0..3 {
            f[6 * n + c] += l.force[c];
            f[6 * n + 3 + c] += l.moment[c];
        }
        abs_load += Vec3::from_array(l.force).len();
    }
    if abs_load == 0.0 {
        abs_load = inp.loads.iter().map(|l| Vec3::from_array(l.moment).len()).sum::<f64>();
        if abs_load == 0.0 {
            abs_load = f.iter().map(|v| v.abs()).sum::<f64>().max(1e-300);
        }
    }
    let mut fixed = vec![false; nd];
    let mut sup_nodes: Vec<usize> = Vec::new();
    for (sp, (seg, t)) in inp.supports.iter().zip(&sup_at) {
        let n = node_of(*seg, *t);
        sup_nodes.push(n);
        for d in 0..6 {
            if sp.fixed[d] {
                fixed[6 * n + d] = true;
            }
        }
    }
    let f_orig = f.clone();
    let mut kc = Band { n: kb.n, bw: kb.bw, a: kb.a.clone() };
    for i in 0..nd {
        if fixed[i] {
            for j in i.saturating_sub(bw)..(i + bw + 1).min(nd) {
                if j != i {
                    *kc.at(i, j) = 0.0;
                }
            }
            *kc.at(i, i) = 1.0;
            f[i] = 0.0;
        }
    }
    if !kc.factor() {
        return Err(FemError::Model("the supports leave the frame free to move (rigid-body motion or mechanism): constrain all 6 rigid-body DOFs (also check that section dimensions use the frame unit, like the points: with unit \"m\" a tube da=30 is 30 m wide)".into()));
    }
    let mut u = f.clone();
    kc.solve(&mut u);

    // Element end forces (local), reactions, stresses.
    let mut node_res = vec![[0.0f64; 6]; n_nodes]; // K u at each node (internal force vector)
    let mut ends: Vec<[f64; 12]> = Vec::with_capacity(elems.len());
    for el in &elems {
        let mut ug = [0.0; 12];
        for d in 0..6 {
            ug[d] = u[6 * el.n1 + d];
            ug[6 + d] = u[6 * el.n2 + d];
        }
        let ul = to_local(&el.r, &ug);
        let mut fl = [0.0; 12];
        for (i, row) in el.k.iter().enumerate() {
            fl[i] = row.iter().zip(ul.iter()).map(|(a, b)| a * b).sum();
        }
        let fg = to_global(&el.r, &fl);
        for d in 0..6 {
            node_res[el.n1][d] += fg[d];
            node_res[el.n2][d] += fg[6 + d];
        }
        let mut fe = fl;
        for (x, q) in fe.iter_mut().zip(el.feq.iter()) {
            *x -= q;
        }
        ends.push(fe);
    }
    let mut reaction_force = vec![[0.0; 3]; inp.supports.len()];
    let mut reaction_moment = vec![[0.0; 3]; inp.supports.len()];
    for (i, sp) in inp.supports.iter().enumerate() {
        let n = sup_nodes[i];
        for d in 0..6 {
            if sp.fixed[d] {
                let r = node_res[n][d] - f_orig[6 * n + d];
                if d < 3 {
                    reaction_force[i][d] += r;
                } else {
                    reaction_moment[i][d - 3] += r;
                }
            }
        }
    }
    let mut sum_r = [0.0; 3];
    let mut applied = [0.0; 3];
    for r in &reaction_force {
        for c in 0..3 {
            sum_r[c] += r[c];
        }
    }
    for l in &inp.loads {
        for c in 0..3 {
            applied[c] += l.force[c];
        }
    }
    for c in 0..3 {
        applied[c] += line_total[c];
    }
    let eq_err = ((sum_r[0] + applied[0]).powi(2) + (sum_r[1] + applied[1]).powi(2) + (sum_r[2] + applied[2]).powi(2)).sqrt() / abs_load;

    let forces_at = |ei: usize, s_m: f64| -> SectionForces {
        let f1 = &ends[ei];
        let q = elems[ei].q;
        SectionForces {
            n: -f1[0] - q[0] * s_m,
            vy: -f1[1] - q[1] * s_m,
            vz: -f1[2] - q[2] * s_m,
            t: -f1[3],
            my: -f1[4] - s_m * f1[2] - 0.5 * q[2] * s_m * s_m,
            mz: -f1[5] + s_m * f1[1] + 0.5 * q[1] * s_m * s_m,
        }
    };
    let station = |at: Vec3, fo: SectionForces| -> StationReport {
        let (smax, smin) = props.fibre_stress(fo.n, fo.my, fo.mz);
        let top = fo.n / props.a + fo.my * props.cz / props.iy;
        let bot = fo.n / props.a - fo.my * props.cz / props.iy;
        let tau = props.shear_stress(fo.t, fo.vy.hypot(fo.vz));
        let sig = smax.abs().max(smin.abs());
        StationReport {
            at: at.to_array(),
            forces: fo,
            sigma_top_mpa: top / 1e6,
            sigma_bottom_mpa: bot / 1e6,
            sigma_max_mpa: smax / 1e6,
            sigma_min_mpa: smin / 1e6,
            tau_max_mpa: tau / 1e6,
            vm_mpa: (sig * sig + if inp.tresca { 4.0 } else { 3.0 } * tau * tau).sqrt() / 1e6,
        }
    };

    let (mut smax, mut smax_at, mut smin, mut smin_at, mut vmax, mut vmax_at) = (f64::MIN, [0.0; 3], f64::MAX, [0.0; 3], 0.0f64, [0.0; 3]);
    for (ei, el) in elems.iter().enumerate() {
        let mid = (node_pos[el.n1] + node_pos[el.n2]) * 0.5;
        for (s_m, at) in [(0.0, node_pos[el.n1]), (0.5 * el.l, mid), (el.l, node_pos[el.n2])] {
            let st = station(at, forces_at(ei, s_m));
            if st.sigma_max_mpa > smax {
                smax = st.sigma_max_mpa;
                smax_at = st.at;
            }
            if st.sigma_min_mpa < smin {
                smin = st.sigma_min_mpa;
                smin_at = st.at;
            }
            if st.vm_mpa > vmax {
                vmax = st.vm_mpa;
                vmax_at = st.at;
            }
        }
    }
    let mut probes = Vec::new();
    for (i, p) in inp.probes.iter().enumerate() {
        let (seg, t, d, q) = project(&pts, Vec3::from_array(*p));
        if d > snap_tol {
            return Err(FemError::Input(format!("probe {i} at {p:?} lies {} {} off the polyline", crate::fmt_g(d), inp.unit.symbol())));
        }
        // Element of that segment containing t (the earlier one at a node).
        let list = &seg_nodes[seg];
        let k = list.windows(2).position(|w| t <= w[1].0 + 1e-12).unwrap_or(list.len() - 2);
        let ei = elem_seg.iter().enumerate().filter(|(_, sg)| **sg == seg).map(|(i, _)| i).nth(k).expect("element of the segment");
        let s_m = ((t - list[k].0) * seg_len[seg] * s).clamp(0.0, elems[ei].l);
        probes.push(station(q, forces_at(ei, s_m)));
    }

    let (mut umax, mut umax_node) = (0.0f64, 0usize);
    for n in 0..n_nodes {
        let m = Vec3::new(u[6 * n], u[6 * n + 1], u[6 * n + 2]).len();
        if m > umax {
            umax = m;
            umax_node = n;
        }
    }
    let yield_mpa = mat.yield_mpa;
    let sf = if vmax > 0.0 { yield_mpa / vmax } else { f64::INFINITY };
    let mut failed: Vec<&str> = Vec::new();
    if sf < inp.required_sf {
        failed.push("SF");
    }
    // Buckling of the most compressed member: axial force only, slenderness lambda = k L / i.
    let mut buckling: Option<BucklingCheck> = None;
    let i_min = props.iy.min(props.iz);
    let rad = (i_min / props.a).sqrt();
    let lam_c = std::f64::consts::PI * (e / (yield_mpa * 1e6)).sqrt();
    for si in 0..pts.len() - 1 {
        let n_comp = elems
            .iter()
            .enumerate()
            .filter(|(i, _)| elem_seg[*i] == si)
            .flat_map(|(i, el)| [0.0, 0.5 * el.l, el.l].map(|x| forces_at(i, x).n))
            .fold(0.0f64, f64::min);
        if n_comp >= 0.0 {
            continue;
        }
        let lam = inp.k_eff * seg_len[si] * s / rad;
        let (sig_cr, method) = if lam >= lam_c {
            (std::f64::consts::PI.powi(2) * e / (lam * lam), "euler")
        } else {
            (yield_mpa * 1e6 - (yield_mpa * 1e6).powi(2) / (4.0 * std::f64::consts::PI.powi(2) * e) * lam * lam, "johnson")
        };
        let safety = sig_cr * props.a / -n_comp;
        if buckling.as_ref().is_none_or(|b| safety < b.safety) {
            buckling = Some(BucklingCheck {
                member: si,
                compression_n: -n_comp,
                slenderness: lam,
                transition_slenderness: lam_c,
                sigma_cr_mpa: sig_cr / 1e6,
                safety,
                method: method.into(),
                ok: safety >= inp.required_sf,
            });
        }
    }
    if buckling.as_ref().is_some_and(|b| !b.ok) {
        failed.push("BUCKLING");
    }
    let longest = seg_len.iter().cloned().fold(0.0, f64::max);
    let deflection = inp.max_deflection.map(|lim| {
        let limit_mm = match lim {
            DeflectionLimit::Abs(v) => v,
            DeflectionLimit::Ratio(x) => longest * s * 1e3 / x,
        };
        DeflectionCheck { limit_mm, umax_mm: umax * 1e3, ok: umax * 1e3 <= limit_mm }
    });
    if deflection.as_ref().is_some_and(|d| !d.ok) {
        failed.push("DEFLECTION");
    }
    let mut linear_buckling = None;
    if inp.buckling_modes > 0 {
        let be: Vec<crate::buckling::BElem> = elems
            .iter()
            .zip(&ends)
            .enumerate()
            .map(|(i, (el, fe))| {
                let (f0, f1) = (forces_at(i, 0.0), forces_at(i, el.l));
                crate::buckling::BElem {
                    n1: el.n1,
                    n2: el.n2,
                    r: el.r,
                    l: el.l,
                    k: el.k,
                    n_axial: 0.5 * (fe[6] - fe[0]),
                    ip_over_a: (props.iy + props.iz) / props.a + props.ys * props.ys,
                    ys: props.ys,
                    load_h: [0.0; 2],
                    my: [f0.my, f1.my],
                    mz: [f0.mz, f1.mz],
                    ei_w: e * props.iw,
                }
            })
            .collect();
        // load height: every point load with z_a adds `Fz z_a + Fy y_a` to the twist DOF of its node (once)
        let mut be = be;
        for (l, (seg, t)) in inp.loads.iter().zip(&load_at) {
            let Some(h) = l.z_a else { continue };
            let za = match h {
                LoadHeight::Top => props.cz,
                LoadHeight::Bottom => -props.cz,
                LoadHeight::Abs(v) => v * s,
            };
            let n = node_of(*seg, *t);
            if let Some(b) = be.iter_mut().find(|b| b.n1 == n || b.n2 == n) {
                let fz: f64 = (0..3).map(|c| b.r[2][c] * l.force[c]).sum();
                b.load_h[usize::from(b.n1 != n)] += fz * za;
            }
        }
        let lb = crate::buckling::linear_buckling(&be, &node_pos.iter().map(|p| p.to_array()).collect::<Vec<_>>(), &fixed, &|b: &mut [f64]| kc.solve(b), inp.buckling_modes);
        let bending = ends.iter().any(|fe| fe[4].abs() + fe[5].abs() + fe[10].abs() + fe[11].abs() > 1e-9 * abs_load.max(1e-300));
        match lb.modes.first() {
            None => warnings.push("linear buckling: no compressive axial force or bending moment in the members, no positive load factor".into()),
            Some(m) => {
                // lateral-torsional: bending moments are present and the mode twists the section
                if m.load_factor < inp.required_sf {
                    failed.push(if bending && m.twist > 0.5 { "BUCKLING_LTB" } else { "BUCKLING_LINEAR" });
                }
            }
        }
        if props.iw > 0.0 {
            warnings.push("open thin-walled section: the buckling model has the warping DOF (Vlasov): fully clamped nodes prevent warping, other nodes let it run free; the warping is continuous through joints; no bimoment stress is evaluated".into());
            let bare: Vec<String> = inp.loads.iter().enumerate().filter(|(_, l)| l.z_a.is_none() && l.force.iter().any(|x| *x != 0.0)).map(|(i, _)| i.to_string()).collect();
            if bending && !bare.is_empty() {
                warnings.push(format!("load(s) {} on a beam at risk of lateral-torsional buckling act at the shear centre (no z_a given); a load on the top flange buckles earlier: set \"z_a\": \"top\" (or \"bottom\" / distance above the shear centre)", bare.join(", ")));
            }
        }
        if props.ys != 0.0 {
            warnings.push("channel (u): the shear-centre offset is modelled for axial force (flexural-torsional coupling); the Wagner term of weak-axis bending (Mz) is not, so lateral-torsional factors under Mz can be UNCONSERVATIVE; loads must act at the shear centre (the static run does not twist a channel loaded off it)".into());
        }
        if !lb.converged {
            warnings.push("linear buckling: eigen-solver did not converge, treat the load factors as approximate".into());
        }
        linear_buckling = Some(lb);
    }
    let verdict = if failed.is_empty() { "OK".to_string() } else { format!("FAILED: {}", failed.join(", ")) };
    // Short members: Timoshenko is on by default, but a 1-D beam stays a poor model below L/h of about 10.
    let depth = 2.0 * props.cz.max(props.cy);
    // L/h refers to the straight member between direction changes: collinear consecutive segments form one chain
    let mut short: Vec<String> = Vec::new();
    let mut first = 0;
    while first < seg_len.len() {
        let mut last = first;
        let dir = |i: usize| (pts[i + 1] - pts[i]).normalized();
        while last + 1 < seg_len.len() && dir(last).dot(dir(last + 1)) > 0.9998 {
            last += 1;
        }
        let len: f64 = seg_len[first..=last].iter().sum();
        if len * s / depth < 10.0 {
            short.push(if first == last { first.to_string() } else { format!("{first}-{last}") });
        }
        first = last + 1;
    }
    if matches!(inp.section, Section::L { .. }) {
        warnings.push("angle (L): local y / z are the principal axes (y = major u, z = minor v; stresses are evaluated at the leg corners); flexural-torsional and lateral-torsional buckling of angles are NOT covered (no warping / shear-centre model: the linear buckling of a column gives the flexural modes about u and v only, a beam or a short column may buckle earlier in torsion); loads off the principal axes are your responsibility".into());
    }
    if !short.is_empty() {
        warnings.push(format!("member(s) {} have L/h < 10 (short beam): a 3D solid model (tet10) is recommended there", short.join(", ")));
    }
    if sf < 1.0 {
        warnings.push(format!("von Mises {} MPa exceeds yield {} MPa (SF={:.2})", crate::fmt_g(vmax), crate::fmt_g(yield_mpa), sf));
    }
    if umax > 0.01 * total * s {
        warnings.push("displacement > 1% of the frame length: rotations matter, the linear result is approximate".into());
    }
    if !inp.shear {
        warnings.push("Euler-Bernoulli beams (shear: false): no shear deformation".into());
    }
    Ok(FrameReport {
        material: mat.id.clone(),
        e_gpa: mat.e_gpa,
        poisson: mat.poisson,
        yield_mpa,
        unit: inp.unit.symbol().to_string(),
        section: inp.section.label(),
        area_mm2: props.a * 1e6,
        iy_mm4: props.iy * 1e12,
        iz_mm4: props.iz * 1e12,
        j_mm4: props.j * 1e12,
        iw_mm6: props.iw * 1e18,
        length: total,
        mass_kg: props.a * total * s * mat.density,
        nodes: n_nodes,
        elements: elems.len(),
        umax_mm: umax * 1e3,
        umax_at: node_pos[umax_node].to_array(),
        reactions: inp
            .supports
            .iter()
            .enumerate()
            .map(|(i, sp)| Reaction { at: sp.at, force_n: reaction_force[i], moment_nm: reaction_moment[i] })
            .collect(),
        sigma_max_mpa: smax,
        sigma_max_at: smax_at,
        sigma_min_mpa: smin,
        sigma_min_at: smin_at,
        vm_max_mpa: vmax,
        vm_max_at: vmax_at,
        safety_factor: sf,
        required_sf: inp.required_sf,
        criterion: if inp.tresca { "tresca" } else { "von_mises" }.into(),
        verdict,
        buckling,
        linear_buckling,
        deflection,
        probes,
        equilibrium_error: eq_err,
        solve_ms: crate::now_ms() - t0,
        warnings,
    })
}

/// Parse a JSON document and analyse it.
pub fn analyze_frame_json(v: &Value) -> Result<FrameReport> {
    analyze_frame(&FrameInput::from_json(v)?)
}
