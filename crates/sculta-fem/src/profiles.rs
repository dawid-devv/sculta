//! Standard steel profiles for `fem_frame`: `"IPE200"`, `"HEA240"`, `"HEB200"`, `"RHS100x50x5"`, `"SHS60x4"`,
//! `"CHS48.3x3.2"`. Only the nominal dimensions are tabulated (EN 10365 / DIN 1025 for the rolled I and H series,
//! hot-finished hollow sections after EN 10210-2 with `ro = 1.5 t`, `ri = t`); area, second moments, torsion constant
//! and warping constant are computed from them in [`crate::frame::Section`], including the root fillets, so no
//! catalogue property values are stored here.

use crate::{FemError, Result};
use crate::frame::Section;

/// `(designation number, h, b, tw, tf, r)` in mm.
const IPE: &[(u32, f64, f64, f64, f64, f64)] = &[
    (80, 80.0, 46.0, 3.8, 5.2, 5.0),
    (100, 100.0, 55.0, 4.1, 5.7, 7.0),
    (120, 120.0, 64.0, 4.4, 6.3, 7.0),
    (140, 140.0, 73.0, 4.7, 6.9, 7.0),
    (160, 160.0, 82.0, 5.0, 7.4, 9.0),
    (180, 180.0, 91.0, 5.3, 8.0, 9.0),
    (200, 200.0, 100.0, 5.6, 8.5, 12.0),
    (220, 220.0, 110.0, 5.9, 9.2, 12.0),
    (240, 240.0, 120.0, 6.2, 9.8, 15.0),
    (270, 270.0, 135.0, 6.6, 10.2, 15.0),
    (300, 300.0, 150.0, 7.1, 10.7, 15.0),
    (330, 330.0, 160.0, 7.5, 11.5, 18.0),
    (360, 360.0, 170.0, 8.0, 12.7, 18.0),
    (400, 400.0, 180.0, 8.6, 13.5, 21.0),
];
const HEA: &[(u32, f64, f64, f64, f64, f64)] = &[
    (100, 96.0, 100.0, 5.0, 8.0, 12.0),
    (120, 114.0, 120.0, 5.0, 8.0, 12.0),
    (140, 133.0, 140.0, 5.5, 8.5, 12.0),
    (160, 152.0, 160.0, 6.0, 9.0, 15.0),
    (180, 171.0, 180.0, 6.0, 9.5, 15.0),
    (200, 190.0, 200.0, 6.5, 10.0, 18.0),
    (220, 210.0, 220.0, 7.0, 11.0, 18.0),
    (240, 230.0, 240.0, 7.5, 12.0, 21.0),
    (260, 250.0, 260.0, 7.5, 12.5, 24.0),
    (280, 270.0, 280.0, 8.0, 13.0, 24.0),
    (300, 290.0, 300.0, 8.5, 14.0, 27.0),
    (320, 310.0, 300.0, 9.0, 15.5, 27.0),
    (340, 330.0, 300.0, 9.5, 16.5, 27.0),
    (360, 350.0, 300.0, 10.0, 17.5, 27.0),
    (400, 390.0, 300.0, 11.0, 19.0, 27.0),
];
const HEB: &[(u32, f64, f64, f64, f64, f64)] = &[
    (100, 100.0, 100.0, 6.0, 10.0, 12.0),
    (120, 120.0, 120.0, 6.5, 11.0, 12.0),
    (140, 140.0, 140.0, 7.0, 12.0, 12.0),
    (160, 160.0, 160.0, 8.0, 13.0, 15.0),
    (180, 180.0, 180.0, 8.5, 14.0, 15.0),
    (200, 200.0, 200.0, 9.0, 15.0, 18.0),
    (220, 220.0, 220.0, 9.5, 16.0, 18.0),
    (240, 240.0, 240.0, 10.0, 17.0, 21.0),
    (260, 260.0, 260.0, 10.0, 17.5, 24.0),
    (280, 280.0, 280.0, 10.5, 18.0, 24.0),
    (300, 300.0, 300.0, 11.0, 19.0, 27.0),
    (320, 320.0, 300.0, 11.5, 20.5, 27.0),
    (340, 340.0, 300.0, 12.0, 21.5, 27.0),
    (360, 360.0, 300.0, 12.5, 22.5, 27.0),
    (400, 400.0, 300.0, 13.5, 24.0, 27.0),
];

const FAMILIES: &str = "IPE80..400, HEA100..400, HEB100..400 (rolled I/H, e.g. \"IPE200\"), RHS<h>x<b>x<t> (e.g. \"RHS100x50x5\"), SHS<a>x<t> (e.g. \"SHS60x4\"), CHS<d>x<t> (e.g. \"CHS48.3x3.2\"), L<a>x<t> / L<a>x<b>x<t> (angles, e.g. \"L50x5\", \"L100x50x8\")";

/// `true` if `s` starts like a profile designation (so a typo gets the family list instead of "unknown type").
pub fn looks_like_profile(s: &str) -> bool {
    let u = s.trim().to_ascii_uppercase();
    ["IPE", "HEA", "HEB", "RHS", "SHS", "CHS"].iter().any(|f| u.starts_with(f)) || is_angle(&u)
}

fn is_angle(u: &str) -> bool {
    u.strip_prefix('L').is_some_and(|r| r.starts_with(|c: char| c.is_ascii_digit()))
}

fn numbers(rest: &str) -> Option<Vec<f64>> {
    rest.split(['X', '×']).map(|p| p.trim().parse::<f64>().ok().filter(|v| v.is_finite() && *v > 0.0)).collect()
}

/// Section of the standard profile `name` with dimensions multiplied by `scale` (mm -> frame unit).
pub fn section(name: &str, scale: f64) -> Result<Section> {
    let u: String = name.trim().to_ascii_uppercase().replace(' ', "");
    let bad = || FemError::Input(format!("unknown profile '{name}'; known: {FAMILIES}"));
    if is_angle(&u) {
        let v = numbers(&u[1..]).ok_or_else(bad)?;
        let (b, h, t) = match v.as_slice() {
            [a, t] => (*a, *a, *t),
            [a, b2, t] => (a.max(*b2), a.min(*b2), *t),
            _ => return Err(FemError::Input(format!("'{name}': expected L<a>x<t> or L<a>x<b>x<t>; known: {FAMILIES}"))),
        };
        if t >= h {
            return Err(FemError::Input(format!("'{name}': thickness t must be below the shorter leg")));
        }
        // EN 10056-1 radii, approximated: root r1 = 1.25 t, toe r2 = r1 / 2 (limited for very thick legs)
        let r1 = (1.25 * t).min((h - t) * 2.0 / 3.0);
        return Ok(Section::L { b: b * scale, h: h * scale, t: t * scale, r1: r1 * scale, r2: 0.5 * r1 * scale });
    }
    if u.len() < 4 {
        return Err(bad());
    }
    let (fam, rest) = u.split_at(3);
    let rolled = |tab: &[(u32, f64, f64, f64, f64, f64)]| -> Result<Section> {
        let n: u32 = rest.parse().map_err(|_| bad())?;
        let &(_, h, b, tw, tf, r) = tab.iter().find(|r| r.0 == n).ok_or_else(|| {
            let sizes: Vec<String> = tab.iter().map(|r| r.0.to_string()).collect();
            FemError::Input(format!("{fam}{n} is not in the table (available {fam} sizes: {}); known: {FAMILIES}", sizes.join(", ")))
        })?;
        Ok(Section::I { h: h * scale, b: b * scale, tw: tw * scale, tf: tf * scale, r: r * scale })
    };
    match fam {
        "IPE" => rolled(IPE),
        "HEA" => rolled(HEA),
        "HEB" => rolled(HEB),
        "RHS" | "SHS" => {
            let v = numbers(rest).ok_or_else(bad)?;
            let (h, b, t) = match (fam, v.as_slice()) {
                ("RHS", [h, b, t]) => (*h, *b, *t),
                ("SHS", [a, t]) => (*a, *a, *t),
                ("SHS", [a, a2, t]) if (a - a2).abs() < 1e-9 => (*a, *a, *t),
                _ => return Err(FemError::Input(format!("'{name}': expected RHS<h>x<b>x<t> or SHS<a>x<t>; known: {FAMILIES}"))),
            };
            if 2.0 * t >= b.min(h) {
                return Err(FemError::Input(format!("'{name}': wall thickness t must be below half the smaller side")));
            }
            // EN 10210-2 nominal corner radii (hot finished): outside 1.5 t, inside 1.0 t (limited for very thick walls)
            let ri = t.min(b.min(h) / 2.0 - t);
            let ro = (1.5 * t).min(b.min(h) / 2.0);
            Ok(Section::RectTube { b: b * scale, h: h * scale, t: t * scale, ro: ro * scale, ri: ri * scale })
        }
        "CHS" => {
            let v = numbers(rest).ok_or_else(bad)?;
            match v.as_slice() {
                [d, t] if 2.0 * t < *d => Ok(Section::Tube { da: d * scale, di: (d - 2.0 * t) * scale }),
                _ => Err(FemError::Input(format!("'{name}': expected CHS<d>x<t> with t < d/2; known: {FAMILIES}"))),
            }
        }
        _ => Err(bad()),
    }
}
