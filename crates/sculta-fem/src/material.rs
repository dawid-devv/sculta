//! Isotropic linear-elastic material presets (room temperature, typical datasheet values).
//!
//! Values are nominal and meant for pre-sizing. Printed plastics are treated as isotropic
//! bulk material; real FDM parts are weaker across layers.

use serde::Serialize;

#[derive(Debug, Clone, Serialize)]
pub struct FemMaterial {
    pub id: String,
    pub label: String,
    /// Young's modulus in GPa.
    pub e_gpa: f64,
    pub poisson: f64,
    /// Yield strength (or 0.2 % proof stress) in MPa.
    pub yield_mpa: f64,
    /// Density in kg/m³.
    pub density: f64,
}

struct Preset {
    ids: &'static [&'static str],
    label: &'static str,
    e_gpa: f64,
    poisson: f64,
    yield_mpa: f64,
    density: f64,
}

const PRESETS: &[Preset] = &[
    Preset { ids: &["steel", "s235"], label: "Structural steel S235", e_gpa: 210.0, poisson: 0.30, yield_mpa: 235.0, density: 7850.0 },
    Preset { ids: &["s355"], label: "Structural steel S355", e_gpa: 210.0, poisson: 0.30, yield_mpa: 355.0, density: 7850.0 },
    Preset { ids: &["c45", "c45e"], label: "Carbon steel C45 (normalized)", e_gpa: 210.0, poisson: 0.30, yield_mpa: 340.0, density: 7850.0 },
    Preset { ids: &["stainless", "1.4301", "304"], label: "Stainless steel 1.4301 / 304", e_gpa: 200.0, poisson: 0.30, yield_mpa: 210.0, density: 7900.0 },
    Preset { ids: &["aluminium", "aluminum", "al6061", "6061-t6"], label: "Aluminium 6061-T6", e_gpa: 69.0, poisson: 0.33, yield_mpa: 276.0, density: 2700.0 },
    Preset { ids: &["al7075", "7075-t6"], label: "Aluminium 7075-T6", e_gpa: 71.7, poisson: 0.33, yield_mpa: 503.0, density: 2810.0 },
    Preset { ids: &["titanium", "ti6al4v"], label: "Titanium Ti-6Al-4V", e_gpa: 114.0, poisson: 0.34, yield_mpa: 880.0, density: 4430.0 },
    Preset { ids: &["pla"], label: "PLA (bulk, isotropic approx.)", e_gpa: 3.5, poisson: 0.36, yield_mpa: 50.0, density: 1240.0 },
    Preset { ids: &["petg"], label: "PETG (bulk, isotropic approx.)", e_gpa: 2.1, poisson: 0.38, yield_mpa: 50.0, density: 1270.0 },
    Preset { ids: &["abs"], label: "ABS (bulk, isotropic approx.)", e_gpa: 2.2, poisson: 0.35, yield_mpa: 40.0, density: 1040.0 },
    Preset { ids: &["pa12", "nylon"], label: "PA12 (bulk, isotropic approx.)", e_gpa: 1.7, poisson: 0.40, yield_mpa: 48.0, density: 1010.0 },
];

fn from_preset(p: &Preset) -> FemMaterial {
    FemMaterial {
        id: p.ids[0].to_string(),
        label: p.label.to_string(),
        e_gpa: p.e_gpa,
        poisson: p.poisson,
        yield_mpa: p.yield_mpa,
        density: p.density,
    }
}

/// Look up a preset by id or alias (case-insensitive).
pub fn get_material(name: &str) -> Option<FemMaterial> {
    let key = name.trim().to_ascii_lowercase();
    PRESETS.iter().find(|p| p.ids.contains(&key.as_str())).map(from_preset)
}

pub fn list_materials() -> Vec<FemMaterial> {
    PRESETS.iter().map(from_preset).collect()
}
