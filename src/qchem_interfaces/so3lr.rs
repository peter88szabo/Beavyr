//! Bundled SO3LR checkpoints. Dated names keep a saved job reproducible after upgrades.
//! The table also limits generated Python to known model names, never a path from a project.
use crate::molecule::{atomic_number, is_dummy};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Model {
    TauriS2606,
    #[default]
    TauriM2606,
    TauriL2606,
    TauriS2602,
    TauriM2602,
    TauriL2602,
    Original,
}

impl Model {
    pub const ALL: [Self; 7] = [
        Self::TauriM2606,
        Self::TauriS2606,
        Self::TauriL2606,
        Self::TauriS2602,
        Self::TauriM2602,
        Self::TauriL2602,
        Self::Original,
    ];

    pub fn keyword(self) -> &'static str {
        match self {
            Self::Original => "so3lr",
            Self::TauriS2606 => "so3lr-tauri-s-2606",
            Self::TauriM2606 => "so3lr-tauri-m-2606",
            Self::TauriL2606 => "so3lr-tauri-l-2606",
            Self::TauriS2602 => "so3lr-tauri-s-2602",
            Self::TauriM2602 => "so3lr-tauri-m-2602",
            Self::TauriL2602 => "so3lr-tauri-l-2602",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Original => "SO3LR (original)",
            Self::TauriS2606 => "Tauri S · 2606",
            Self::TauriM2606 => "Tauri M · 2606",
            Self::TauriL2606 => "Tauri L · 2606",
            Self::TauriS2602 => "Tauri S · 2602",
            Self::TauriM2602 => "Tauri M · 2602",
            Self::TauriL2602 => "Tauri L · 2602",
        }
    }

    pub fn description(self) -> &'static str {
        match self {
            Self::Original => {
                "H, C, N, O, F, P, S, Cl. Compare energies only for the same composition."
            }
            _ => "H–At · Non-commercial weights (CC BY-NC 4.0)",
        }
    }

    pub fn validate(self, atoms: &[String]) -> Result<(), String> {
        let mut real = 0;
        for symbol in atoms.iter().filter(|s| !is_dummy(s)) {
            real += 1;
            let number = atomic_number(symbol);
            let supported = match self {
                Self::Original => matches!(number, Some(1 | 6 | 7 | 8 | 9 | 15 | 16 | 17)),
                _ => matches!(number, Some(1..=85)),
            };
            if !supported {
                let reason = match self {
                    Self::Original => "The original model covers H, C, N, O, F, P, S and Cl. Choose Tauri for elements through At.",
                    _ => "Tauri covers elements H through At (Z = 1–85).",
                };
                return Err(format!("{} cannot use {symbol}. {reason}", self.label()));
            }
        }
        if real == 0 {
            return Err("SO3LR requires at least one real atom.".into());
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Options {
    pub model: Model,
    pub fire_max_steps: usize,
    /// Maximum absolute Cartesian force component in eV/Å.
    pub fire_force: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            model: Model::default(),
            fire_max_steps: 300,
            fire_force: 0.01,
        }
    }
}

impl Options {
    pub fn validate_fire(&self) -> Result<(), String> {
        if self.fire_max_steps == 0 || !self.fire_force.is_finite() || self.fire_force <= 0. {
            return Err(
                "FIRE needs a positive step limit and a finite, positive force tolerance.".into(),
            );
        }
        Ok(())
    }
}
