//! Behemoth's `utils::atomic_masses::AtomicMasses` surface, backed by Beavyr's own mass table.
//!
//! The imported optimizer code asks for masses through this type. Rather than carry a second
//! table -- which would be one more place for the two projects to disagree about an isotope --
//! this forwards to `molecule::atomic_mass_amu`.

use anyhow::{bail, Result};

use crate::molecule::atomic_mass_amu;

/// Standard atomic masses, in amu.
#[derive(Debug, Default, Clone)]
pub struct AtomicMasses;

impl AtomicMasses {
    pub fn new() -> Self {
        Self
    }

    /// Mass of `element` in amu, or an error naming an unknown/invalid element.
    ///
    /// A substitute mass would change the mass-weighted coordinates and make the resulting
    /// optimization path look meaningful for the wrong molecule.
    pub fn get_mass(&self, element: &str) -> Result<f64> {
        let Some(mass) = atomic_mass_amu(element) else {
            bail!("No atomic mass is available for element '{element}'");
        };
        if !mass.is_finite() || mass <= 0.0 {
            bail!("Atomic mass for element '{element}' must be positive and finite");
        }
        Ok(mass)
    }

    pub fn get_mass_vector(&self, elements: Vec<&str>) -> Result<Vec<f64>> {
        elements.iter().map(|element| self.get_mass(element)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_elements_have_positive_finite_masses() {
        let table = AtomicMasses::new();
        let mass = table.get_mass("H").unwrap();
        assert!(mass.is_finite() && mass > 0.0);
        assert_eq!(table.get_mass_vector(vec!["H", "O"]).unwrap().len(), 2);
    }

    #[test]
    fn unknown_elements_are_errors_instead_of_carbon_substitutes() {
        let table = AtomicMasses::new();
        let error = table.get_mass("Xx").unwrap_err().to_string();
        assert!(error.contains("Xx"), "{error}");
        assert!(table.get_mass_vector(vec!["H", "Xx"]).is_err());
        assert!(table.get_mass("").is_err());
        assert!(table.get_mass("x").is_err());
    }
}
