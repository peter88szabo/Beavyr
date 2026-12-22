//! Snapshot and atom mapping for read-only selected-proton prediction.
use crate::{molecule::Molecule, molecule_builder::topology::Topology};
use bevy::prelude::Vec3;
use serde::Serialize;
use std::collections::BTreeMap;

#[derive(Clone, PartialEq)]
pub(super) struct Snapshot {
    pub atoms: Vec<String>,
    pub positions: Vec<Vec3>,
    pub bonds: Vec<(usize, usize)>,
    pub topology: Option<Topology>,
}
impl Snapshot {
    pub fn new(mol: &Molecule) -> Self {
        Self {
            atoms: mol.atoms.clone(),
            positions: mol.pos.clone(),
            bonds: mol.bonds.iter().map(|&(a, b, _)| (a, b)).collect(),
            topology: mol.topology.clone(),
        }
    }
    pub fn matches(&self, mol: &Molecule) -> bool {
        self.atoms == mol.atoms
            && self.positions == mol.pos
            && self.topology == mol.topology
            && self
                .bonds
                .iter()
                .copied()
                .eq(mol.bonds.iter().map(|&(a, b, _)| (a, b)))
    }
    pub fn same_atoms(&self, mol: &Molecule) -> bool {
        self.atoms == mol.atoms
            && self.topology == mol.topology
            && self
                .bonds
                .iter()
                .copied()
                .eq(mol.bonds.iter().map(|&(a, b, _)| (a, b)))
    }
}

#[derive(Serialize)]
pub(super) struct Request {
    pub atoms: Vec<String>,
    pub positions: Vec<[f32; 3]>,
    pub bonds: Vec<(usize, usize, u8)>,
    pub charges: Vec<Option<i8>>,
    pub charge: i32,
    pub hydrogens: Vec<usize>,
    pub molgpka: String,
    pub cores: usize,
}

pub(super) fn connectivity(mol: &Molecule) -> Result<Vec<(usize, usize, u8)>, String> {
    if mol.atoms.len() != mol.pos.len() || mol.pos.iter().any(|p| !p.is_finite()) {
        return Err("Coordinates are missing or non-finite.".into());
    }
    if mol
        .topology
        .as_ref()
        .is_some_and(|t| !t.valid_for(&mol.atoms))
    {
        return Err("Structure connectivity is out of date. Reload the structure.".into());
    }
    let mut bonds = BTreeMap::new();
    let source: Vec<_> = mol
        .topology
        .as_ref()
        .map(|t| t.bonds.clone())
        .unwrap_or_else(|| mol.bonds.iter().map(|&(a, b, _)| (a, b, 0)).collect());
    for (a, b, o) in source {
        if a >= mol.atoms.len() || b >= mol.atoms.len() || a == b || o > 4 {
            return Err("Invalid covalent connectivity.".into());
        }
        let key = (a.min(b), a.max(b));
        if bonds.insert(key, o).is_some() {
            return Err("Duplicate covalent bond.".into());
        }
    }
    Ok(bonds.into_iter().map(|((a, b), o)| (a, b, o)).collect())
}

pub(super) fn donor(mol: &Molecule, hydrogen: usize) -> Result<usize, String> {
    if mol.atoms.get(hydrogen).is_none_or(|s| s != "H") {
        return Err(
            "Choose hydrogen atoms, or an atom whose attached hydrogens should be added.".into(),
        );
    }
    let mut neighbors = connectivity(mol)?.into_iter().filter_map(|(a, b, _)| {
        if a == hydrogen {
            Some(b)
        } else if b == hydrogen {
            Some(a)
        } else {
            None
        }
    });
    let parent = neighbors
        .next()
        .ok_or("The hydrogen has no covalent bond.")?;
    if neighbors.next().is_some() || mol.atoms[parent] == "H" {
        return Err("Select a hydrogen bonded to exactly one heavy atom.".into());
    }
    Ok(parent)
}

pub(super) fn request(
    mol: &Molecule,
    hydrogens: Vec<usize>,
    charge: i32,
    root: &str,
    cores: usize,
) -> Result<Request, String> {
    if !(2..=400).contains(&mol.atoms.len()) {
        return Err("Use one small molecule (2–400 atoms including H).".into());
    }
    if hydrogens.is_empty() {
        return Err("Add at least one hydrogen to the list.".into());
    }
    for &h in &hydrogens {
        donor(mol, h)?;
    }
    Ok(Request {
        atoms: mol.atoms.clone(),
        positions: mol.pos.iter().map(|p| p.to_array()).collect(),
        bonds: connectivity(mol)?,
        charges: mol
            .topology
            .as_ref()
            .map(|t| t.atoms.iter().map(|a| a.charge).collect())
            .unwrap_or_else(|| vec![None; mol.atoms.len()]),
        charge,
        hydrogens,
        molgpka: root.into(),
        cores: cores.clamp(1, 4),
    })
}
