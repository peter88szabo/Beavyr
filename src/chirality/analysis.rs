//! Read-only 3D tetrahedral perception and bounded hierarchical CIP assignment.
use crate::molecule::Molecule;
use bevy::math::DVec3;
use chematic_cip::{assign_cip_accurate_experimental, CipBudget, SkipReason};
use chematic_core::{
    Atom, AtomIdx, BondOrder, Chirality, Element, MoleculeBuilder, STEREO_H_SENTINEL,
};
use std::collections::{BTreeMap, HashSet};

#[derive(Clone, Debug)]
pub struct Center {
    pub atom: usize,
    pub label: Option<String>,
    pub reason: String,
    pub neighbors: Vec<usize>,
    pub implicit_h: bool,
}
#[derive(Clone, Debug, Default)]
pub struct DoubleBond {
    pub atoms: [usize; 2],
    pub label: Option<String>,
    pub reason: String,
}
#[derive(Clone, Debug, Default)]
pub struct Report {
    pub double_bonds: Vec<DoubleBond>,
    pub centers: Vec<Center>,
    pub inferred_bonds: usize,
    pub implicit_h: usize,
    pub neutral_assumptions: usize,
    pub invalid_atoms: usize,
    pub issues: Vec<String>,
}

fn cyclic_edge(adj: &[Vec<usize>], a: usize, b: usize) -> bool {
    let mut visited = vec![false; adj.len()];
    visited[a] = true;
    let mut stack = vec![a];
    while let Some(i) = stack.pop() {
        for &j in &adj[i] {
            if (i == a && j == b) || (i == b && j == a) {
                continue;
            }
            if j == b {
                return true;
            }
            if !visited[j] {
                visited[j] = true;
                stack.push(j);
            }
        }
    }
    false
}

pub fn analyze(mol: &Molecule, allow_implicit_h: bool) -> Result<Report, String> {
    let n = mol.atoms.len();
    if n == 0 {
        return Err("Load a structure first.".into());
    }
    if n > 10_000 {
        return Err("Analyze a structure with at most 10,000 atoms.".into());
    }
    if mol.pos.len() != n || mol.pos.iter().any(|p| !p.is_finite()) {
        return Err("Coordinates are missing or non-finite.".into());
    }
    if mol
        .topology
        .as_ref()
        .is_some_and(|t| !t.valid_for(&mol.atoms))
    {
        return Err("Residue connectivity is out of date. Reload the structure.".into());
    }
    let topo = mol.topology.as_ref();
    let mut report = Report::default();
    let mut bonds = BTreeMap::new();
    if let Some(t) = topo {
        for &(a, b, o) in &t.bonds {
            bonds.insert((a.min(b), a.max(b)), o);
        }
    } else {
        for &(a, b, _) in &mol.bonds {
            if a >= n || b >= n || a == b {
                return Err("Invalid covalent connectivity.".into());
            }
            bonds.insert((a.min(b), a.max(b)), 0);
        }
    }
    let mut adj = vec![vec![]; n];
    for &(a, b) in bonds.keys() {
        adj[a].push(b);
        adj[b].push(a);
    }
    let inferred = bonds.values().filter(|&&o| o == 0).count();
    report.inferred_bonds = inferred;
    let mut aromatic_candidates = vec![vec![]; n];
    for (&(a, b), order) in &mut bonds {
        if *order != 0 {
            continue;
        }
        let guess = crate::bond_order::estimate_bond_order(
            &mol.atoms[a],
            &mol.atoms[b],
            mol.pos[a].distance(mol.pos[b]),
        );
        // Fully coordinated tetrahedral carbon cannot also carry a multiple bond.
        let saturated = [a, b]
            .iter()
            .any(|&i| matches!(mol.atoms[i].as_str(), "C" | "Si" | "Ge") && adj[i].len() == 4);
        *order = if saturated || mol.atoms[a] == "H" || mol.atoms[b] == "H" {
            1
        } else if guess >= 2.5 {
            3
        } else if guess >= 1.75 {
            2
        } else {
            1
        };
        if !saturated
            && (1.5..=2.0).contains(&guess)
            && [a, b].iter().all(|&i| {
                matches!(mol.atoms[i].as_str(), "C" | "N" | "O" | "S") && adj[i].len() <= 3
            })
        {
            aromatic_candidates[a].push(b);
            aromatic_candidates[b].push(a);
        }
    }
    // Only closed conjugated cycles get a provisional aromatic order. Short
    // exocyclic amide bonds are not declared aromatic from their length alone.
    for a in 0..n {
        for &b in &aromatic_candidates[a] {
            if a < b && cyclic_edge(&aromatic_candidates, a, b) {
                bonds.insert((a, b), 4);
            }
        }
    }
    let mut bad = vec![false; n];
    let mut hcounts = vec![0u8; n];
    let mut builder = MoleculeBuilder::new();
    for i in 0..n {
        let element = Element::from_symbol(&mol.atoms[i])
            .ok_or_else(|| format!("Unsupported element '{}' at atom {}.", mol.atoms[i], i + 1))?;
        let mut atom = Atom::new(element);
        let charge = topo.and_then(|t| t.atoms[i].charge);
        atom.charge = charge.unwrap_or(0);
        if charge.is_none() {
            report.neutral_assumptions += 1;
        }
        let valence: f32 = adj[i]
            .iter()
            .map(|&j| match bonds[&(i.min(j), i.max(j))] {
                4 => 1.5,
                o => o as f32,
            })
            .sum();
        atom.aromatic = adj[i].iter().any(|&j| bonds[&(i.min(j), i.max(j))] == 4);
        // Fused aromatic carbon has three sigma bonds plus one pi contribution,
        // not a valence of 4.5 from three nominal aromatic bond orders.
        let aromatic_degree = adj[i]
            .iter()
            .filter(|&&j| bonds[&(i.min(j), i.max(j))] == 4)
            .count();
        let valence = if aromatic_degree >= 2 {
            valence - 0.5 * aromatic_degree as f32 + 1.0
        } else {
            valence
        };
        let target = match mol.atoms[i].as_str() {
            "H" | "F" | "Cl" | "Br" | "I" => Some(1),
            "C" | "Si" | "Ge" => Some(if atom.charge == 0 { 4 } else { 3 }),
            "N" => Some(if atom.charge > 0 {
                4
            } else if atom.charge < 0 {
                2
            } else {
                3
            }),
            "O" => Some(if atom.charge > 0 {
                3
            } else if atom.charge < 0 {
                1
            } else {
                2
            }),
            "S" | "Se" if valence <= 2.0 => Some(if atom.charge < 0 { 1 } else { 2 }),
            _ => None,
        };
        if let Some(target) = target {
            let max_valence = if atom.aromatic && mol.atoms[i] == "N" {
                4.0
            } else if atom.aromatic && mol.atoms[i] == "O" {
                3.0
            } else {
                target as f32
            };
            if valence > max_valence + 0.1 {
                bad[i] = true;
            }
            let missing = (target as f32 - valence).max(0.0);
            if !allow_implicit_h && missing > 0.1 && mol.atoms[i] != "H" {
                bad[i] = true;
                report.issues.push(format!(
                    "{}{}: incomplete valence; add H or enable virtual H",
                    mol.atoms[i],
                    i + 1
                ));
            }
            if allow_implicit_h && mol.atoms[i] != "H" && (missing - missing.round()).abs() < 0.1 {
                hcounts[i] = missing as u8;
            }
            // Aromatic N-H is a tautomer choice, not a valence-only decision.
            if atom.aromatic && mol.atoms[i] == "N" {
                hcounts[i] = 0;
                if let Some(t) = topo {
                    if let Some(res) = t.residues.iter().find(|r| Some(r.id) == t.atoms[i].residue)
                    {
                        if let Some(template) =
                            crate::molecule_builder::peptide_edit::template(&res.template)
                        {
                            if let Some(ti) = template
                                .atoms
                                .iter()
                                .position(|a| a.name == t.atoms[i].name)
                            {
                                let expected = template
                                    .bonds
                                    .iter()
                                    .filter(|b| {
                                        b.atoms.contains(&ti)
                                            && b.atoms
                                                .iter()
                                                .any(|&j| template.atoms[j].element == "H")
                                    })
                                    .count();
                                let present =
                                    adj[i].iter().filter(|&&j| mol.atoms[j] == "H").count();
                                if allow_implicit_h {
                                    hcounts[i] = expected.saturating_sub(present) as u8;
                                } else if expected > present {
                                    bad[i] = true;
                                }
                            }
                        }
                    }
                }
            }
        }
        if bad[i] {
            report.issues.push(format!(
                "{}{}: inconsistent valence {:.1} for charge {:+}",
                mol.atoms[i],
                i + 1,
                valence,
                atom.charge
            ));
        }
        atom.hydrogen_count = Some(hcounts[i]);
        report.implicit_h += hcounts[i] as usize;
        builder.add_atom(atom);
    }
    for (&(a, b), &o) in &bonds {
        let order = match o {
            1 => BondOrder::Single,
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            4 => BondOrder::Aromatic,
            _ => return Err("Unresolved bond order.".into()),
        };
        builder
            .add_bond(AtomIdx(a as u32), AtomIdx(b as u32), order)
            .map_err(|e| e.to_string())?;
    }
    // Missing residue heavy atoms must never be "repaired" by inventing H.
    if let Some(t) = topo {
        for residue in &t.residues {
            let Some(template) = crate::molecule_builder::peptide_edit::template(&residue.template)
            else {
                continue;
            };
            let ids: Vec<_> = t
                .atoms
                .iter()
                .enumerate()
                .filter(|(_, a)| a.residue == Some(residue.id))
                .map(|(i, _)| i)
                .collect();
            let names: HashSet<_> = ids.iter().map(|&i| t.atoms[i].name.as_str()).collect();
            let missing: Vec<_> = template
                .atoms
                .iter()
                .filter(|a| a.element != "H" && a.name != "OXT" && !names.contains(a.name))
                .map(|a| a.name)
                .collect();
            if !missing.is_empty() {
                for &i in &ids {
                    bad[i] = true;
                }
                report.issues.push(format!(
                    "Residue {}: missing heavy atoms {}",
                    residue.id,
                    missing.join(", ")
                ));
            }
            if let Some(&c) = ids.iter().find(|&&i| t.atoms[i].name == "C") {
                if !names.contains("OXT")
                    && !adj[c]
                        .iter()
                        .any(|&j| mol.atoms[j] == "N" && t.atoms[j].residue != Some(residue.id))
                {
                    bad[c] = true;
                    report.issues.push(format!(
                        "Residue {}: carbonyl has no next peptide N or terminal OXT",
                        residue.id
                    ));
                }
            }
        }
    }
    report.invalid_atoms = bad.iter().filter(|&&b| b).count();
    // An invalid atom anywhere in a connected component can alter remote CIP
    // priorities. Propagate the invalid chemistry flag through that component.
    let mut stack: Vec<_> = bad
        .iter()
        .enumerate()
        .filter_map(|(i, &b)| b.then_some(i))
        .collect();
    while let Some(i) = stack.pop() {
        for &j in &adj[i] {
            if !bad[j] {
                bad[j] = true;
                stack.push(j);
            }
        }
    }
    let mut graph = builder.build();
    for i in 0..n {
        let symbol = mol.atoms[i].as_str();
        if !matches!(symbol, "C" | "Si" | "Ge" | "N" | "P" | "S" | "Se") {
            continue;
        }
        if !allow_implicit_h
            && adj[i].len() == 3
            && matches!(symbol, "C" | "Si" | "Ge")
            && adj[i].iter().all(|&j| bonds[&(i.min(j), i.max(j))] == 1)
        {
            report.centers.push(Center {
                atom: i,
                label: None,
                reason: "Missing fourth ligand: add H or enable virtual H.".into(),
                neighbors: adj[i].clone(),
                implicit_h: false,
            });
            continue;
        }
        if adj[i].len() == 3 && matches!(symbol, "S" | "Se" | "P") {
            report.centers.push(Center {
                atom: i,
                label: None,
                reason: "Lone-pair / hypervalent stereochemistry is not supported.".into(),
                neighbors: adj[i].clone(),
                implicit_h: false,
            });
            continue;
        }
        let four = adj[i].len() + hcounts[i] as usize == 4;
        if !four || hcounts[i] > 1 {
            continue;
        }
        if adj[i].iter().any(|&j| bonds[&(i.min(j), i.max(j))] != 1) {
            continue;
        }
        // Two identical terminal atoms are an unambiguous achiral case.
        let mut leaves = HashSet::new();
        let mut duplicate = hcounts[i] > 0 && !leaves.insert("H");
        for &j in &adj[i] {
            if adj[j].len() == 1 && hcounts[j] == 0 && !leaves.insert(&mol.atoms[j]) {
                duplicate = true;
            }
        }
        if duplicate {
            continue;
        }
        let mut row = Center {
            atom: i,
            label: None,
            reason: String::new(),
            neighbors: adj[i].clone(),
            implicit_h: hcounts[i] == 1,
        };
        if bad[i] {
            row.reason =
                "Invalid valence in this connected component; review connectivity and charge."
                    .into();
            report.centers.push(row);
            continue;
        }
        if symbol == "N" && (adj[i].len() != 4 || graph.atom(AtomIdx(i as u32)).charge != 1) {
            row.reason="Nitrogen requires four explicit bonds and a known +1 charge; pyramidal amines invert.".into();
            report.centers.push(row);
            continue;
        }
        let center = mol.pos[i].as_dvec3();
        let mut directions = Vec::new();
        let mut order: Vec<_> = adj[i].iter().map(|&j| j as u32).collect();
        for &j in &adj[i] {
            let d = mol.pos[j].as_dvec3() - center;
            if d.length() < 0.1 {
                row.reason = "Coincident atoms; geometry is undefined.".into();
                break;
            }
            directions.push(d.normalize());
        }
        if !row.reason.is_empty() {
            report.centers.push(row);
            continue;
        }
        if hcounts[i] == 1 {
            let v = -directions.iter().copied().sum::<DVec3>();
            if v.length() < 0.1 {
                row.reason = "Nearly planar geometry; implicit-H direction is undefined.".into();
                report.centers.push(row);
                continue;
            }
            directions.push(v.normalize());
            order.push(STEREO_H_SENTINEL);
        }
        if directions.len() != 4 {
            continue;
        }
        let volume = (directions[1] - directions[0])
            .dot((directions[2] - directions[0]).cross(directions[3] - directions[0]));
        if volume.abs() < 0.15 {
            row.reason = "Nearly planar or degenerate geometry; no stable R/S assignment.".into();
            report.centers.push(row);
            continue;
        }
        graph.set_chirality(
            AtomIdx(i as u32),
            if volume < 0.0 {
                Chirality::CounterClockwise
            } else {
                Chirality::Clockwise
            },
        );
        graph.set_stereo_neighbor_order(AtomIdx(i as u32), order);
        report.centers.push(row);
    }
    // Never take the engine's non-aromatic fallback after failed Kekulization:
    // that can change priorities while still producing plausible descriptors.
    if bonds.values().any(|&o| o == 4) && chematic_cip::prepare_kekule_form(&graph).is_err() {
        return Err("Aromatic connectivity could not be resolved. Review bond orders, protonation and missing atoms.".into());
    }
    let result = assign_cip_accurate_experimental(
        &graph,
        CipBudget {
            max_nodes: 30_000,
            max_depth: 64,
            max_expansions: 30_000,
        },
    )
    .map_err(|e| format!("CIP analysis failed: {e}"))?;
    for row in &mut report.centers {
        if !row.reason.is_empty() {
            continue;
        }
        if let Some((_, code)) = result
            .assignments
            .iter()
            .find(|(a, _)| a.0 as usize == row.atom)
        {
            row.label = Some(
                match code {
                    chematic_core::CipCode::R => "R",
                    chematic_core::CipCode::S => "S",
                    chematic_core::CipCode::LowerR => "r",
                    chematic_core::CipCode::LowerS => "s",
                    _ => "?",
                }
                .into(),
            );
            row.reason = if row.label.as_deref().is_some_and(|s| s == "r" || s == "s") {
                "Pseudoasymmetric center (lowercase CIP descriptor)."
            } else {
                "Assigned from the displayed 3D geometry using hierarchical CIP rules."
            }
            .into();
        } else {
            row.reason = match result
                .skipped
                .iter()
                .find(|(a, _)| a.0 as usize == row.atom)
                .map(|(_, r)| r)
            {
                Some(SkipReason::Tied) => {
                    "Ligands are equivalent or not distinguished by the supported CIP rules."
                }
                Some(SkipReason::BudgetExceeded) => {
                    "CIP complexity limit reached; no assignment was guessed."
                }
                Some(SkipReason::OracleUnstable) => {
                    "This phosphorus case is not reliably supported by the CIP engine."
                }
                Some(SkipReason::LonePairCenter) => "Lone-pair stereochemistry is not supported.",
                _ => "The CIP engine could not resolve this center.",
            }
            .into();
        }
    }
    report.double_bonds = super::ez::analyze(mol, &graph, &bonds, &adj, &hcounts, &bad);
    Ok(report)
}
