//! E/Z perception uses chematic's hierarchical substituent ranker, not an
//! atomic-number-only approximation. Coordinates determine the relative sides.
use super::analysis::DoubleBond;
use crate::molecule::Molecule;
use chematic_cip::{CipBudget, SubstituentRanker};
use chematic_core::AtomIdx;
use std::{cmp::Ordering, collections::BTreeMap};

pub(super) fn analyze(
    mol: &Molecule,
    graph: &chematic_core::Molecule,
    bonds: &BTreeMap<(usize, usize), u8>,
    adj: &[Vec<usize>],
    hydrogens: &[u8],
    bad: &[bool],
) -> Vec<DoubleBond> {
    let ranker = SubstituentRanker::new(
        graph,
        CipBudget {
            max_nodes: 30_000,
            max_depth: 64,
            max_expansions: 30_000,
        },
    );
    let mut rows = Vec::new();
    for (&(a, b), &order) in bonds {
        if order != 2 {
            continue;
        }
        // Heteroatom lone-pair and cumulene stereo need separate models.
        if mol.atoms[a] != "C" || mol.atoms[b] != "C" {
            continue;
        }
        let mut row = DoubleBond {
            atoms: [a, b],
            label: None,
            reason: String::new(),
        };
        let mut chosen = Vec::new();
        let mut equivalent = false;
        for (center, other) in [(a, b), (b, a)] {
            let ligands: Vec<_> = adj[center]
                .iter()
                .copied()
                .filter(|&j| j != other)
                .collect();
            if ligands.len() + hydrogens[center] as usize != 2
                || ligands
                    .iter()
                    .any(|&j| bonds[&(center.min(j), center.max(j))] != 1)
            {
                row.reason = "Incomplete or unsupported double-bond coordination.".into();
                break;
            }
            if hydrogens[center] == 2 {
                equivalent = true;
                break;
            }
            let high = if ligands.len() == 1 {
                if mol.atoms[ligands[0]] == "H" {
                    equivalent = true;
                    break;
                }
                // All supported explicit elements outrank the virtual protium.
                ligands[0]
            } else {
                // An exact terminal duplicate is certainly non-stereogenic.
                if ligands
                    .iter()
                    .all(|&j| adj[j].len() == 1 && hydrogens[j] == 0)
                    && graph.atom(AtomIdx(ligands[0] as u32)).element
                        == graph.atom(AtomIdx(ligands[1] as u32)).element
                {
                    equivalent = true;
                    break;
                }
                match ranker.compare(
                    graph,
                    AtomIdx(center as u32),
                    AtomIdx(ligands[0] as u32),
                    AtomIdx(ligands[1] as u32),
                ) {
                    Ok(Some(Ordering::Greater)) => ligands[0],
                    Ok(Some(Ordering::Less)) => ligands[1],
                    Ok(_) => {
                        row.reason = "Equivalent ligands or priorities unresolved by the supported CIP rules.".into();
                        break;
                    }
                    Err(_) => {
                        row.reason = "CIP ranking limit reached; no E/Z assignment guessed.".into();
                        break;
                    }
                }
            };
            chosen.push(high);
        }
        if equivalent {
            continue;
        }
        if bad[a] || bad[b] {
            row.reason = "Incomplete or invalid chemistry in this component.".into();
        }
        if row.reason.is_empty() && chosen.len() == 2 {
            let axis = (mol.pos[b] - mol.pos[a]).as_dvec3();
            if axis.length() < 0.1 {
                row.reason = "Coincident double-bond atoms.".into();
            } else {
                let axis = axis.normalize();
                // Two explicit ligands at one sp2 carbon must project to
                // opposite sides; do not label a collapsed/invalid geometry.
                let invalid_end = [(a, b), (b, a)].iter().any(|&(c, other)| {
                    let vectors: Vec<_> = adj[c]
                        .iter()
                        .filter(|&&j| j != other)
                        .map(|&j| {
                            let v = (mol.pos[j] - mol.pos[c]).as_dvec3();
                            v - axis * v.dot(axis)
                        })
                        .collect();
                    vectors.iter().any(|v| v.length() < 0.1)
                        || (vectors.len() == 2
                            && vectors[0].normalize().dot(vectors[1].normalize()) > -0.95)
                });
                if invalid_end {
                    row.reason =
                        "Nonplanar or collapsed alkene coordination; E/Z is ambiguous.".into();
                    rows.push(row);
                    continue;
                }
                let projected: Vec<_> = [a, b]
                    .iter()
                    .zip(&chosen)
                    .map(|(&c, &j)| {
                        let v = (mol.pos[j] - mol.pos[c]).as_dvec3();
                        v - axis * v.dot(axis)
                    })
                    .collect();
                if projected.iter().any(|v| v.length() < 0.1) {
                    row.reason =
                        "A ligand lies on the double-bond axis; geometry is ambiguous.".into();
                } else {
                    let cosine = projected[0].normalize().dot(projected[1].normalize());
                    if cosine.abs() < 0.95 {
                        row.reason = "Twisted double bond; no stable planar E/Z assignment.".into();
                    } else {
                        row.label = Some(if cosine > 0.0 { "Z" } else { "E" }.into());
                        row.reason = format!(
                            "Highest-priority groups: {}{} and {}{}; assigned from 3D geometry.",
                            mol.atoms[chosen[0]],
                            chosen[0] + 1,
                            mol.atoms[chosen[1]],
                            chosen[1] + 1
                        );
                    }
                }
            }
        }
        rows.push(row);
    }
    rows
}
