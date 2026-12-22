use super::*;
use crate::molecule_builder::{peptide, peptide_edit};
fn peptide(sequence: &str) -> Molecule {
    peptide::build(
        &peptide::Recipe {
            residues: peptide::parse_sequence(sequence).unwrap(),
            ..Default::default()
        },
        None,
    )
    .unwrap()
    .molecule
}
#[test]
fn chirality_standard_amino_acid_configurations_and_mirror() {
    let mol = peptide("ACDEFGHIKLMNPQRSTVWY");
    let report = analysis::analyze(&mol, true).unwrap();
    for res in &mol.topology.as_ref().unwrap().residues {
        let t = peptide_edit::template(&res.template).unwrap();
        let ca = peptide_edit::atom(&mol, res.id, "CA").unwrap();
        let got = report.centers.iter().find(|c| c.atom == ca);
        if t.amino_acid.one_letter() == 'G' {
            assert!(got.is_none());
            continue;
        }
        assert_eq!(
            got.and_then(|c| c.label.as_deref()),
            Some(if t.amino_acid.one_letter() == 'C' {
                "R"
            } else {
                "S"
            }),
            "{}: {:?}; issues {:?}",
            t.id,
            got,
            report.issues
        );
    }
    let mut mirrored = mol.clone();
    for p in &mut mirrored.pos {
        p.x = -p.x;
    }
    let mirror = analysis::analyze(&mirrored, true).unwrap();
    for c in report.centers.iter().filter(|c| c.label.is_some()) {
        let expected = match c.label.as_deref().unwrap() {
            "R" => "S",
            "S" => "R",
            "r" => "s",
            "s" => "r",
            _ => unreachable!(),
        };
        assert_eq!(
            mirror
                .centers
                .iter()
                .find(|m| m.atom == c.atom)
                .unwrap()
                .label
                .as_deref(),
            Some(expected)
        );
    }
}
#[test]
fn chirality_snapshot_invalidates_for_geometry_bonds_and_settings() {
    let mut m = peptide("A");
    let mut state = State::default();
    state.source = Some(Snapshot::new(&m, true));
    assert!(state.current(&m));
    state.implicit_h = false;
    assert!(!state.current(&m));
    state.implicit_h = true;
    m.pos[0].x += 0.01;
    assert!(!state.current(&m));
    state.source = Some(Snapshot::new(&m, true));
    m.topology.as_mut().unwrap().bonds.pop();
    assert!(!state.current(&m));
}

fn oracle_cases() -> Vec<(String, Molecule, std::collections::BTreeMap<usize, String>)> {
    use crate::molecule_builder::topology::{AtomInfo, Topology};
    let mut lines = include_str!("../../tests/fixtures/chirality/rdkit_reference.txt")
        .lines()
        .filter(|l| !l.starts_with('#'));
    let mut cases = vec![];
    while let Some(name) = lines.next() {
        let counts: Vec<usize> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let mut mol = Molecule::empty();
        let mut t = Topology::default();
        for i in 0..counts[0] {
            let f: Vec<_> = lines.next().unwrap().split_whitespace().collect();
            mol.atoms.push(f[0].into());
            mol.pos.push(Vec3::new(
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
            ));
            t.atoms.push(AtomInfo {
                id: i as u64 + 1,
                residue: None,
                name: String::new(),
                charge: Some(f[4].parse().unwrap()),
            });
        }
        for _ in 0..counts[1] {
            let b: Vec<_> = lines.next().unwrap().split_whitespace().collect();
            t.bonds.push((
                b[0].parse().unwrap(),
                b[1].parse().unwrap(),
                b[2].parse().unwrap(),
            ));
        }
        let mut expected = std::collections::BTreeMap::new();
        for _ in 0..counts[2] {
            let l: Vec<_> = lines.next().unwrap().split_whitespace().collect();
            expected.insert(l[0].parse().unwrap(), l[1].into());
        }
        t.elements = mol.atoms.clone();
        mol.topology = Some(t);
        mol.recompute_bonds(1.2, 2.5);
        cases.push((name.into(), mol, expected));
    }
    cases
}
#[test]
fn chirality_matches_independent_rdkit_3d_reference_cases() {
    for (name, mol, expected) in oracle_cases() {
        let report = analysis::analyze(&mol, true).unwrap();
        let got = report
            .centers
            .iter()
            .filter_map(|c| c.label.clone().map(|l| (c.atom, l)))
            .collect::<std::collections::BTreeMap<_, _>>();
        assert_eq!(got, expected, "{name}: {report:?}");
    }
}
#[test]
fn chirality_rotation_translation_permutation_and_missing_h_preserve_labels() {
    for (name, mol, expected) in oracle_cases() {
        let mut transformed = mol.clone();
        let rotation = Quat::from_rotation_y(1.234) * Quat::from_rotation_x(-0.567);
        for p in &mut transformed.pos {
            *p = rotation * (*p) + Vec3::new(40.0, -20.0, 5.0);
        }
        let got = analysis::analyze(&transformed, true)
            .unwrap()
            .centers
            .into_iter()
            .filter_map(|c| c.label.map(|l| (c.atom, l)))
            .collect::<std::collections::BTreeMap<_, _>>();
        assert_eq!(got, expected, "transformed {name}");
        // Reverse atom ordering as well as bond-record ordering.
        let mut permuted = mol.clone();
        let n = mol.atoms.len();
        permuted.atoms.reverse();
        permuted.pos.reverse();
        let t = permuted.topology.as_mut().unwrap();
        t.atoms.reverse();
        t.elements.reverse();
        for (a, b, _) in &mut t.bonds {
            *a = n - 1 - *a;
            *b = n - 1 - *b;
        }
        t.bonds.reverse();
        permuted.recompute_bonds(1.2, 2.5);
        let got = analysis::analyze(&permuted, true)
            .unwrap()
            .centers
            .into_iter()
            .filter_map(|c| c.label.map(|l| (n - 1 - c.atom, l)))
            .collect::<std::collections::BTreeMap<_, _>>();
        assert_eq!(got, expected, "permuted {name}");
        // Remove only H at carbon stereocenters. Their directions must follow
        // actual geometry, including D forms, rather than template handedness.
        let remove = mol
            .topology
            .as_ref()
            .unwrap()
            .bonds
            .iter()
            .filter_map(|&(a, b, _)| {
                if expected.contains_key(&a) && mol.atoms[a] == "C" && mol.atoms[b] == "H" {
                    Some(b)
                } else if expected.contains_key(&b) && mol.atoms[b] == "C" && mol.atoms[a] == "H" {
                    Some(a)
                } else {
                    None
                }
            })
            .collect();
        let mut missing = mol.clone();
        let mapping = peptide_edit::remove_atoms(&mut missing, &remove);
        let expected = expected
            .into_iter()
            .map(|(i, l)| (mapping[i].unwrap(), l))
            .collect::<std::collections::BTreeMap<_, _>>();
        let got = analysis::analyze(&missing, true)
            .unwrap()
            .centers
            .into_iter()
            .filter_map(|c| c.label.map(|l| (c.atom, l)))
            .collect::<std::collections::BTreeMap<_, _>>();
        assert_eq!(got, expected, "implicit H {name}");
    }
}
#[test]
fn chirality_planar_invalid_and_read_only() {
    let mut mol = peptide("A");
    let ca = peptide_edit::atom(&mol, 1, "CA").unwrap();
    let before = mol.clone();
    analysis::analyze(&mol, true).unwrap();
    assert_eq!(mol.pos, before.pos);
    assert_eq!(mol.topology, before.topology);
    for p in &mut mol.pos {
        p.z = 0.0;
    }
    let result = analysis::analyze(&mol, true).unwrap();
    assert!(result
        .centers
        .iter()
        .find(|c| c.atom == ca)
        .unwrap()
        .label
        .is_none());
    mol.pos[0].x = f32::NAN;
    assert!(analysis::analyze(&mol, true).is_err());
}

#[test]
fn chirality_all_embedded_forms_and_secondary_amino_acid_centers() {
    use crate::molecule_builder::amino_acids::{AminoAcid, TEMPLATES};
    for t in &TEMPLATES {
        let m = peptide::build(
            &peptide::Recipe {
                residues: vec![peptide::Residue {
                    amino: t.amino_acid,
                    side_chain: t.side_chain,
                }],
                termini: t.termini,
                ..Default::default()
            },
            None,
        )
        .unwrap()
        .molecule;
        let report = analysis::analyze(&m, true).unwrap();
        let ca = peptide_edit::atom(&m, 1, "CA").unwrap();
        let got = report
            .centers
            .iter()
            .find(|c| c.atom == ca)
            .and_then(|c| c.label.as_deref());
        let expected = match t.amino_acid {
            AminoAcid::Glycine => None,
            AminoAcid::Cysteine | AminoAcid::Selenocysteine => Some("R"),
            _ => Some("S"),
        };
        assert_eq!(got, expected, "{} {:?}", t.id, report.issues);
        if matches!(t.amino_acid, AminoAcid::Threonine | AminoAcid::Isoleucine) {
            let cb = peptide_edit::atom(&m, 1, "CB").unwrap();
            assert_eq!(
                report
                    .centers
                    .iter()
                    .find(|c| c.atom == cb)
                    .and_then(|c| c.label.as_deref()),
                Some(if t.amino_acid == AminoAcid::Threonine {
                    "R"
                } else {
                    "S"
                }),
                "{} beta",
                t.id
            );
        }
    }
}
#[test]
fn chirality_incomplete_residue_and_missing_h_disabled_are_not_assigned() {
    let mut m = peptide("AA");
    let ca = peptide_edit::atom(&m, 1, "CA").unwrap();
    let h = m
        .bonds
        .iter()
        .find_map(|&(a, b, _)| {
            if a == ca && m.atoms[b] == "H" {
                Some(b)
            } else if b == ca && m.atoms[a] == "H" {
                Some(a)
            } else {
                None
            }
        })
        .unwrap();
    let mapping = peptide_edit::remove_atoms(&mut m, &[h].into());
    let ca = mapping[ca].unwrap();
    let r = analysis::analyze(&m, false).unwrap();
    assert!(r
        .centers
        .iter()
        .find(|c| c.atom == ca)
        .unwrap()
        .label
        .is_none());
    assert_eq!(
        analysis::analyze(&m, true)
            .unwrap()
            .centers
            .iter()
            .find(|c| c.atom == ca)
            .unwrap()
            .label
            .as_deref(),
        Some("S")
    );
    let cb = peptide_edit::atom(&m, 2, "CB").unwrap();
    peptide_edit::remove_atoms(&mut m, &[cb].into());
    let r = analysis::analyze(&m, true).unwrap();
    assert!(r.centers.iter().all(|c| c.label.is_none()));
    assert!(r.issues.iter().any(|s| s.contains("missing heavy atoms")));
}
#[test]
fn chirality_xyz_assignments_are_marked_inferred() {
    let mut m = peptide("A");
    m.topology = None;
    let report = analysis::analyze(&m, true).unwrap();
    assert!(report.inferred_bonds > 0);
    assert!(
        report
            .centers
            .iter()
            .any(|c| c.label.as_deref() == Some("S")),
        "{report:?}"
    );
}
#[test]
fn chirality_worker_result_is_stale_after_a_structure_edit() {
    let mut m = peptide("A");
    let mut state = State::default();
    state.start(&m);
    m.pos[0].x += 0.1;
    let until = std::time::Instant::now() + std::time::Duration::from_secs(10);
    while state.job.is_some() && std::time::Instant::now() < until {
        state.poll();
        std::thread::sleep(std::time::Duration::from_millis(1));
    }
    assert!(state.job.is_none());
    assert!(state.report.is_some());
    assert!(!state.current(&m));
}
#[test]
fn chirality_window_renders_report_without_mutating_the_molecule() {
    let ctx = egui::Context::default();
    let m = peptide("AT");
    let before = m.clone();
    let mut state = State {
        open: true,
        source: Some(Snapshot::new(&m, true)),
        report: Some(analysis::analyze(&m, true).unwrap()),
        ..Default::default()
    };
    state.selected = state
        .report
        .as_ref()
        .unwrap()
        .centers
        .first()
        .map(|c| c.atom);
    let mut zmat = crate::molecule_builder::builder_ui::ZMatrixBuilderState::default();
    let mut cam = crate::camera::OrbitCamera::default();
    let mut rect = None;
    for _ in 0..3 {
        let mut out = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1280.0, 720.0),
                )),
                ..Default::default()
            },
            |ui| {
                rect = window(ui.ctx(), &mut state, &m, &mut zmat, &mut cam);
            },
        );
        out.textures_delta.clear();
    }
    assert!(rect.unwrap().bottom() <= 720.0);
    assert_eq!(m.pos, before.pos);
    assert_eq!(m.topology, before.topology);
}

#[test]
fn chirality_reference_corpus_includes_both_pseudoasymmetric_descriptors() {
    let cases = oracle_cases();
    assert_eq!(cases.len(), 20);
    assert!(cases.iter().any(|(_, _, e)| e.values().any(|l| l == "r")));
    assert!(cases.iter().any(|(_, _, e)| e.values().any(|l| l == "s")));
}

fn alkene(z: bool) -> Molecule {
    use crate::molecule_builder::topology::{AtomInfo, Topology};
    let mut m = Molecule::empty();
    m.atoms = ["C", "C", "F", "Cl"].map(str::to_owned).to_vec();
    m.pos = vec![
        Vec3::ZERO,
        Vec3::new(1.34, 0., 0.),
        Vec3::new(-0.6, 1.1, 0.),
        Vec3::new(1.94, if z { 1.1 } else { -1.1 }, 0.),
    ];
    m.topology = Some(Topology {
        elements: m.atoms.clone(),
        atoms: (0..4)
            .map(|i| AtomInfo {
                id: i + 1,
                residue: None,
                name: String::new(),
                charge: Some(0),
            })
            .collect(),
        residues: vec![],
        bonds: vec![(0, 1, 2), (0, 2, 1), (1, 3, 1)],
    });
    m.recompute_bonds(1.2, 2.5);
    m
}
#[test]
fn stereochemistry_ez_geometry_and_invariance() {
    for (z, label) in [(true, "Z"), (false, "E")] {
        let mut m = alkene(z);
        assert_eq!(
            analysis::analyze(&m, true).unwrap().double_bonds[0]
                .label
                .as_deref(),
            Some(label)
        );
        for p in &mut m.pos {
            *p = Quat::from_rotation_y(1.3) * Vec3::new(-p.x, p.y, p.z) + Vec3::splat(5.0);
        }
        assert_eq!(
            analysis::analyze(&m, true).unwrap().double_bonds[0]
                .label
                .as_deref(),
            Some(label)
        );
    }
    let mut m = alkene(true);
    m.pos[3] = Vec3::new(1.94, 0., 1.1);
    assert!(analysis::analyze(&m, true).unwrap().double_bonds[0]
        .label
        .is_none());
    assert!(analysis::analyze(&m, false).unwrap().double_bonds[0]
        .label
        .is_none());
}
#[test]
fn stereochemistry_reference_detects_changes_and_rejects_remapping() {
    let m = alkene(true);
    let after = alkene(false);
    let a = analysis::analyze(&m, true).unwrap();
    let b = analysis::analyze(&after, true).unwrap();
    assert_eq!(comparison::changes(&a, &b)[0].1, "Z → E");
    assert!(comparison::compatible(
        &Snapshot::new(&m, true),
        &Snapshot::new(&after, true)
    ));
    let mut edited = Snapshot::new(&after, true);
    edited.atoms.swap(2, 3);
    assert!(!comparison::compatible(&Snapshot::new(&m, true), &edited));
    let mut state = State::default();
    state.show_labels = true;
    state.source = Some(Snapshot::new(&m, true));
    state.report = Some(a);
    assert_eq!(state.labels(&m)[0].1, "Z");
    assert!(state.labels(&after).is_empty());
    let original = peptide("A");
    let mut mirror = original.clone();
    for p in &mut mirror.pos {
        p.x = -p.x;
    }
    let changes = comparison::changes(
        &analysis::analyze(&original, true).unwrap(),
        &analysis::analyze(&mirror, true).unwrap(),
    );
    assert!(changes.iter().any(|(_, c)| c == "S → R"));
}

#[test]
fn stereochemistry_ez_matches_independent_rdkit_reference() {
    use crate::molecule_builder::topology::{AtomInfo, Topology};
    #[derive(serde::Deserialize)]
    struct Corpus {
        cases: Vec<Case>,
    }
    #[derive(serde::Deserialize)]
    struct Case {
        smiles: String,
        atoms: Vec<String>,
        positions: Vec<[f32; 3]>,
        charges: Vec<i8>,
        bonds: Vec<(usize, usize, u8)>,
        expected: Vec<(usize, usize, String)>,
    }
    let corpus: Corpus =
        serde_json_for_test(include_str!("../../tests/fixtures/chirality/rdkit_ez.json"));
    for case in corpus.cases {
        let mut mol = Molecule::empty();
        mol.atoms = case.atoms;
        mol.pos = case.positions.into_iter().map(Vec3::from_array).collect();
        mol.topology = Some(Topology {
            elements: mol.atoms.clone(),
            atoms: case
                .charges
                .into_iter()
                .enumerate()
                .map(|(i, c)| AtomInfo {
                    id: i as u64 + 1,
                    residue: None,
                    name: String::new(),
                    charge: Some(c),
                })
                .collect(),
            residues: vec![],
            bonds: case.bonds,
        });
        mol.recompute_bonds(1.2, 2.5);
        for implicit in [false, true] {
            let mut input = mol.clone();
            if implicit {
                let ids = input
                    .atoms
                    .iter()
                    .enumerate()
                    .filter(|(_, a)| *a == "H")
                    .map(|(i, _)| i)
                    .collect();
                peptide_edit::remove_atoms(&mut input, &ids);
            }
            let r = analysis::analyze(&input, implicit).unwrap();
            let mut found: Vec<_> = r
                .double_bonds
                .into_iter()
                .filter_map(|b| b.label.map(|l| (b.atoms[0], b.atoms[1], l)))
                .collect();
            found.sort();
            let mut expected = case.expected.clone();
            for (a, b, _) in &mut expected {
                if *a > *b {
                    std::mem::swap(a, b);
                }
            }
            expected.sort();
            assert_eq!(found, expected, "{} virtual H {implicit}", case.smiles);
        }
    }
}
fn serde_json_for_test<T: serde::de::DeserializeOwned>(text: &str) -> T {
    serde_json::from_str(text).unwrap()
}

#[test]
fn stereochemistry_watch_debounces_and_tracks_unresolved_geometry() {
    let mut m = alkene(true);
    let report = analysis::analyze(&m, true).unwrap();
    let mut state = State::default();
    state.watch = true;
    state.source = Some(Snapshot::new(&m, true));
    state.report = Some(report.clone());
    state.update(&m);
    assert!(state.pending.is_none());
    m.pos[3] = Vec3::new(1.94, 0., 1.1);
    state.update(&m);
    assert!(state.pending.is_some());
    assert!(state.job.is_none());
    let snapshot = state.pending.as_ref().unwrap().0.clone();
    state.pending = Some((
        snapshot,
        std::time::Instant::now() - std::time::Duration::from_secs(1),
    ));
    state.update(&m);
    assert!(state.job.is_some());
    let (source, result) = state.job.take().unwrap().join().unwrap();
    assert!(source.matches(&m, true));
    let changes = comparison::changes(&report, &result.unwrap());
    assert_eq!(changes[0].1, "Z → Unresolved");
}
