use super::*;
#[test]
fn smiles_rejects_unsupported_and_invalid_input() {
    for input in [
        "",
        "C1CC",
        "C(C)(C)(C)(C)C",
        "[13CH4]",
        "*CC",
        "CC.O",
        "[CH3]",
        "CCO name",
    ] {
        assert!(generate::generate(input, 42).is_err(), "accepted {input}");
    }
}
#[test]
fn smiles_generates_explicit_hydrogens_charges_and_bonds() {
    for (input, count, charge) in [
        ("CCO", 9, 0),
        ("c1ccccc1", 12, 0),
        ("C[NH3+]", 8, 1),
        ("CC(=O)Oc1ccccc1C(=O)O", 21, 0),
    ] {
        let g = generate::generate(input, 42).unwrap_or_else(|e| panic!("{input}: {e}"));
        assert_eq!(g.molecule.atoms.len(), count, "{input}");
        assert_eq!(g.charge, charge);
        assert!(g
            .molecule
            .topology
            .as_ref()
            .unwrap()
            .valid_for(&g.molecule.atoms));
        assert!(g.molecule.pos.iter().all(|p| p.is_finite()));
        if input.starts_with('c') {
            assert_eq!(
                g.molecule
                    .topology
                    .as_ref()
                    .unwrap()
                    .bonds
                    .iter()
                    .filter(|b| b.2 == 4)
                    .count(),
                6
            );
        }
    }
}
#[test]
fn smiles_stale_preview_does_not_match_edited_input() {
    let mut state = State::default();
    state.input = "CCO".into();
    state.source = Some(("CCO".into(), 42));
    assert!(state.current());
    state.seed = 43;
    assert!(!state.current());
    state.seed = 42;
    state.input = "CCN".into();
    assert!(!state.current());
}
#[test]
fn smiles_declared_stereochemistry_survives_generation() {
    for (input, label) in [
        ("N[C@@H](C)C(=O)O", "S"),
        ("N[C@H](C)C(=O)O", "R"),
        ("C/C=C/C", "E"),
        ("C/C=C\\C", "Z"),
    ] {
        let g = generate::generate(input, 42).unwrap_or_else(|e| panic!("{input}: {e}"));
        let r = crate::chirality::analysis::analyze(&g.molecule, false).unwrap();
        assert_eq!(r.inferred_bonds, 0);
        assert!(
            r.centers.iter().any(|c| c.label.as_deref() == Some(label))
                || r.double_bonds
                    .iter()
                    .any(|b| b.label.as_deref() == Some(label)),
            "{input}: {r:?}"
        );
    }
}
#[test]
fn smiles_append_preserves_host_and_targets_only_new_atoms() {
    let host = generate::generate("CCO", 42).unwrap().molecule;
    let g = generate::generate("C[NH3+]", 42).unwrap();
    let before = host.clone();
    let n = host.atoms.len();
    let build = generate::append(&host, &g).unwrap();
    assert_eq!(host.pos, before.pos);
    assert_eq!(&build.molecule.pos[..n], &host.pos);
    assert_eq!(
        build.moving,
        (n..build.molecule.atoms.len()).collect::<Vec<_>>()
    );
    assert!(build
        .molecule
        .topology
        .as_ref()
        .unwrap()
        .valid_for(&build.molecule.atoms));
    assert_eq!(build.molecule.topology.as_ref().unwrap().charge(), Some(1));
    assert!(build
        .molecule
        .topology
        .as_ref()
        .unwrap()
        .bonds
        .iter()
        .all(|&(a, b, _)| (a < n) == (b < n)));
    assert!(build.picks.iter().all(|&i| i >= n));
    let mut zmat = ZMatrixBuilderState::default();
    let mut editor = EditorRotateState::default();
    let mut settings = MolSettings::default();
    let mut traj = TrajectoryState::default();
    let mut mol = host;
    assert!(builder_ui::insert_smiles(
        build,
        &mut editor,
        &mut zmat,
        &mut mol,
        &mut settings,
        &mut traj
    )
    .unwrap()
    .happened());
    assert_eq!(zmat.history.depth(), 1);
    assert!(zmat
        .placed_editor
        .moving
        .as_ref()
        .unwrap()
        .iter()
        .all(|&i| i >= n));
}
#[test]
fn smiles_window_preview_is_read_only() {
    let ctx = egui::Context::default();
    let mut zmat = ZMatrixBuilderState::default();
    zmat.smiles.open = true;
    zmat.smiles.input = "CCO".into();
    zmat.smiles.source = Some(("CCO".into(), 42));
    zmat.smiles.result = Some(generate::generate("CCO", 42).unwrap());
    let mut mol = Molecule::empty();
    let mut editor = EditorRotateState::default();
    let mut settings = MolSettings::default();
    let mut traj = TrajectoryState::default();
    for _ in 0..3 {
        let mut output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1280.0, 720.0),
                )),
                ..Default::default()
            },
            |ui| {
                let (rect, change) = window(
                    ui.ctx(),
                    &mut zmat,
                    &mut editor,
                    &mut mol,
                    &mut settings,
                    &mut traj,
                );
                assert!(rect.is_some());
                assert!(!change.happened());
            },
        );
        output.textures_delta.clear();
    }
    assert!(mol.atoms.is_empty());
    assert_eq!(zmat.history.depth(), 0);
}
