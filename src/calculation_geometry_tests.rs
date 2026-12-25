use super::*;
use crate::conformer::{constraints::Constraint, ConformerSettings, SearchEngine, Thoroughness};
use crate::molecule_builder::{
    builder_ui::{EditorRotateState, ZMatrixBuilderState},
    history::BuilderStep,
    topology::Topology,
    zmat2xyz::xyz_to_zmat,
};
use crate::optimizer::constrained::ConstraintCoordinate;
use bevy::prelude::Vec3;
use std::sync::atomic::AtomicBool;

fn water() -> Molecule {
    Molecule::from_xyz("5\n\nX 0 0 0\nO 0 0 0\nH 1.1 0 0\nXx 3 0 0\nH -0.2 1.05 0\n")
}

#[test]
fn low_level_real_atom_guard_rejects_every_dummy_spelling() {
    assert!(ensure_real_atoms(&["H".to_string()]).is_ok());
    assert!(ensure_real_atoms(&["h".to_string()]).is_ok());
    assert!(ensure_real_atoms(&["Energy".to_string()]).is_err());
    assert!(ensure_real_atoms(&[]).is_err());
    for symbol in ["X", "x", " Xx ", "xx"] {
        let error = ensure_real_atoms(&[symbol.to_string()]).unwrap_err();
        assert!(error.contains("Dummy"), "{symbol}: {error}");
    }
}

#[test]
fn dummy_removal_preserves_real_coordinates_and_explicit_chemistry() {
    let mut mol = water();
    let mut topology = Topology::from_molecule(&mol);
    topology.bonds = vec![(1, 2, 1), (1, 4, 1), (0, 1, 1)];
    for atom in &mut topology.atoms {
        atom.charge = Some(0);
    }
    mol.topology = Some(topology);
    let (real, mapping) = prepare(&mol).unwrap();
    assert_eq!(mapping, [None, Some(0), Some(1), None, Some(2)]);
    assert_eq!(real.atoms, ["O", "H", "H"]);
    assert_eq!(real.pos, [mol.pos[1], mol.pos[2], mol.pos[4]]);
    let topology = real.topology.unwrap();
    assert!(topology.valid_for(&real.atoms));
    assert_eq!(topology.bonds, [(0, 1, 1), (0, 2, 1)]);
    assert_eq!(
        topology.atoms.iter().map(|a| a.id).collect::<Vec<_>>(),
        [2, 3, 5]
    );
    assert_eq!(topology.charge(), Some(0));
}

#[test]
fn removal_updates_display_indices_and_has_an_undo_snapshot() {
    let ctx = egui::Context::default();
    let mut mol = water();
    let original = mol.clone();
    let mut builder = ZMatrixBuilderState::default();
    builder.zmat = xyz_to_zmat(&mol.atoms, &mol.pos);
    builder.selection.sync(&mol);
    builder.selection.frozen.insert(4);
    builder.selection.hidden.insert(2);
    let mut editor = EditorRotateState::default();
    let mut settings = crate::settings::MolSettings::default();
    let mut traj = crate::trajectory::TrajectoryState::default();
    let mut history = crate::structure_history::StructureHistory::detached();
    let mut conformer = crate::conformer::ConformerRun::default();
    conformer.settings.constraints = vec![Constraint {
        coordinate: ConstraintCoordinate::Bond([1, 4]),
        value: 2.0,
    }];
    conformer.trail.active = vec![crate::conformer::afir::ActiveBond { a: 1, b: 2 }];
    prepare_display(&ctx, &mut mol).unwrap();
    assert_eq!(mol.atoms, ["O", "H", "H"]);
    assert!(finish_display_removal(
        &ctx,
        &mol,
        &mut builder,
        &mut editor,
        &mut settings,
        &mut traj,
        &mut history,
        &mut conformer
    ));
    assert_eq!(builder.selection.frozen, [2].into());
    assert_eq!(builder.selection.hidden, [1].into());
    assert_eq!(
        conformer.settings.constraints[0].coordinate,
        ConstraintCoordinate::Bond([0, 2])
    );
    assert_eq!(
        conformer.trail.active[0],
        crate::conformer::afir::ActiveBond { a: 0, b: 1 }
    );
    assert!(builder.skip_next_sync);
    let before = builder
        .history
        .undo(BuilderStep {
            name: String::new(),
            atoms: mol.atoms.clone(),
            pos: mol.pos.clone(),
            topology: mol.topology.clone(),
            zmat: builder.zmat.clone(),
        })
        .unwrap();
    assert_eq!(before.atoms, original.atoms);
    assert_eq!(before.pos, original.pos);
    assert!(!finish_display_removal(
        &ctx,
        &mol,
        &mut builder,
        &mut editor,
        &mut settings,
        &mut traj,
        &mut history,
        &mut conformer
    ));
}

#[test]
fn malformed_and_all_dummy_inputs_are_rejected_before_editing() {
    let ctx = egui::Context::default();
    let mut mol = Molecule::from_xyz("1\n\nX 0 0 0\n");
    assert!(prepare_display(&ctx, &mut mol)
        .unwrap_err()
        .contains("no real atoms"));
    assert_eq!(mol.atoms, ["X"]);
    mol = water();
    mol.pos.pop();
    assert!(prepare(&mol).is_err());
    assert!(real_coordinates(&["C".into()], &[0.0, 0.0]).is_err());
    let (atoms, positions) = real_coordinates(
        &["X".into(), "C".into()],
        &[0.0, 0.0, 0.0, 1.234567890123, 2.0, 3.0],
    )
    .unwrap();
    assert_eq!(atoms, ["C"]);
    assert_eq!(positions, [1.234567890123, 2.0, 3.0]);
}

#[test]
fn ferrocene_cleanup_and_search_explain_the_same_dreiding_limitation() {
    let mol = Molecule::from_xyz(include_str!("../tests/fixtures/ferrocene_builder.xyz"));
    let cleanup = crate::molecule_builder::cleanup::relax(
        &mol,
        &crate::molecule_builder::selection::Selection::default(),
        crate::molecule_builder::cleanup::Scope::Whole,
        &AtomicBool::new(false),
    )
    .err()
    .unwrap()
    .to_string();
    let search = crate::conformer::search(&mol, ConformerSettings::default())
        .unwrap_err()
        .to_string();
    for text in [&cleanup, &search] {
        for needed in [
            "DREIDING cannot handle",
            "Quantum Chemistry",
            "xTB",
            "geometry optimization",
            "total charge",
            "spin multiplicity",
            "valence electrons not defined for element Fe",
        ] {
            assert!(text.contains(needed), "Missing {needed}: {text}");
        }
        assert!(!text.contains("not a recognised element"));
    }
    assert_eq!(cleanup, search);
}

#[test]
fn unsupported_other_elements_get_the_same_guidance() {
    let mol = Molecule::from_xyz("2\n\nLi 0 0 0\nF 1.564 0 0\n");
    let text = crate::conformer::search(&mol, ConformerSettings::default())
        .unwrap_err()
        .to_string();
    assert!(
        text.contains("xTB") && text.contains("spin multiplicity"),
        "{text}"
    );
}

#[test]
fn organic_conformer_search_works_with_interleaved_dummies() {
    let mut mol = Molecule::from_xyz("14\n\nC -1.92 0.26 0\nC -0.64 -0.57 0\nC 0.64 0.26 0\nC 1.92 -0.57 0\nH -2.82 -0.36 0\nH -1.96 0.9 0.89\nH -1.96 0.9 -0.89\nH -0.62 -1.22 0.89\nH -0.62 -1.22 -0.89\nH 0.62 0.91 0.89\nH 0.62 0.91 -0.89\nH 2.82 0.05 0\nH 1.96 -1.21 0.89\nH 1.96 -1.21 -0.89\n");
    mol.atoms.insert(0, "X".into());
    mol.pos.insert(0, Vec3::ZERO);
    mol.atoms.insert(4, "Xx".into());
    mol.pos.insert(4, Vec3::ZERO);
    mol.topology = None;
    mol.recompute_bonds(1.2, 2.5);
    let outcome = crate::conformer::search(
        &mol,
        ConformerSettings {
            thoroughness: Thoroughness::Quick,
            reproducible: true,
            ncore: 1,
            engine: SearchEngine::Dreiding,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(outcome.atoms.len(), 14);
    assert!(!outcome.atoms.iter().any(|a| crate::molecule::is_dummy(a)));
    assert!(!outcome.conformers.is_empty());
    assert!(outcome
        .conformers
        .iter()
        .all(|c| c.positions_angstrom.len() == 42));
}

#[test]
fn dummy_constraint_is_rejected_instead_of_becoming_a_different_atom() {
    let mol = water();
    let error = crate::conformer::search(
        &mol,
        ConformerSettings {
            constraints: vec![Constraint {
                coordinate: ConstraintCoordinate::Bond([0, 2]),
                value: 2.0,
            }],
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(matches!(
        error,
        crate::conformer::ConformerError::Constraints(_)
    ));
    assert!(error.to_string().contains("dummy atom"));
}

#[test]
fn strict_xyz_input_rejects_partial_nonfinite_dummy_and_extra_frames() {
    let (atoms, positions) = real_xyz_input("2\ncomment\nH 0 0 0\nHe 1 2 3\n").unwrap();
    assert_eq!(atoms, ["H", "He"]);
    assert_eq!(positions, [0.0, 0.0, 0.0, 1.0, 2.0, 3.0]);
    // Headerless input and an omitted counted comment remain supported.
    assert_eq!(real_xyz_input("H 0 0 0\n").unwrap().0, ["H"]);
    assert_eq!(real_xyz_input("1\nH 0 0 0\n").unwrap().0, ["H"]);
    // Element matching is case-insensitive, and the returned symbols are the
    // canonical spellings used for both submission and later result checks.
    assert_eq!(real_xyz_input("1\n\nh 0 0 0\n").unwrap().0, ["H"]);
    assert_eq!(
        real_xyz_input_with_atoms("1\n\nh 0 0 0\n", &["H".to_string()])
            .unwrap()
            .0,
        ["H"]
    );

    for input in [
        "",
        "2\n\nH 0 0 0\n",
        "1\n\nH NaN 0 0\n",
        "1\n\nX 0 0 0\n",
        "1\n\nEnergy 0 0 0\n",
        "1\n\nHh 0 0 0\n",
        "1\n\nH 0 0 0\n1\n\nH 1 0 0\n",
    ] {
        assert!(real_xyz_input(input).is_err(), "accepted invalid XYZ: {input:?}");
    }
    let error = real_xyz_input_with_atoms("1\n\nH 0 0 0\n", &["He".to_string()])
        .unwrap_err();
    assert!(error.contains("mismatch"), "{error}");
}

#[cfg(unix)]
#[test]
fn external_xyz_entry_points_reject_before_io_or_engine_launch() {
    use std::os::unix::fs::PermissionsExt;
    use std::sync::Mutex;

    let root = std::env::temp_dir().join(format!(
        "beavyr-strict-xyz-boundary-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).unwrap();
    let marker = root.join("engine-launched");
    let binary = root.join("fake-engine");
    std::fs::write(
        &binary,
        format!("#!/bin/sh\nprintf launched > '{}'\nexit 0\n", marker.display()),
    )
    .unwrap();
    std::fs::set_permissions(&binary, std::fs::Permissions::from_mode(0o700)).unwrap();

    for (index, (input, atoms)) in [
        ("2\n\nH 0 0 0\n", vec!["H".to_string(), "H".to_string()]),
        ("1\n\nX 0 0 0\n", vec!["X".to_string()]),
        ("1\n\nH NaN 0 0\n", vec!["H".to_string()]),
        ("1\n\nEnergy 0 0 0\n", vec!["Energy".to_string()]),
    ]
    .into_iter()
    .enumerate()
    {
        let hess_dir = root.join(format!("hess-{index}"));
        let result = crate::qchem_interfaces::xtb_freq::run_hess_cancellable(
            crate::qchem_interfaces::program::QcProgram::Xtb,
            &binary,
            &hess_dir,
            input,
            &atoms,
            0,
            0,
            1,
            false,
            &crate::qchem_interfaces::method::MethodConfig::default(),
            &AtomicBool::new(false),
            &Mutex::new(None),
        );
        assert!(result.is_err(), " Hessian accepted {input:?}");
        assert!(!hess_dir.exists(), "Hessian created {hess_dir:?}");
        assert!(!marker.exists(), "Hessian launched the engine for {input:?}");

        let opt_dir = root.join(format!("opt-{index}"));
        let result = crate::qchem_interfaces::xtb_optimize::run_optimize_cancellable(
            crate::qchem_interfaces::program::QcProgram::Xtb,
            &binary,
            &opt_dir,
            input,
            0,
            0,
            1,
            &crate::qchem_interfaces::method::MethodConfig::default(),
            &AtomicBool::new(false),
            &Mutex::new(None),
        );
        assert!(result.is_err(), "optimization accepted {input:?}");
        assert!(!opt_dir.exists(), "optimization created {opt_dir:?}");
        assert!(!marker.exists(), "optimization launched the engine for {input:?}");
    }

    let mismatch_dir = root.join("mismatch");
    let result = crate::qchem_interfaces::xtb_freq::run_hess_cancellable(
        crate::qchem_interfaces::program::QcProgram::Xtb,
        &binary,
        &mismatch_dir,
        "1\n\nH 0 0 0\n",
        &["He".to_string()],
        0,
        0,
        1,
        false,
        &crate::qchem_interfaces::method::MethodConfig::default(),
        &AtomicBool::new(false),
        &Mutex::new(None),
    );
    assert!(result.is_err());
    assert!(!mismatch_dir.exists());
    assert!(!marker.exists());
    let _ = std::fs::remove_dir_all(&root);
}

#[cfg(unix)]
#[test]
fn external_engines_receive_the_canonical_frame_that_was_validated() {
    use std::os::unix::fs::PermissionsExt;
    use std::sync::Mutex;

    let root = std::env::temp_dir().join(format!(
        "beavyr-canonical-engine-input-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).unwrap();
    let binary = root.join("fake-engine");
    std::fs::write(
        &binary,
        "#!/bin/sh\ncp input.xyz submitted.xyz\nexit 9\n",
    )
    .unwrap();
    std::fs::set_permissions(&binary, std::fs::Permissions::from_mode(0o700)).unwrap();

    for (index, input) in ["h 0 0 0\n", "1\nh 0 0 0\n"].into_iter().enumerate() {
        let opt_dir = root.join(format!("opt-{index}"));
        let result = crate::qchem_interfaces::xtb_optimize::run_optimize_cancellable(
            crate::qchem_interfaces::program::QcProgram::Xtb,
            &binary,
            &opt_dir,
            input,
            0,
            0,
            1,
            &crate::qchem_interfaces::method::MethodConfig::default(),
            &AtomicBool::new(false),
            &Mutex::new(None),
        );
        assert!(result.is_err(), "the fake engine must stop after capturing input");
        let submitted = std::fs::read_to_string(opt_dir.join("submitted.xyz")).unwrap();
        assert!(submitted.starts_with("1\n\n"), "{submitted:?}");
        assert!(submitted.contains("H "), "{submitted:?}");
        assert!(!submitted.contains("h "), "{submitted:?}");
        assert_eq!(real_xyz_input(&submitted).unwrap().0, ["H"]);

        let hess_dir = root.join(format!("hess-{index}"));
        let result = crate::qchem_interfaces::xtb_freq::run_hess_cancellable(
            crate::qchem_interfaces::program::QcProgram::Xtb,
            &binary,
            &hess_dir,
            input,
            &["H".to_string()],
            0,
            0,
            1,
            false,
            &crate::qchem_interfaces::method::MethodConfig::default(),
            &AtomicBool::new(false),
            &Mutex::new(None),
        );
        assert!(result.is_err(), "the fake engine must stop after capturing input");
        let submitted = std::fs::read_to_string(hess_dir.join("submitted.xyz")).unwrap();
        assert!(submitted.starts_with("1\n\n"), "{submitted:?}");
        assert_eq!(real_xyz_input(&submitted).unwrap().0, ["H"]);
    }
    let _ = std::fs::remove_dir_all(&root);
}
