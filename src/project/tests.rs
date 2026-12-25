use super::*;

pub(super) fn world() -> World {
    let mut world = World::new();
    world.insert_resource(Molecule::empty());
    world.init_resource::<XyzBuffer>();
    world.init_resource::<MolSettings>();
    world.init_resource::<OrbitCamera>();
    world.init_resource::<TrajectoryState>();
    world.init_resource::<QcPanelState>();
    world.init_resource::<crate::qchem_interfaces::xtb_optimize::XtbPanelState>();
    world.init_resource::<XtbFrequencyTask>();
    world.init_resource::<XtbFreqPanelState>();
    world.init_resource::<UvVisState>();
    world.init_resource::<OrbitalState>();
    world.init_resource::<UiLayout>();
    world.init_resource::<ProjectState>();
    world.init_resource::<crate::qchem_panel::run::QcRunTask>();
    world.init_resource::<crate::qchem_interfaces::xtb_optimize::XtbOptimizationTask>();
    world.init_resource::<crate::uvvis::run::SpectrumTask>();
    world.init_resource::<crate::conformer::ConformerRun>();
    world.init_resource::<crate::ts_generation::TsGeneration>();
    world.init_resource::<crate::measurements::Measurements>();
    world.init_resource::<Messages<crate::events::MoleculeChanged>>();
    world
}

#[test]
fn optional_measurements_survive_full_project_round_trip() {
    let mut world = world();
    world.insert_resource(Molecule::from_xyz(
        "4\n\nH 0 0 0\nH 1 0 0\nH 1 1 0\nH 0 1 0\n",
    ));
    {
        let mut measurements = world.resource_mut::<crate::measurements::Measurements>();
        measurements.add_angle(0, 1, 2, None);
        measurements.add_angle(0, 1, 3, Some(90.0));
        measurements.add_dihedral(0, 1, 2, 3, None);
        measurements.add_dihedral(1, 0, 2, 3, Some(60.0));
    }

    let saved = Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
    let encoded = ron::ser::to_string(&saved).unwrap();
    assert!(encoded.contains("degrees:90.0"), "full project must exercise legacy bare floats");
    assert!(encoded.contains("degrees:60.0"), "full project must exercise legacy bare floats");

    let explicit_some = encoded
        .replace("degrees:90.0", "degrees:Some(90.0)")
        .replace("degrees:60.0", "degrees:Some(60.0)");
    assert_ne!(explicit_some, encoded);
    let explicit_loaded: Snapshot = ron::from_str(&explicit_some).unwrap();
    assert_eq!(explicit_loaded.measurements.angles[1].degrees, Some(90.0));
    assert_eq!(explicit_loaded.measurements.dihedrals[1].degrees, Some(60.0));

    let missing = encoded
        .replace(",degrees:None", "")
        .replace(",degrees:90.0", "")
        .replace(",degrees:60.0", "");
    assert!(!missing.contains("degrees:"), "test did not remove every degree field");
    let missing_loaded: Snapshot = ron::from_str(&missing).unwrap();
    assert!(missing_loaded.measurements.angles.iter().all(|angle| angle.degrees.is_none()));
    assert!(missing_loaded
        .measurements
        .dihedrals
        .iter()
        .all(|dihedral| dihedral.degrees.is_none()));
    let _ = missing_loaded.validate().unwrap();

    // Exercise every accepted encoding through validation *and* application,
    // not just deserialization. Missing fields intentionally restore None.
    for (label, text) in [
        ("bare", encoded.as_str()),
        ("explicit Some", explicit_some.as_str()),
        ("missing", missing.as_str()),
    ] {
        let mut world = self::world();
        world.insert_resource(Molecule::from_xyz(
            "4\n\nH 0 0 0\nH 1 0 0\nH 1 1 0\nH 0 1 0\n",
        ));
        let loaded: Snapshot = ron::from_str(text).unwrap();
        let orbitals = loaded.validate().unwrap();
        loaded.apply(&mut world, orbitals);
        let restored = world
            .resource::<ProjectState>()
            .restored_measurements
            .as_ref()
            .unwrap();
        assert_eq!(restored.angles[0].degrees, None, "{label}");
        assert_eq!(restored.dihedrals[0].degrees, None, "{label}");
        if label == "missing" {
            assert!(restored.angles.iter().all(|angle| angle.degrees.is_none()));
            assert!(restored.dihedrals.iter().all(|dihedral| dihedral.degrees.is_none()));
        } else {
            assert_eq!(restored.angles[1].degrees, Some(90.0), "{label}");
            assert_eq!(restored.dihedrals[1].degrees, Some(60.0), "{label}");
        }
    }
}

#[test]
fn nonfinite_distance_is_rejected_in_a_full_project() {
    let mut world = world();
    world.insert_resource(Molecule::from_xyz("2\n\nH 0 0 0\nH 1 0 0\n"));
    world
        .resource_mut::<crate::measurements::Measurements>()
        .new_pair(0, 1, f32::NAN);
    let saved = Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
    let encoded = ron::ser::to_string(&saved).unwrap();
    let loaded: Snapshot = ron::from_str(&encoded).unwrap();
    match loaded.validate() {
        Err(error) => assert!(error.to_string().contains("measurement"), "{error}"),
        Ok(_) => panic!("a full project with a NaN distance must be rejected"),
    }
}

#[test]
fn impossible_measurement_angles_are_rejected_in_a_full_project() {
    for (needle, replacement) in [
        ("degrees:90.0", "degrees:270.0"),
        ("degrees:60.0", "degrees:540.0"),
    ] {
        let mut world = world();
        world.insert_resource(Molecule::from_xyz(
            "4\n\nH 0 0 0\nH 1 0 0\nH 1 1 0\nH 0 1 0\n",
        ));
        {
            let mut measurements = world.resource_mut::<crate::measurements::Measurements>();
            measurements.add_angle(0, 1, 2, Some(90.0));
            measurements.add_dihedral(0, 1, 2, 3, Some(60.0));
        }
        let saved = Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
        let encoded = ron::ser::to_string(&saved).unwrap();
        let modified = encoded.replace(needle, replacement);
        assert_ne!(modified, encoded, "test did not inject {replacement}");
        let loaded: Snapshot = ron::from_str(&modified).unwrap();
        assert!(loaded.validate().is_err(), "accepted {replacement}");
    }
}

#[test]
fn saved_views_notes_and_frame_energies_survive_project_round_trip() {
    use crate::saved_views::{AtomLabel, Library, View};
    let mut world = world();
    let atoms = vec!["H".to_string()];
    let labels = vec![AtomLabel { atom: 0, text: "Probe".into() }];
    let camera = OrbitCamera::default();
    world.insert_resource(Library {
        views: vec![View { name: "Front".into(), camera, atoms: atoms.clone(),
            labels: labels.clone(), note: "Selected orientation".into() }],
        atoms, labels, note: "Dataset notes".into(), show_labels: true,
    });
    world.resource_mut::<TrajectoryState>().frames =
        crate::trajectory::parse_multi_xyz("1\nE=-0.5 Eh\nH 1 2 3\n").unwrap();
    let snapshot = Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
    let loaded: Snapshot = ron::from_str(&ron::ser::to_string(&snapshot).unwrap()).unwrap();
    let orbitals = loaded.validate().unwrap();
    world.insert_resource(Library::default());
    world.resource_mut::<TrajectoryState>().frames.clear();
    loaded.apply(&mut world, orbitals);
    let library = world.resource::<Library>();
    assert_eq!(library.note, "Dataset notes");
    assert_eq!(library.views[0].name, "Front");
    assert_eq!(library.views[0].labels[0].text, "Probe");
    assert_eq!(world.resource::<TrajectoryState>().frames[0].metadata.energy_hartree, Some(-0.5));
}

#[test]
fn portable_project_restores_embedded_data_settings_and_camera() {
    let mut world = world();
    let text = include_str!("../../tests/fixtures/behemoth_ch2o_canonicalMO.molden");
    let data = crate::orbitals::molden::parse_molden(text).unwrap();
    world.insert_resource(Molecule {
        atoms: data.atoms.clone(),
        pos: data.positions.clone(),
        bonds: vec![],
        hydrogen_bonds: vec![],
        topology: None,
    });
    let mut orbitals = OrbitalState::default();
    orbitals.adopt(
        data,
        Some("canonicalMO.molden".into()),
        None,
        Some(text.into()),
    );
    orbitals.selected = Some(3);
    orbitals.isovalue = 0.11;
    world
        .resource_mut::<UvVisState>()
        .orbital_link
        .bind(&orbitals);
    world.insert_resource(orbitals);
    world.resource_mut::<UvVisState>().width_nm = 7.0;
    world.resource_mut::<QcPanelState>().advanced_text = "manual input stays editable".into();
    world.resource_mut::<QcPanelState>().config.nproc = 32;
    world.resource_mut::<OrbitCamera>().target = Vec3::new(1.0, 2.0, 3.0);
    let workspace = Workspace::capture(&egui::Context::default());
    let saved = Snapshot::capture(&world, workspace).unwrap();
    let text = ron::ser::to_string(&saved).unwrap();
    let loaded: Snapshot = ron::from_str(&text).unwrap();
    let orbitals = loaded.validate().unwrap();
    loaded.apply(&mut world, orbitals);
    assert_eq!(world.resource::<OrbitalState>().selected, Some(3));
    assert_eq!(world.resource::<OrbitalState>().isovalue, 0.11);
    assert!(world
        .resource::<UvVisState>()
        .orbital_link
        .matches(world.resource::<OrbitalState>()));
    assert_eq!(world.resource::<UvVisState>().width_nm, 7.0);
    assert_eq!(world.resource::<QcPanelState>().config.nproc, 4);
    assert_eq!(
        world.resource::<QcPanelState>().advanced_text,
        "manual input stays editable"
    );
    assert_eq!(
        world.resource::<OrbitCamera>().target,
        Vec3::new(1.0, 2.0, 3.0)
    );
}

#[test]
fn project_restore_reconciles_method_and_backend_selector() {
    let mut world = world();
    world.insert_resource(Molecule {
        atoms: vec!["H".into()],
        pos: vec![Vec3::ZERO],
        bonds: vec![],
        hydrogen_bonds: vec![],
        topology: None,
    });
    {
        let mut panel = world.resource_mut::<QcPanelState>();
        panel.program = crate::qchem_interfaces::program::QcProgram::Xtb;
        panel.method = Some(crate::qchem_interfaces::job::QcMethod::Gfn1);
        panel.config.xtb = crate::qchem_interfaces::method::XtbMethod::Gfn2;
    }
    let saved = Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
    let loaded: Snapshot = ron::from_str(&ron::ser::to_string(&saved).unwrap()).unwrap();
    let orbitals = loaded.validate().unwrap();
    loaded.apply(&mut world, orbitals);
    assert_eq!(
        world.resource::<QcPanelState>().config.xtb,
        crate::qchem_interfaces::method::XtbMethod::Gfn1
    );
}

#[test]
fn project_restore_rejects_dft_with_an_hf_functional() {
    let mut world = world();
    world.insert_resource(Molecule {
        atoms: vec!["H".into()],
        pos: vec![Vec3::ZERO],
        bonds: vec![],
        hydrogen_bonds: vec![],
        topology: None,
    });
    {
        let mut panel = world.resource_mut::<QcPanelState>();
        panel.program = crate::qchem_interfaces::program::QcProgram::PySCF;
        panel.method = Some(crate::qchem_interfaces::job::QcMethod::Dft);
        panel.config.functional = "hf".into();
    }
    let saved = Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
    let loaded: Snapshot = ron::from_str(&ron::ser::to_string(&saved).unwrap()).unwrap();
    match loaded.validate() {
        Err(error) => assert!(error.to_string().contains("density functional"), "{error}"),
        Ok(_) => panic!("a restored DFT/HF mismatch must not be accepted"),
    }
}

#[test]
fn frequency_data_survives_without_source_files() {
    let mut world = world();
    let mut panel = XtbFreqPanelState::default();
    let mut task = XtbFrequencyTask::default();
    let geometry = include_str!("../../tests/fixtures/h2o2_hessian_geometry.xyz");
    let (_, atoms, coords) = crate::molecule::parse_xyz_angstrom(geometry);
    let coords: Vec<f64> = coords.into_iter().flatten().collect();
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/h2o2_hessian");
    assert!(
        crate::qchem_interfaces::xtb_freq::load_calculation_hessian(
            &path, &atoms, &coords, 1, &mut panel, &mut task
        )
    );
    let frequencies = task.result.as_ref().unwrap().frequencies_cm1.clone();
    let archive = task.archive();
    let text = ron::ser::to_string(&archive).unwrap();
    let archive: FrequencyArchive = ron::from_str(&text).unwrap();
    archive.validate().unwrap();
    world
        .resource_mut::<XtbFrequencyTask>()
        .restore_archive(archive);
    assert_eq!(
        world
            .resource::<XtbFrequencyTask>()
            .result
            .as_ref()
            .unwrap()
            .frequencies_cm1,
        frequencies
    );
}

#[test]
fn corrupt_or_future_projects_are_rejected_before_changes() {
    let world = world();
    let mut snapshot =
        Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
    snapshot.version += 1;
    assert!(snapshot.validate().is_err());
    snapshot.version = VERSION;
    snapshot.atoms.push("C".into());
    assert!(snapshot.validate().is_err());
    assert!(ron::from_str::<Snapshot>("broken project").is_err());
    assert!(world.resource::<Molecule>().atoms.is_empty());
}

#[test]
fn failed_atomic_save_preserves_existing_destination() {
    let path = std::env::temp_dir().join(format!("beavyr-project-test-{}", std::process::id()));
    fs::create_dir_all(&path).unwrap();
    let file = path.join("project.beavyr");
    atomic_write(&file, b"first").unwrap();
    atomic_write(&file, b"second").unwrap();
    assert_eq!(fs::read(&file).unwrap(), b"second");
    assert!(atomic_write(&path, b"cannot replace a directory").is_err());
    assert_eq!(fs::read(&file).unwrap(), b"second");
    fs::remove_dir_all(path).unwrap();
}

#[test]
fn opening_invalid_data_keeps_the_current_session_and_valid_open_is_reversible() {
    let mut world = world();
    world.insert_resource(Molecule::from_xyz("1\noriginal\nC 1 2 3\n"));
    let ctx = egui::Context::default();
    let path =
        std::env::temp_dir().join(format!("beavyr-open-project-{}.beavyr", std::process::id()));
    fs::write(&path, "not a project").unwrap();
    world.resource_mut::<ProjectState>().request =
        Some(Request::Open(path.clone(), Workspace::capture(&ctx)));
    process(&mut world);
    assert!(world.resource::<ProjectState>().error);
    assert_eq!(world.resource::<Molecule>().atoms, ["C"]);
    let mut replacement = Snapshot::capture(&world, Workspace::capture(&ctx)).unwrap();
    replacement.atoms = vec!["O".into()];
    replacement.positions = vec![Vec3::ZERO];
    fs::write(&path, ron::ser::to_string(&replacement).unwrap()).unwrap();
    world.resource_mut::<ProjectState>().request =
        Some(Request::Open(path.clone(), Workspace::capture(&ctx)));
    process(&mut world);
    assert!(
        !world.resource::<ProjectState>().error,
        "{:?}",
        world.resource::<ProjectState>().message
    );
    assert_eq!(world.resource::<Molecule>().atoms, ["O"]);
    world.resource_mut::<ProjectState>().request = Some(Request::Restore(Workspace::capture(&ctx)));
    process(&mut world);
    assert_eq!(world.resource::<Molecule>().atoms, ["C"]);
    assert_eq!(world.resource::<Molecule>().pos, [Vec3::new(1.0, 2.0, 3.0)]);
    fs::remove_file(path).unwrap();
}

#[test]
fn workspace_round_trip_preserves_window_position_and_docking() {
    let ctx = egui::Context::default();
    let mut window_id = egui::Id::NULL;
    for _ in 0..2 {
        let mut output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1000.0, 800.0),
                )),
                ..Default::default()
            },
            |ui| {
                let response = egui::Window::new("Project layout test")
                    .default_pos([120.0, 180.0])
                    .show(ui.ctx(), |ui| {
                        ui.label("Content");
                    })
                    .unwrap();
                window_id = response.response.layer_id.id;
            },
        );
        output.textures_delta.clear();
    }
    crate::molecule_builder::builder_ui::restore_editor_docking(&ctx, true);
    let position = ctx.memory(|m| m.area_rect(window_id));
    assert!(position.is_some());
    let workspace: Workspace =
        ron::from_str(&ron::ser::to_string(&Workspace::capture(&ctx)).unwrap()).unwrap();
    let restored = egui::Context::default();
    workspace.apply(&restored);
    // egui recomputes area extents on its next layout pass; position is persistent.
    assert_eq!(
        restored.memory(|m| m.area_rect(window_id)).map(|r| r.min),
        position.map(|r| r.min)
    );
    assert!(crate::molecule_builder::builder_ui::editor_docked(
        &restored
    ));
    let saved = ron::ser::to_string(&Workspace::capture(&ctx)).unwrap();
    let mut workspace: Option<Workspace> = Some(ron::from_str(&saved).unwrap());
    let mut output = restored.run_ui(egui::RawInput::default(), |ui| {
        if let Some(workspace) = workspace.take() {
            workspace.apply(ui.ctx());
        }
        let mut text = String::new();
        ui.text_edit_singleline(&mut text).request_focus();
    });
    output.textures_delta.clear();
}

#[test]
fn peptide_project_preserves_residue_ids_charge_and_connectivity() {
    use crate::molecule_builder::peptide::{self,Recipe};
    let mut world=world();
    let original=peptide::build(&Recipe{residues:peptide::parse_sequence("AKD").unwrap(),..Default::default()},None).unwrap().molecule;
    world.insert_resource(original.clone());
    let saved=Snapshot::capture(&world,Workspace::capture(&egui::Context::default())).unwrap();
    let text=ron::ser::to_string(&saved).unwrap();let loaded:Snapshot=ron::from_str(&text).unwrap();
    let orbitals=loaded.validate().unwrap();loaded.apply(&mut world,orbitals);
    let restored=world.resource::<Molecule>();assert_eq!(restored.topology,original.topology);assert_eq!(restored.bonds,original.bonds);assert_eq!(restored.pos,original.pos);
}

#[test]
fn coordination_vacancies_keep_their_identities_and_radial_bonds_after_project_reload() {
    use crate::molecule_builder::coordination;
    let mut world = world();
    let mut mol = Molecule::empty();
    coordination::place(&mut mol, None, &Default::default()).unwrap();
    mol.recompute_bonds(1.3, 3.0);
    world.insert_resource(mol.clone());
    let saved = Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
    let loaded: Snapshot = ron::from_str(&ron::ser::to_string(&saved).unwrap()).unwrap();
    let orbitals = loaded.validate().unwrap();
    world.insert_resource(Molecule::empty());
    loaded.apply(&mut world, orbitals);
    let restored = world.resource::<Molecule>();
    assert_eq!(restored.topology, mol.topology);
    assert_eq!(restored.bonds, mol.bonds);
    assert_eq!(restored.pos, mol.pos);
    assert!(!coordination::is_site(restored, 0));
    assert!((1..=6).all(|i| coordination::is_site(restored, i)));
}

#[test]
fn chelates_and_half_sandwich_reopen_with_only_vacancies_omitted_from_calculations() {
    use crate::molecule_builder::{chelate, coordination, sandwich};
    use coordination::{Geometry, Template};

    let oxalate = Geometry::Chelate(chelate::Plan {
        ligand: chelate::LIGANDS.iter().find(|l| l.code == "ox").unwrap(),
        copies: 2,
        ..Default::default()
    });
    // Put the legs first so the ring indices change when they are removed.
    let stool = Geometry::Sandwich(sandwich::Plan {
        upper: sandwich::Face::new(sandwich::Group::Legs(3)),
        ..Default::default()
    });
    for (geometry, vacancies, contacts) in [
        (oxalate, 2, 4),
        (Geometry::MixedChelates, 2, 4),
        (stool, 3, 5),
    ] {
        let mut world = world();
        let mut mol = Molecule::empty();
        let template = Template {
            geometry,
            ..Default::default()
        };
        let placed = coordination::place(&mut mol, None, &template).unwrap();
        match geometry {
            Geometry::Chelate(plan) => {
                chelate::place(
                    &mut mol,
                    placed.centre,
                    plan,
                    &[1, 2, 4, 5],
                    &Default::default(),
                )
                .unwrap();
            }
            Geometry::MixedChelates => {
                let mut mixed = chelate::Mixed::new(placed.centre);
                let ligand = |code| chelate::LIGANDS.iter().find(|l| l.code == code);
                // Leave the middle pair open to exercise donor and bond remapping.
                mixed.ligands = [ligand("gly"), None, ligand("impy")];
                mixed.pairs = [vec![2, 1], vec![3, 4]];
                mixed.reversed = [true, false, true];
                mixed.place(&mut mol, &Default::default()).unwrap();
                assert!(coordination::is_site(&mol, 3) && coordination::is_site(&mol, 4));
                assert_eq!(&mol.atoms[1..3], ["N", "O"]);
            }
            _ => {}
        }
        mol.recompute_bonds(1.3, 3.0);
        world.insert_resource(mol.clone());
        let saved =
            Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
        let loaded: Snapshot = ron::from_str(&ron::ser::to_string(&saved).unwrap()).unwrap();
        let orbitals = loaded.validate().unwrap();
        world.insert_resource(Molecule::empty());
        loaded.apply(&mut world, orbitals);
        let restored = world.resource::<Molecule>();
        assert_eq!(restored.pos, mol.pos);
        assert_eq!(restored.topology, mol.topology);
        assert_eq!(restored.bonds, mol.bonds);

        let (real, mapping) = crate::calculation_geometry::prepare(restored).unwrap();
        let topology = real.topology.as_ref().unwrap();
        assert!(topology.valid_for(&real.atoms));
        assert_eq!(restored.atoms.len() - real.atoms.len(), vacancies);
        assert_eq!(restored.bonds.len() - real.bonds.len(), vacancies);
        assert_eq!(
            real.bonds
                .iter()
                .filter(|&&(a, b, _)| a == 0 || b == 0)
                .count(),
            contacts
        );
        for (i, mapped) in mapping.into_iter().enumerate() {
            assert_eq!(mapped.is_none(), coordination::is_site(restored, i));
            if let Some(j) = mapped {
                assert_eq!(real.atoms[j], mol.atoms[i]);
                assert_eq!(real.pos[j], mol.pos[i]);
                assert_eq!(topology.atoms[j], mol.topology.as_ref().unwrap().atoms[i]);
            }
        }
    }
}

#[test]
fn orca_modes_are_portable_and_loading_a_project_retires_the_previous_output() {
    use crate::qchem_interfaces::{orca_output, xtb_freq};
    let mut world = world();
    let mut panel = XtbFreqPanelState::default();
    let mut task = XtbFrequencyTask::default();
    let mut output = orca_output::parse(include_str!("../../examples/TS_Gamma-3-6_ZZ-S_11.out")).unwrap();
    let source = Path::new("not-on-this-computer.out");
    assert!(xtb_freq::load_orca_modes(&mut output, source, &mut panel, &mut task).unwrap());
    let g = output.geometry.unwrap();
    let mut mol = Molecule::empty();
    mol.atoms = g.atoms;
    mol.pos = g.positions;
    mol.recompute_bonds(1.3, 3.0);
    world.insert_resource(mol);
    world.insert_resource(panel);
    world.insert_resource(task);
    let saved = Snapshot::capture(&world, Workspace::capture(&egui::Context::default())).unwrap();
    let loaded: Snapshot = ron::from_str(&ron::ser::to_string(&saved).unwrap()).unwrap();
    let orbitals = loaded.validate().unwrap();
    world.insert_resource(XtbFrequencyTask::default());
    world.init_resource::<crate::orca_output_ui::Panel>();
    world.resource_mut::<crate::orca_output_ui::Panel>().pending = Some(source.into());
    loaded.apply(&mut world, orbitals);
    assert!(world.resource::<crate::orca_output_ui::Panel>().pending.is_none());
    let result = world.resource::<XtbFrequencyTask>().result.as_ref().unwrap();
    assert_eq!(result.atoms, world.resource::<Molecule>().atoms);
    assert_eq!(result.frequencies_cm1[0], -602.61);
    assert!(result.is_animatable(0));
    assert_eq!(result.ir_intensities_km_mol[7], 3.74);
}
