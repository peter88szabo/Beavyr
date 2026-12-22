use super::*;
use bevy::prelude::Vec3;
fn water() -> Molecule {
    Molecule {
        atoms: vec!["O".into(), "H".into(), "H".into()],
        pos: vec![Vec3::ZERO, Vec3::X, Vec3::Y],
        bonds: vec![(0, 1, 1.), (0, 2, 1.)],
        hydrogen_bonds: vec![],
        topology: None,
    }
}
#[test]
fn selected_heavy_atom_adds_only_its_hydrogens_and_deduplicates() {
    let mol = water();
    let mut state = State::default();
    state.update(&mol);
    state.add(&mol, [0, 1]).unwrap();
    assert_eq!(
        state.rows.iter().map(|r| r.hydrogen).collect::<Vec<_>>(),
        vec![1, 2]
    );
    assert!(state.rows.iter().all(|r| r.donor == 0));
    assert_eq!(atom_ids("1, 3 3", 3).unwrap(), vec![0, 2]);
    assert!(atom_ids("0", 3).is_err());
    assert!(atom_ids("4", 3).is_err());
    assert!(atom_ids("1-3", 3).is_err());
}
#[test]
fn predictions_are_invalidated_after_geometry_or_connectivity_changes() {
    let mut mol = water();
    let mut state = State::default();
    state.update(&mol);
    state.add(&mol, [1]).unwrap();
    state.rows[0].result = Some(Ok(10.));
    mol.pos[0].x = 0.1;
    state.update(&mol);
    assert_eq!(state.rows.len(), 1);
    assert!(state.rows[0].result.is_none());
    mol.bonds.pop();
    state.update(&mol);
    assert!(state.rows.is_empty());
}
#[test]
fn requests_preserve_charge_and_indices_and_reject_bad_hydrogens() {
    let mut mol = water();
    let req = input::request(&mol, vec![2], -1, "model", 8).unwrap();
    assert_eq!(req.charge, -1);
    assert_eq!(req.hydrogens, vec![2]);
    assert_eq!(req.cores, 4);
    assert_eq!(req.charges, vec![None; 3]);
    assert_eq!(req.bonds, vec![(0, 1, 0), (0, 2, 0)]);
    assert!(input::request(&mol, vec![0], 0, "model", 1).is_err());
    mol.bonds.push((1, 2, 1.));
    assert!(input::donor(&mol, 1).is_err());
    mol.pos[0].x = f32::NAN;
    assert!(input::request(&mol, vec![2], 0, "model", 1).is_err());
}
#[test]
fn response_identity_and_nonfinite_values_cannot_be_accepted() {
    let ok = r#"{"rows":[{"hydrogen":2,"value":4.3,"error":null}],"inferred":false,"error":null}"#;
    assert!(backend::parse(ok, &[2]).is_ok());
    assert!(backend::parse(ok, &[1]).is_err());
    assert!(backend::parse(ok, &[2, 3]).is_err());
    let inconsistent = ok.replace("\"error\":null}", "\"error\":\"failure\"}");
    assert!(backend::parse(&inconsistent, &[2]).is_err());
    let failure = r#"{"rows":[],"inferred":false,"error":"Add missing H"}"#;
    assert_eq!(backend::parse(failure, &[2]).unwrap_err(), "Add missing H");
}
#[test]
fn old_layouts_still_deserialize_and_pka_starts_closed() {
    let mut layout = crate::ui_layout::UiLayout::default();
    layout.pka_open = true;
    let serialized = ron::to_string(&layout).unwrap();
    let old = serialized.replace(",pka_open:true", "");
    let restored: crate::ui_layout::UiLayout = ron::from_str(&old).unwrap();
    assert!(!restored.pka_open);
    assert_eq!(restored.open.len(), crate::ui_layout::Tab::COUNT);
}
#[test]
fn panel_is_read_only_and_keeps_results_space() {
    let ctx = bevy_egui::egui::Context::default();
    let mol = water();
    let before = mol.pos.clone();
    let mut state = State::default();
    state.update(&mol);
    state.add(&mol, [1]).unwrap();
    let mut zmat = crate::molecule_builder::builder_ui::ZMatrixBuilderState::default();
    let mut camera = crate::camera::OrbitCamera::default();
    let mut open = true;
    let mut output = ctx.run_ui(bevy_egui::egui::RawInput::default(), |_| {
        assert!(window(&ctx, &mut open, &mut state, &mol, &mut zmat, &mut camera).is_some());
    });
    output.textures_delta.clear();
    assert_eq!(mol.pos, before);
    assert_eq!(state.rows.len(), 1);
}

#[test]
fn protonated_base_rules_use_the_selected_mapped_site() {
    for (smiles, expected) in [
        ("C[NH2:1]", 10.6),
        ("CC[NH:1]CC", 10.8),
        ("C[N:1](C)C", 9.8),
        ("c1cc[n:1]cc1", 5.2),
    ] {
        let response = format!(
            r#"{{"rows":[{{"hydrogen":3,"value":null,"error":null,"rule_smiles":"{smiles}"}}],"inferred":false,"error":null}}"#
        );
        let row = backend::parse(&response, &[3]).unwrap().rows.remove(0);
        assert!(row.rule);
        assert_eq!(row.value, Some(expected), "{smiles}: {:?}", row.error);
    }
    let response = r#"{"rows":[{"hydrogen":3,"value":null,"error":null,"rule_smiles":"[CH4:1]"}],"inferred":false,"error":null}"#;
    let row = backend::parse(response, &[3]).unwrap().rows.remove(0);
    assert!(row.value.is_none());
    assert!(row.error.is_some());
}

#[test]
#[ignore = "Requires the separately installed MolGpKa source and Python environment"]
fn local_predictor_round_trip_preserves_sites_and_uses_both_methods() {
    let config = Config::default();
    let make_request = |atoms: &[&str],
                        bonds: Vec<(usize, usize, u8)>,
                        charges: Vec<Option<i8>>,
                        charge,
                        hydrogens| input::Request {
        atoms: atoms.iter().map(|s| s.to_string()).collect(),
        positions: vec![[0.; 3]; atoms.len()],
        bonds,
        charges,
        charge,
        hydrogens,
        molgpka: config.source.clone(),
        cores: 1,
    };
    let acid = make_request(
        &["C", "C", "O", "O", "H", "H", "H", "H"],
        vec![
            (0, 1, 1),
            (1, 2, 2),
            (1, 3, 1),
            (0, 4, 1),
            (0, 5, 1),
            (0, 6, 1),
            (3, 7, 1),
        ],
        vec![Some(0); 8],
        0,
        vec![7, 4],
    );
    let result = backend::run(&config.python, acid, Arc::new(AtomicBool::new(false))).unwrap();
    assert!(!result.inferred);
    assert_eq!(result.rows[0].hydrogen, 7);
    let value = result.rows[0].value.unwrap();
    assert!((4.0..5.0).contains(&value), "acetic acid: {value}");
    assert!(!result.rows[0].rule);
    assert!(result.rows[1].value.is_none());
    assert!(result.rows[1].error.is_some());

    let base = make_request(
        &["C", "N", "H", "H", "H", "H", "H", "H"],
        vec![
            (0, 1, 1),
            (0, 2, 1),
            (0, 3, 1),
            (0, 4, 1),
            (1, 5, 1),
            (1, 6, 1),
            (1, 7, 1),
        ],
        vec![
            Some(0),
            Some(1),
            Some(0),
            Some(0),
            Some(0),
            Some(0),
            Some(0),
            Some(0),
        ],
        1,
        vec![7, 5],
    );
    let result = backend::run(&config.python, base, Arc::new(AtomicBool::new(false))).unwrap();
    for (row, h) in result.rows.iter().zip([7, 5]) {
        assert_eq!(row.hydrogen, h);
        assert_eq!(row.value, Some(10.6));
        assert!(row.rule);
        assert!(row.error.is_none());
    }
}
