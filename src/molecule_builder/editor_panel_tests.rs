use super::*;

#[path = "chelate_tests.rs"]
mod chelate_tests;
#[path = "crown_tests.rs"]
mod crown_tests;
#[path = "sandwich_tests.rs"]
mod sandwich_tests;

#[test]
fn peptide_insertion_is_one_undo_step_and_uses_the_unmodified_fragment_editor() {
    use crate::molecule_builder::peptide::{self, End, Recipe};
    let recipe = |s: &str| Recipe { residues: peptide::parse_sequence(s).unwrap(), ..Default::default() };
    let mut fixture = EditorFixture::new("0\n\n");
    let monomer = peptide::build(&recipe("A"), None).unwrap();
    fixture.act(Action::Peptide(Box::new(monomer))).unwrap();
    fixture.zmat.placed_editor = Default::default();
    let before = fixture.mol.clone();
    let anchor = peptide::attachment(&fixture.mol, 2, End::C).unwrap();
    let draft = peptide::build(&recipe("PG"), Some((&fixture.mol, &anchor))).unwrap();
    let map = draft.host_mapping.clone();
    let moving = draft.moving.clone();
    fixture.zmat.selection.frozen.insert(0);
    fixture.act(Action::Peptide(Box::new(draft))).unwrap();
    assert_eq!(fixture.zmat.history.depth(), 2);
    assert_eq!(fixture.zmat.selection.frozen, [map[0].unwrap()].into());
    assert_eq!(fixture.zmat.placed_editor.moving.as_ref(), Some(&moving));
    let after = fixture.mol.clone();
    let mut editor = fixture.zmat.placed_editor.clone();
    assert!(fragment_editor_prepare(&mut editor, &mut fixture.mol, &mut fixture.settings));
    editor.axis_len_target += 0.4;
    editor.angle_deg = 20.0;
    recompute_preview(&mut editor, &mut fixture.mol, &mut fixture.settings);
    for j in map.iter().flatten() { assert_eq!(fixture.mol.pos[*j], after.pos[*j]); }
    assert!(moving.iter().any(|&i| fixture.mol.pos[i] != after.pos[i]));
    revert_preview(&mut editor, &mut fixture.mol, &mut fixture.settings);
    assert_eq!(fixture.mol.pos, after.pos);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.atoms, before.atoms);
    assert_eq!(fixture.mol.pos, before.pos);
    assert_eq!(fixture.mol.topology, before.topology);
    fixture.act(Action::Redo).unwrap();
    assert_eq!(fixture.mol.atoms, after.atoms);
    assert_eq!(fixture.mol.pos, after.pos);
    assert_eq!(fixture.mol.topology, after.topology);
}

#[test]
fn peptide_button_only_opens_its_window_and_does_not_edit_the_structure() {
    let mut fixture = EditorFixture::new("1\n\nC 0 0 0\n");
    fixture.click("Peptide Builder…");
    assert!(fixture.zmat.peptide.open);
    assert_eq!(fixture.mol.atoms, ["C"]);
    assert_eq!(fixture.zmat.history.depth(), 0);
}

struct EditorFixture {
    ctx: egui::Context,
    editor: EditorRotateState,
    zmat: ZMatrixBuilderState,
    mol: Molecule,
    settings: MolSettings,
    history: StructureHistory,
    traj: TrajectoryState,
}

impl EditorFixture {
    fn new(xyz: &str) -> Self {
        let mol = Molecule::from_xyz(xyz);
        let zmat = ZMatrixBuilderState {
            zmat: zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos),
            ..Default::default()
        };
        let ctx = egui::Context::default();
        ctx.style_mut_of(ctx.theme(), |style| {
            style.text_styles = [
                (egui::TextStyle::Heading, egui::FontId::proportional(22.0)),
                (egui::TextStyle::Body, egui::FontId::proportional(16.0)),
                (egui::TextStyle::Monospace, egui::FontId::monospace(15.0)),
                (egui::TextStyle::Button, egui::FontId::proportional(16.0)),
                (egui::TextStyle::Small, egui::FontId::proportional(13.0)),
            ]
            .into();
        });
        let mut history = StructureHistory::detached();
        // Match a normal session without writing persistent history in a UI test.
        history.is_error = false;
        history.message = None;
        Self {
            ctx,
            editor: Default::default(),
            zmat,
            mol,
            settings: Default::default(),
            history,
            traj: Default::default(),
        }
    }

    fn act(&mut self, action: Action) -> Result<Option<(BuilderChange, String)>, String> {
        perform(
            action,
            &mut self.editor,
            &mut self.zmat,
            &mut self.mol,
            &mut self.settings,
            &mut self.traj,
        )
    }

    fn frame(&mut self, events: Vec<egui::Event>, size: [f32; 2]) -> egui::FullOutput {
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size.into())),
            events,
            ..Default::default()
        };
        let mut output = self.ctx.run_ui(input, |ui| {
            let draw = |ui: &mut egui::Ui| {
                builder_ui_contents(
                    ui,
                    &mut self.editor,
                    &mut self.zmat,
                    &mut self.mol,
                    &mut self.settings,
                    &mut self.history,
                    &mut self.traj,
                );
            };
            if editor_docked(ui.ctx()) {
                egui::Panel::right("test_editor_panel")
                    .default_size(360.0)
                    .min_size(340.0)
                    .show(ui, draw);
            } else {
                crate::ui::molecule_editor_window(ui.ctx(), &mut true, draw);
            }
        });
        output.textures_delta.clear();
        output
    }

    fn click(&mut self, label: &str) {
        self.frame(vec![], [1280.0, 720.0]);
        let output = self.frame(vec![], [1280.0, 720.0]);
        let position = label_rect(&output, label)
            .unwrap_or_else(|| panic!("No control labelled {label:?}"))
            .center();
        self.frame(
            vec![
                egui::Event::PointerMoved(position),
                egui::Event::PointerButton {
                    pos: position,
                    button: egui::PointerButton::Primary,
                    pressed: true,
                    modifiers: egui::Modifiers::NONE,
                },
            ],
            [1280.0, 720.0],
        );
        self.frame(
            vec![
                egui::Event::PointerMoved(position),
                egui::Event::PointerButton {
                    pos: position,
                    button: egui::PointerButton::Primary,
                    pressed: false,
                    modifiers: egui::Modifiers::NONE,
                },
            ],
            [1280.0, 720.0],
        );
    }
}

fn label_rect(output: &egui::FullOutput, label: &str) -> Option<egui::Rect> {
    fn find(shape: &egui::Shape, label: &str) -> Option<egui::Rect> {
        match shape {
            egui::Shape::Text(text) if text.galley.text() == label => {
                Some(egui::Rect::from_min_size(text.pos, text.galley.size()))
            }
            egui::Shape::Vec(shapes) => shapes.iter().find_map(|shape| find(shape, label)),
            _ => None,
        }
    }
    output
        .shapes
        .iter()
        .find_map(|shape| find(&shape.shape, label))
}

#[test]
fn named_custom_fragment_button_reuses_placement_and_undo() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    let source = Molecule::from_xyz("2\nhydroxyl\nO 0 0 0\nH 0.96 0 0\n");
    let fragment = crate::molecule_builder::custom_fragments::Fragment::from_selection(
        "My hydroxyl",
        &source,
        &[0, 1],
        0,
    )
    .unwrap();
    fixture.zmat.custom_fragments.entries.clear();
    fixture.zmat.custom_fragments.entries.push(fragment);
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    fixture.click("My fragments");
    fixture.click("My hydroxyl");
    fixture.click("Add");
    assert_eq!(fixture.mol.atoms, ["C", "O", "H"]);
    assert_eq!(
        fixture.zmat.placed_editor.moving.as_deref(),
        Some(&[1, 2][..])
    );
    assert!((fixture.mol.pos[1].distance(fixture.mol.pos[2]) - 0.96).abs() < 1e-5);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.atoms, ["C"]);
    fixture.act(Action::Redo).unwrap();
    assert_eq!(fixture.mol.atoms, ["C", "O", "H"]);
}

#[test]
fn a_finished_cleanup_is_applied_at_once_as_one_undoable_edit() {
    use crate::molecule_builder::{
        cleanup::{relax, Scope},
        selection::Selection,
    };
    let mut fixture = EditorFixture::new("3\n\nO 0 0 0\nH 1.1 0 0\nH -0.2 1.05 0\n");
    let original = fixture.mol.pos.clone();
    // Whole structure, nothing held fixed: what the button runs.
    let result = relax(
        &fixture.mol,
        &Selection::default(),
        Scope::Whole,
        &std::sync::atomic::AtomicBool::new(false),
    )
    .unwrap();
    let expected = result.positions.clone();
    assert_ne!(expected, original);
    fixture.zmat.cleanup.preview = Some(result);
    fixture.frame(vec![], [1280.0, 720.0]);
    assert_eq!(fixture.mol.pos, expected, "no Accept step");
    assert!(fixture.zmat.cleanup.preview.is_none());
    assert_eq!(fixture.zmat.history.depth(), 1);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.pos, original);
    fixture.act(Action::Redo).unwrap();
    assert_eq!(fixture.mol.pos, expected);
}

fn click_cleanup(fixture: &mut EditorFixture) {
    bevy::tasks::AsyncComputeTaskPool::get_or_init(bevy::tasks::TaskPool::default);
    let atoms = fixture.mol.atoms.clone();
    fixture.click("Clean up geometry");
    assert_eq!(fixture.mol.atoms, atoms);
    let start = std::time::Instant::now();
    while fixture.zmat.cleanup_report.is_none() && start.elapsed().as_secs() < 10 {
        std::thread::sleep(std::time::Duration::from_millis(10));
        fixture.frame(vec![], [1280.0, 720.0]);
    }
    assert!(fixture.zmat.cleanup_report.is_some(), "cleanup timed out");
    assert_eq!(fixture.mol.atoms, atoms);
}

#[test]
fn the_cleanup_button_moves_only_unfrozen_atoms_with_one_click() {
    let mut fixture = EditorFixture::new("3\n\nO 0 0 0\nH 1.1 0 0\nH -0.2 1.05 0\n");
    fixture.zmat.selection.sync(&fixture.mol);
    fixture.zmat.selection.frozen.insert(0);
    let original = fixture.mol.pos.clone();
    click_cleanup(&mut fixture);
    assert_ne!(
        fixture.mol.pos, original,
        "{:?}",
        fixture.zmat.cleanup_report
    );
    assert_eq!(fixture.mol.pos[0], original[0]);
    assert_eq!(fixture.zmat.selection.frozen, [0].into());
    assert_eq!(fixture.zmat.history.depth(), 1);
}

#[test]
fn cleanup_keeps_interleaved_dummies_and_original_frozen_indices() {
    let mut fixture =
        EditorFixture::new("5\n\nX 0 0 0\nO 0 0 0\nH 1.1 0 0\nXx 3 0 0\nH -0.2 1.05 0\n");
    fixture.zmat.selection.sync(&fixture.mol);
    fixture.zmat.selection.frozen.insert(1);
    let before = fixture.mol.clone();
    click_cleanup(&mut fixture);
    assert!(matches!(fixture.zmat.cleanup_report, Some(Ok(_))), "{:?}", fixture.zmat.cleanup_report);
    assert_ne!(fixture.mol.pos[2], before.pos[2]);
    for i in [0, 1, 3] {
        assert_eq!(fixture.mol.pos[i], before.pos[i]);
    }
    assert_eq!(fixture.zmat.history.depth(), 1);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.atoms, before.atoms);
    assert_eq!(fixture.mol.pos, before.pos);
}

#[test]
fn cleanup_preserves_vacancies_and_their_axes_through_undo_redo() {
    let mut fixture = EditorFixture::new("2\n\nO 0 0 0\nH 1.1 0 0\n");
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    fixture.act(Action::Template(Default::default())).unwrap();
    let before = fixture.mol.clone();
    let sites = coordination::vacancies(&before);
    assert_eq!(sites.len(), 5);
    click_cleanup(&mut fixture);
    assert!(
        matches!(fixture.zmat.cleanup_report, Some(Ok(_))),
        "{:?}",
        fixture.zmat.cleanup_report
    );
    let after = fixture.mol.clone();
    assert_ne!(after.pos[0], before.pos[0]);
    assert_eq!(after.topology, before.topology);
    assert_eq!(coordination::vacancies(&after), sites);
    assert!(chelate::Shell::new(&after, 0).is_some());
    for (centre, site) in sites {
        let offset = before.pos[site] - before.pos[centre];
        assert!((after.pos[site] - after.pos[centre]).distance(offset) < 1e-6);
    }
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.pos, before.pos);
    assert_eq!(fixture.mol.topology, before.topology);
    fixture.act(Action::Redo).unwrap();
    assert_eq!(fixture.mol.pos, after.pos);
    assert_eq!(fixture.mol.topology, after.topology);
}

#[test]
fn cleanup_failure_leaves_the_entire_coordination_template_intact() {
    let mut fixture = EditorFixture::new("0\n\n");
    fixture.act(Action::Template(Default::default())).unwrap();
    fixture.zmat.selection.sync(&fixture.mol);
    fixture.zmat.selection.frozen.insert(0);
    let before = fixture.mol.clone();
    let depth = fixture.zmat.history.depth();
    click_cleanup(&mut fixture);
    assert!(matches!(fixture.zmat.cleanup_report, Some(Err(_))));
    assert_eq!(fixture.mol.pos, before.pos);
    assert_eq!(fixture.mol.topology, before.topology);
    assert_eq!(coordination::vacancies(&fixture.mol).len(), 6);
    assert_eq!(fixture.zmat.history.depth(), depth);
}

#[test]
fn cleanup_cannot_apply_if_the_frozen_set_changed_while_it_ran() {
    use crate::molecule_builder::cleanup::{relax, Scope};
    let mut fixture = EditorFixture::new("3\n\nO 0 0 0\nH 1.1 0 0\nH -0.2 1.05 0\n");
    let original = fixture.mol.pos.clone();
    fixture.zmat.cleanup.preview = Some(
        relax(
            &fixture.mol,
            &fixture.zmat.selection,
            Scope::Whole,
            &std::sync::atomic::AtomicBool::new(false),
        )
        .unwrap(),
    );
    fixture.zmat.selection.frozen.insert(0);
    assert!(fixture.act(Action::Cleanup).is_err());
    assert_eq!(fixture.mol.pos, original);
    assert_eq!(fixture.zmat.history.depth(), 0);
}

#[test]
fn hidden_and_frozen_atoms_can_be_restored_from_the_panel() {
    let mut fixture = EditorFixture::new("3\n\nO 0 0 0\nH 1.1 0 0\nH -0.2 1.05 0\n");
    fixture.zmat.selection.sync(&fixture.mol);
    fixture.zmat.selection.hidden = [0].into();
    fixture.zmat.selection.frozen = [1, 2].into();
    let original = fixture.mol.pos.clone();
    fixture.click("Show all atoms");
    assert!(fixture.zmat.selection.hidden.is_empty());
    fixture.click("Unfreeze all · 2");
    assert!(fixture.zmat.selection.frozen.is_empty());
    assert_eq!(fixture.mol.pos, original);
    assert_eq!(fixture.zmat.history.depth(), 0);
}

#[test]
fn clear_display_is_a_visible_button_and_undo_brings_the_atoms_back() {
    let mut fixture = EditorFixture::new("3\n\nO 0 0 0\nH 1.1 0 0\nH -0.2 1.05 0\n");
    fixture.click("Clear…");
    assert!(fixture.zmat.confirm_clear);
    fixture.click("Clear");
    assert!(fixture.mol.atoms.is_empty());
    // The load sync must not wipe the undo history for this edit.
    assert!(fixture.zmat.skip_next_sync);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.atoms, ["O", "H", "H"]);
}

#[test]
fn clicking_fragment_then_add_targets_the_existing_fragment_editor() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    fixture.click("OH");
    fixture.click("Add");
    assert_eq!(fixture.mol.atoms, ["C", "O", "H"]);
    let moving = fixture
        .zmat
        .placed_editor
        .moving
        .clone()
        .expect("placement must prepare the existing tool");
    assert_eq!(moving, [1, 2]);
    assert_eq!(fixture.zmat.placed_editor.picks, [0, 1, 2]);
    assert_eq!(fixture.zmat.history.depth(), 1);

    fixture.click("Fragment Editor ↗");
    assert!(fixture.editor.window_open);
    assert_eq!(fixture.editor.moving.as_deref(), Some(&[1, 2][..]));
    assert_eq!(fixture.editor.picks, [0, 1, 2]);
    assert!(
        fixture.zmat.placed_editor.moving.is_none(),
        "only one editor should own the preview"
    );

    // Use the original Fragment Editor's preparation and live geometry path.
    let mut placed = fixture.editor.clone();
    assert!(fragment_editor_prepare(
        &mut placed,
        &mut fixture.mol,
        &mut fixture.settings
    ));
    let host = fixture.mol.pos[0];
    let before = fixture.mol.pos.clone();
    placed.axis_len_target += 0.5;
    placed.angle_deg = 30.0;
    recompute_preview(&mut placed, &mut fixture.mol, &mut fixture.settings);
    assert_eq!(fixture.mol.pos[0], host);
    assert_ne!(fixture.mol.pos[1], before[1]);
    assert_ne!(fixture.mol.pos[2], before[2]);
    assert!(placed.status.is_none(), "{:?}", placed.status);
}

#[test]
fn replacement_prepares_the_new_fragment_without_reference_picking() {
    let mut fixture = EditorFixture::new("2\nCH\nC 0 0 0\nH 1.09 0 0\n");
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(1));
    fixture.zmat.frag_name = "-OH".into();
    fixture.act(Action::Replace).unwrap();
    assert_eq!(fixture.mol.atoms, ["C", "O", "H"]);
    assert_eq!(
        fixture.zmat.placed_editor.moving.as_deref(),
        Some(&[1, 2][..])
    );
    assert_eq!(fixture.zmat.placed_editor.picks, [0, 1, 2]);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.atoms, ["C", "H"]);
    assert!(fixture.zmat.placed_editor.moving.is_none());
}

#[test]
fn hydrogen_completion_and_deletion_share_one_chronological_undo_history() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    let original = fixture.mol.pos.clone();
    fixture.act(Action::Hydrogens).unwrap();
    assert_eq!(fixture.mol.atoms, ["C", "H", "H", "H", "H"]);
    let methane = fixture.mol.pos.clone();
    fixture.act(Action::Delete(1)).unwrap();
    assert_eq!(fixture.mol.atoms.len(), 4);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.pos, methane);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.atoms, ["C"]);
    assert_eq!(fixture.mol.pos, original);
    fixture.act(Action::Redo).unwrap();
    assert_eq!(fixture.mol.pos, methane);
}

#[test]
fn failed_replacement_keeps_geometry_and_redo_history() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    fixture.act(Action::ChangeElement(0, "N".into())).unwrap();
    fixture.act(Action::Undo).unwrap();
    let before = fixture.mol.pos.clone();
    let redo = fixture.zmat.history.next_redo().map(str::to_owned);
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    fixture.zmat.frag_name = "-OH".into();
    assert!(fixture.act(Action::Replace).is_err());
    assert_eq!(fixture.mol.atoms, ["C"]);
    assert_eq!(fixture.mol.pos, before);
    assert_eq!(fixture.zmat.history.next_redo(), redo.as_deref());
    assert_eq!(fixture.zmat.history.depth(), 0);
}

#[test]
fn changing_element_preserves_coordinates_and_can_be_undone() {
    let mut fixture = EditorFixture::new("2\nCH\nC 2 3 4\nH 3.09 3 4\n");
    let original = fixture.mol.pos.clone();
    fixture.act(Action::ChangeElement(1, "F".into())).unwrap();
    assert_eq!(fixture.mol.atoms, ["C", "F"]);
    assert_eq!(fixture.mol.pos, original);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.atoms, ["C", "H"]);
    assert_eq!(fixture.mol.pos, original);
}

#[test]
fn an_edit_during_a_placed_fragment_slider_move_keeps_the_move_first() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    fixture.zmat.frag_name = "-OH".into();
    fixture.act(Action::Add).unwrap();
    let placed = fixture.mol.pos.clone();
    assert!(fragment_editor_prepare(
        &mut fixture.zmat.placed_editor,
        &mut fixture.mol,
        &mut fixture.settings
    ));
    fixture.zmat.placed_editor.axis_len_target += 0.5;
    recompute_preview(
        &mut fixture.zmat.placed_editor,
        &mut fixture.mol,
        &mut fixture.settings,
    );
    let moved = fixture.mol.pos.clone();
    assert_ne!(moved, placed);
    // Delete the H: the slider move is applied first, as its own step.
    fixture.act(Action::Delete(2)).unwrap();
    assert_eq!(fixture.mol.atoms, ["C", "O"]);
    assert_eq!(fixture.mol.pos[..], moved[..2]);
    assert_eq!(fixture.zmat.history.depth(), 3);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.pos, moved);
    fixture.act(Action::Undo).unwrap();
    assert_eq!(fixture.mol.pos, placed);
}

#[test]
fn moving_a_placed_fragment_slider_does_not_shift_or_disable_the_panel() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    fixture.zmat.frag_name = "-OH".into();
    fixture.act(Action::Add).unwrap();
    fixture.frame(vec![], [1280.0, 720.0]);
    let before = fixture.frame(vec![], [1280.0, 720.0]);
    let tiles_before = label_rect(&before, "Built-in").expect("library row");
    let placed = fixture.mol.pos.clone();
    fixture.zmat.placed_editor.axis_len_target += 0.5;
    recompute_preview(
        &mut fixture.zmat.placed_editor,
        &mut fixture.mol,
        &mut fixture.settings,
    );
    assert_ne!(fixture.mol.pos, placed, "the slider must actually move the fragment");
    let after = fixture.frame(vec![], [1280.0, 720.0]);
    let tiles_after = label_rect(&after, "Built-in").expect("library row");
    assert_eq!(tiles_before, tiles_after, "panel content moved during the slider drag");
    assert!(label_rect(&after, "Apply or cancel the fragment adjustment before editing atoms.").is_none());
}

#[test]
fn editor_starts_floating_and_user_docking_preserves_geometry_history_and_fragment_target() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    assert!(!editor_docked(&fixture.ctx));
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    fixture.zmat.frag_name = "-OH".into();
    fixture.act(Action::Add).unwrap();
    let positions = fixture.mol.pos.clone();
    let moving = fixture.zmat.placed_editor.moving.clone();
    fixture.click("Dock");
    assert!(editor_docked(&fixture.ctx));
    let docked = fixture.frame(vec![], [1280.0, 720.0]);
    assert!(label_rect(&docked, "Float").is_some());
    fixture.click("Float");
    assert!(!editor_docked(&fixture.ctx));
    assert_eq!(fixture.mol.pos, positions);
    assert_eq!(fixture.zmat.placed_editor.moving, moving);
    assert_eq!(fixture.zmat.history.depth(), 1);
}

#[test]
fn main_tools_stay_visible_at_laptop_height_with_all_fragments_and_placed_editor() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    fixture.zmat.frag_name = "-Phenyl".into();
    fixture.act(Action::Add).unwrap();
    for height in [720.0, 600.0] {
        fixture.frame(vec![], [1280.0, height]);
        let output = fixture.frame(vec![], [1280.0, height]);
        for label in [
            "Undo",
            "Add missing H",
            "Clean up geometry",
            "Z-matrix ↗",
            "Fragment Editor ↗",
        ] {
            let rect = label_rect(&output, label).unwrap_or_else(|| panic!("Missing {label}"));
            assert!(
                rect.top() >= 0.0 && rect.bottom() <= height,
                "{label} is offscreen at height {height}: {rect:?}"
            );
            assert!(
                rect.right() <= 1280.0,
                "{label} overflows the editor: {rect:?}"
            );
        }
    }
}

#[test]
fn protein_backbone_preview_apply_undo_and_freeze_after_preview() {
    use crate::molecule_builder::{peptide::{self, Recipe},peptide_conformation as conf};
    let mut fixture=EditorFixture::new("0\n\n");
    let original=peptide::build(&Recipe{residues:peptide::parse_sequence("AKLA").unwrap(),..Default::default()},None).unwrap();
    fixture.act(Action::Peptide(Box::new(original))).unwrap();
    let before=fixture.mol.clone();
    let preview=conf::edit(&fixture.mol,2,Some(-60.0),Some(-40.0),None).unwrap();
    let moved=preview.moving[0];fixture.zmat.selection.frozen.insert(moved);
    assert!(fixture.act(Action::Peptide(Box::new(preview.clone()))).is_err());
    assert_eq!(fixture.mol.pos,before.pos);
    fixture.zmat.selection.frozen.clear();
    fixture.act(Action::Peptide(Box::new(preview))).unwrap();
    let after=fixture.mol.clone();assert_ne!(after.pos,before.pos);
    fixture.act(Action::Undo).unwrap();assert_eq!(fixture.mol.pos,before.pos);assert_eq!(fixture.mol.topology,before.topology);
    fixture.act(Action::Redo).unwrap();assert_eq!(fixture.mol.pos,after.pos);assert_eq!(fixture.mol.topology,after.topology);
}

#[test]
fn set_angles_button_fits_beside_add_and_replace() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    set_selected_atom(&mut fixture.zmat, &fixture.mol.atoms, Some(0));
    // The app's text sizes (ui.rs), not egui's smaller defaults.
    fixture.ctx.all_styles_mut(|style| {
        style.text_styles = [
            (egui::TextStyle::Heading, egui::FontId::proportional(22.0)),
            (egui::TextStyle::Body, egui::FontId::proportional(16.0)),
            (egui::TextStyle::Monospace, egui::FontId::monospace(15.0)),
            (egui::TextStyle::Button, egui::FontId::proportional(16.0)),
            (egui::TextStyle::Small, egui::FontId::proportional(13.0)),
        ]
        .into();
    });
    fixture.frame(vec![], [1280.0, 720.0]);
    let output = fixture.frame(vec![], [1280.0, 720.0]);
    fn find(shape: &egui::Shape, label: &str, clip: egui::Rect) -> Option<(egui::Rect, egui::Rect)> {
        match shape {
            egui::Shape::Text(t) if t.galley.text() == label => {
                Some((egui::Rect::from_min_size(t.pos, t.galley.size()), clip))
            }
            egui::Shape::Vec(v) => v.iter().find_map(|s| find(s, label, clip)),
            _ => None,
        }
    }
    let locate = |label: &str| {
        output
            .shapes
            .iter()
            .find_map(|s| find(&s.shape, label, s.clip_rect))
            .unwrap_or_else(|| panic!("no {label:?} button"))
    };
    let (orientation, clip) = locate("Set Angles ↗");
    let (add, _) = locate("Add");
    assert!(
        clip.contains_rect(orientation),
        "Set Angles text {orientation:?} is clipped by {clip:?}"
    );
    assert!(
        (orientation.center().y - add.center().y).abs() < 1.0,
        "Set Angles wrapped below Add: {orientation:?} vs {add:?}"
    );
}

#[test]
fn docked_title_has_its_own_line_above_formula_and_buttons() {
    let mut fixture = EditorFixture::new("1\ncarbon\nC 0 0 0\n");
    let mut state = panel_state(&fixture.ctx);
    state.docked = true;
    store_panel_state(&fixture.ctx, state);
    fixture.frame(vec![], [1280.0, 720.0]);
    let output = fixture.frame(vec![], [1280.0, 720.0]);
    let title = label_rect(&output, "Molecular Editor").expect("docked title");
    let formula = label_rect(&output, "C  ·  1 atoms").expect("formula");
    let close = label_rect(&output, "×").expect("close button");
    assert!(formula.top() >= title.bottom(), "{title:?} {formula:?}");
    assert!(close.top() >= title.bottom(), "{title:?} {close:?}");
    assert!((formula.center().y - close.center().y).abs() < 2.0);
}

#[test]
fn single_atom_controls_are_in_view_and_turn_only_the_new_bond() {
    for dock in [false, true] {
        let mut f = EditorFixture::new("1\n\nC 4 5 6\n");
        restore_editor_docking(&f.ctx, dock);
        set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(0));
        f.click("H");
        f.click("Add");
        for height in [720.0, 600.0] {
            for _ in 0..4 {
                f.frame(vec![], [1280.0, height]);
            }
            let output = f.frame(vec![], [1280.0, height]);
            for label in ["Newly Placed Atom", "Bond length (Å)", "Tilt (°)", "Rotate (°)", "Apply"] {
                assert!(output.shapes.iter().any(|s| {
                    let egui::Shape::Text(text) = &s.shape else { return false };
                    text.galley.text() == label && s.clip_rect.contains_rect(
                        egui::Rect::from_min_size(text.pos, text.galley.size())
                    )
                }), "Clipped {label} at {height} (docked={dock})");
            }
        }
        let placed = f.mol.pos.clone();
        let host = Vec3::new(4.0, 5.0, 6.0);
        let e = &mut f.zmat.placed_editor;
        e.angle_deg = 90.0;
        recompute_preview(e, &mut f.mol, &mut f.settings);
        let initial = placed[1] - host;
        assert!(initial.dot(f.mol.pos[1] - host).abs() < 1e-5);
        assert!(e.status.is_none());
        e.axis_len_target = 1.65;
        e.bend_angle_deg = 60.0;
        recompute_preview(e, &mut f.mol, &mut f.settings);
        assert_eq!(f.mol.pos[0], host);
        assert!((f.mol.pos[1].distance(host) - 1.65).abs() < 1e-5);
        let moved = f.mol.pos.clone();
        f.click("Apply");
        assert!((f.zmat.zmat[1].bond_len - 1.65).abs() < 1e-5);
        f.click("Apply");
        assert_eq!(f.zmat.history.depth(), 2, "unchanged Apply is a no-op");
        f.act(Action::Undo).unwrap();
        assert_eq!(f.mol.pos, placed);
        f.act(Action::Redo).unwrap();
        assert_eq!(f.mol.pos, moved);
    }
}

#[test]
fn singly_bonded_oxygen_uses_the_bent_angle_and_keeps_a_working_azimuth() {
    let mut f = EditorFixture::new("2\n\nO 4 5 6\nH 4.96 5 6\n");
    let host = f.mol.pos.clone();
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(0));
    choose_atom(&mut f.zmat, "H");
    f.act(Action::Add).unwrap();
    let placed = f.mol.pos.clone();
    assert_eq!(&placed[..2], &host);
    assert!((f.zmat.zmat[2].angle_deg - 104.5).abs() < 1e-3);
    assert!(placed[1].distance(placed[2]) > 1.45);
    f.click("Fragment Editor ↗");
    let e = &mut f.editor;
    assert!(fragment_editor_prepare(e, &mut f.mol, &mut f.settings));
    e.angle_deg = 120.0;
    recompute_preview(e, &mut f.mol, &mut f.settings);
    assert!(f.mol.pos[2].distance(placed[2]) > 1.0);
    e.bend_angle_deg = 100.0;
    recompute_preview(e, &mut f.mol, &mut f.settings);
    assert!((Vec3::X.angle_between(f.mol.pos[2] - host[0]).to_degrees() - 100.0).abs() < 1e-3);
    assert_eq!(&f.mol.pos[..2], &host);
    revert_preview(e, &mut f.mol, &mut f.settings);
    assert_eq!(f.mol.pos, placed);
}

#[test]
fn picked_references_survive_preview_apply_and_restore() {
    let mut f = EditorFixture::new("3\n\nC 1 1 1\nC 1 2.5 1\nC 2 3.2 1.4\n");
    let host = f.mol.pos.clone();
    choose_atom(&mut f.zmat, "F");
    f.zmat.new_angle_deg = 111.0;
    f.zmat.new_dihedral_deg = 62.0;
    f.zmat.add_atom_active = true;
    f.zmat.add_atom_picks = vec![1, 0, 2];
    f.frame(vec![], [1280.0, 720.0]);
    f.frame(vec![], [1280.0, 720.0]);
    let placed = f.mol.pos.clone();
    assert_eq!(f.zmat.placed_editor.picks, [1, 3, 0]);
    let (a, d) = attach::internal_from_direction(host[1], host[0], host[2], placed[3] - host[1]);
    assert!((a - 111.0).abs() < 1e-3 && (d - 62.0).abs() < 1e-3);
    f.zmat.placed_editor.bend_angle_deg = 124.5;
    f.zmat.placed_editor.angle_deg = 30.0;
    f.zmat.placed_editor.axis_len_target = 1.4;
    recompute_preview(&mut f.zmat.placed_editor, &mut f.mol, &mut f.settings);
    assert_eq!(&f.mol.pos[..3], &host);
    f.click("Apply");
    let row = &f.zmat.zmat[3];
    assert_eq!((row.bond_ref, row.angle_ref, row.dihedral_ref), (Some(2), Some(1), Some(3)));
    assert!((row.angle_deg - 124.5).abs() < 1e-3 && (row.bond_len - 1.4).abs() < 1e-5);
    f.click("Restore original");
    assert_eq!(f.mol.pos, placed);
    assert!((f.zmat.zmat[3].dihedral_deg - 62.0).abs() < 1e-3);
}

#[test]
fn replacement_can_bend_a_linear_bond_and_preserves_explicit_chemistry() {
    let mut f = EditorFixture::new("3\n\nH 0 0 -1.07\nC 0 0 0\nO 0 0 1.22\n");
    let mut t = crate::molecule_builder::topology::Topology::from_molecule(&f.mol);
    t.bonds = vec![(0, 1, 1), (1, 2, 2)];
    f.mol.topology = Some(t);
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(0));
    choose_atom(&mut f.zmat, "Cl");
    f.act(Action::Replace).unwrap();
    assert_eq!(f.mol.atoms, ["C", "O", "Cl"]);
    assert_eq!(f.mol.topology.as_ref().unwrap().bonds, [(0, 1, 2), (0, 2, 1)]);
    assert!(f.mol.pos[2].normalize().distance(Vec3::NEG_Z) < 1e-5);
    let e = &mut f.zmat.placed_editor;
    assert!(fragment_editor_prepare(e, &mut f.mol, &mut f.settings));
    e.bend_angle_deg = 100.0;
    recompute_preview(e, &mut f.mol, &mut f.settings);
    assert!((Vec3::Z.angle_between(f.mol.pos[2]).to_degrees() - 100.0).abs() < 1e-3);
    assert_eq!(f.mol.pos[1], Vec3::Z * 1.22);
    assert!(e.status.is_none());
}

#[test]
fn loading_a_new_structure_retires_both_adjustment_targets_even_at_equal_atom_counts() {
    let mut f = EditorFixture::new("1\n\nC 2 3 4\n");
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(0));
    choose_atom(&mut f.zmat, "H");
    f.act(Action::Add).unwrap();
    f.zmat.skip_next_sync = false;
    f.editor = f.zmat.placed_editor.clone();
    f.editor.window_open = true;
    let mut app = App::new();
    app.add_message::<MoleculeChanged>()
        .insert_resource(f.zmat)
        .insert_resource(f.editor)
        .insert_resource(Molecule::from_xyz("2\n\nF 3 4 0\nF 3 4 1.4\n"))
        .add_systems(Update, sync_builder_on_structure_load);
    app.world_mut().write_message(MoleculeChanged::parse_xyz(true));
    app.update();
    assert!(app.world().resource::<EditorRotateState>().session_origin.is_none());
    assert!(app.world().resource::<ZMatrixBuilderState>().placed_editor.moving.is_none());
}

#[test]
fn coordination_controls_fill_an_octahedron_and_undo_every_site_together() {
    for docked in [false, true] {
        let mut f = EditorFixture::new("0\n\n");
        restore_editor_docking(&f.ctx, docked);
        f.click("Coordination");
        f.click("Place template");
        assert_eq!(f.mol.atoms, ["Fe", "X", "X", "X", "X", "X", "X"]);
        assert_eq!(f.zmat.selected_index, Some(1));
        let skeleton = f.mol.clone();
        f.click("CO");
        f.click("Fill all");
        assert_eq!(f.mol.atoms, ["Fe", "C", "C", "C", "C", "C", "C", "O", "O", "O", "O", "O", "O"]);
        assert_eq!(&f.mol.pos[..7], &skeleton.pos);
        let full = f.mol.clone();
        let topology = full.topology.as_ref().unwrap();
        assert_eq!(topology.bonds.len(), 12);
        let fe_o_distance = 2.0 + 1.14; // Fe-C site distance plus the C-O bond.
        for i in 1..=6 {
            assert!(topology.bonds.contains(&(i, i + 6, 3)));
            assert!((full.pos[i + 6].length() - fe_o_distance).abs() < 1e-5);
        }
        assert_eq!(f.zmat.history.depth(), 2);
        f.click("Undo");
        assert_eq!(f.mol.topology, skeleton.topology);
        assert_eq!(f.mol.pos, skeleton.pos);
        f.click("Redo");
        assert_eq!(f.mol.topology, full.topology);
        assert_eq!(f.mol.pos, full.pos);
    }
}

#[test]
fn coordination_mixed_ligands_preserve_all_other_sites_and_the_adjustment_target() {
    let mut f = EditorFixture::new("0\n\n");
    f.click("Coordination");
    f.click("Place template");
    let shell = f.mol.pos.clone();
    f.click("X4");
    f.click("Cl");
    f.click("Fill site");
    assert_eq!(f.mol.atoms[3], "Cl");
    assert_eq!(f.mol.pos, shell);
    assert_eq!(f.zmat.placed_editor.picks[..2], [0,3]);
    assert_eq!(f.zmat.zmat[3].bond_ref, Some(1));
    let state = &mut f.zmat.placed_editor;
    assert!(fragment_editor_prepare(state, &mut f.mol, &mut f.settings));
    state.axis_len_target = 2.3;
    recompute_preview(state, &mut f.mol, &mut f.settings);
    assert!((f.mol.pos[3].length()-2.3).abs() < 1e-5);
    for (i,p) in shell.iter().enumerate() {
        if i != 3 { assert_eq!(f.mol.pos[i], *p); }
    }
    let before = f.mol.pos.clone();
    f.zmat.selection.frozen.insert(3);
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(2));
    f.zmat.frag_name = "Ligand: NH3".into();
    f.act(Action::Replace).unwrap();
    assert_eq!(f.zmat.selection.frozen, [3].into());
    assert_eq!(&f.mol.pos[..7], &before);
    assert_eq!(f.mol.atoms, ["Fe", "X", "N", "Cl", "X", "X", "X", "H", "H", "H"]);
    assert_eq!(f.zmat.placed_editor.moving, Some(vec![2,7,8,9]));
    assert_eq!(f.mol.bonds.len(), 9);
    f.zmat.frag_name = "Ligand: CO".into();
    f.act(Action::Fill {site: 1, all: true}).unwrap();
    assert_eq!(f.mol.atoms.len(), 14);
    assert_eq!(f.mol.atoms[3], "Cl");
    assert_eq!(f.mol.atoms[2], "N");
    assert!(coordination::vacancies(&f.mol).is_empty());
    assert_eq!(&f.mol.pos[..7], &before);
}

#[test]
fn coordination_change_metal_and_fill_from_other_libraries_keep_explicit_bonds() {
    let mut f = EditorFixture::new("0\n\n");
    f.act(Action::Template(Default::default())).unwrap();
    let shell = f.mol.clone();
    f.act(Action::ChangeElement(0, "Ru".into())).unwrap();
    assert_eq!(f.mol.bonds, shell.bonds);
    assert_eq!(coordination::vacancies(&f.mol).len(), 6);
    f.zmat.selection.frozen.insert(1);
    f.zmat.frag_name = "-CH3".into();
    assert!(f.act(Action::Fill {site: 5, all: true}).is_err());
    assert_eq!(f.zmat.history.depth(), 2);
    f.zmat.selection.frozen.clear();
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(5));
    f.act(Action::Add).unwrap();
    assert_eq!(f.mol.atoms[5], "C");
    assert_eq!(f.mol.bonds.len(), 9);
    assert_eq!(coordination::vacancies(&f.mol).len(), 5);
    assert_eq!(&f.mol.pos[..7], &shell.pos);
}

#[test]
fn coordination_ligands_added_directly_keep_their_axis_and_internal_bonds() {
    for l in coordination::LIGANDS {
        let mut f = EditorFixture::new("Fe 3 4 5");
        set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(0));
        f.zmat.frag_name = format!("Ligand: {}", l.name);
        f.act(Action::Add).unwrap();
        let mol = &f.mol;
        let t = mol.topology.as_ref().unwrap();
        assert_eq!(t.bonds.len(), l.bonds.len()+1);
        assert_eq!(mol.pos[0],Vec3::new(3.,4.,5.));
        let axis = (mol.pos[1]-mol.pos[0]).normalize();
        let (_, symbols, xyz) = parse_xyz_angstrom(l.xyz);
        assert_eq!(mol.atoms[1],symbols[0]);
        for i in 0..symbols.len() {
            let placed = (1..mol.pos.len()).any(|j| {
                mol.atoms[j] == symbols[i] && ((mol.pos[j]-mol.pos[1]).dot(axis)-xyz[i][2] as f32).abs()<1e-4
            });
            assert!(placed, "{} donor orientation for atom {i}", l.name);
        }
        for &(i,j,_) in &t.bonds[1..] {
            assert!(mol.pos[i].distance(mol.pos[j]) < 1.8,"{} incorrect bond {i}-{j}",l.name);
        }
    }
}

#[test]
fn a_stretched_explicit_bond_still_identifies_the_replacement_host() {
    let mut f = EditorFixture::new("Pt 1 4 0\nCl 1 7.5 0");
    let mut t = crate::molecule_builder::topology::Topology::from_molecule(&f.mol);
    t.bonds = vec![(0,1,0)];
    f.mol.topology = Some(t);
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(1));
    choose_atom(&mut f.zmat,"Br");
    f.act(Action::Replace).unwrap();
    assert_eq!(f.mol.atoms, ["Pt","Br"]);
    assert_eq!(f.mol.pos[0],Vec3::new(1.,4.,0.));
    assert!((f.mol.pos[1]-f.mol.pos[0]).normalize().distance(Vec3::Y)<1e-5);
    assert_eq!(f.zmat.placed_editor.picks[..2],[0,1]);
}

#[test]
fn single_atom_bad_length_cannot_apply_a_stale_preview_and_reset_keeps_the_target() {
    let mut f = EditorFixture::new("C 5.2 -1.7 2.4");
    set_selected_atom(&mut f.zmat, &f.mol.atoms, Some(0));
    f.click("Cl");
    f.click("Add");
    for _ in 0..3 {
        f.frame(vec![], [1280.0, 720.0]);
    }
    assert_eq!(f.mol.atoms, ["C", "Cl"]);
    let placed = f.mol.pos.clone();
    let state = &mut f.zmat.placed_editor;
    assert!(fragment_editor_prepare(state, &mut f.mol, &mut f.settings));
    state.axis_len_target = 2.13;
    recompute_preview(state, &mut f.mol, &mut f.settings);
    assert_ne!(f.mol.pos, placed);
    state.axis_len_target = -0.5;
    recompute_preview(state, &mut f.mol, &mut f.settings);
    assert!(state.status.is_some());
    assert_eq!(f.mol.pos, placed);
    assert!(!commit_placed_preview(&mut f.zmat, &mut f.mol, &mut f.settings));
    for _ in 0..3 {
        f.frame(vec![], [1280.0, 720.0]);
    }
    let output = f.frame(vec![], [1280.0, 720.0]);
    assert!(output.shapes.iter().any(|s| {
        let egui::Shape::Text(text) = &s.shape else { return false };
        text.galley.text() == "Cancel" && s.clip_rect.contains_rect(
            egui::Rect::from_min_size(text.pos, text.galley.size())
        )
    }), "The invalid length message hid Cancel");
    f.click("Cancel");
    f.frame(vec![], [1280.0, 720.0]);
    assert!(f.zmat.placed_editor.status.is_none());
    f.zmat.placed_editor.angle_deg = 60.0;
    recompute_preview(&mut f.zmat.placed_editor, &mut f.mol, &mut f.settings);
    assert_ne!(f.mol.pos, placed);
    f.click("Reset");
    assert_eq!(f.mol.pos, placed);
    assert_eq!(f.zmat.placed_editor.picks, [0, 1, 0]);
    f.click("Restore original");
    assert_eq!(f.zmat.history.depth(), 1);
}

#[test]
fn picking_three_references_closes_settings_and_shows_the_atom_adjustment() {
    let mut f = EditorFixture::new("C 1 1 1\nC 1 2.5 1\nC 2 3.2 1.4");
    set_selected_atom(&mut f.zmat,&f.mol.atoms,Some(0));
    f.zmat.selection.click(Some(0),false);
    f.click("F");
    f.click("Set Angles ↗");
    f.click("Pick references…");
    assert!(f.zmat.add_atom_active);
    for pick in [1,0,2] {
        collect_add_atom_pick(&mut f.zmat,&f.mol.atoms,Some(pick));
        f.frame(vec![],[1280.,720.]);
    }
    assert_eq!(f.mol.atoms, ["C","C","C","F"]);
    assert_eq!(f.zmat.placed_editor.picks, [1,3,0]);
    assert!(f.zmat.selection.atoms.is_empty());
    assert!(!panel_state(&f.ctx).placement_open);
    f.frame(vec![],[1280.,720.]);
    let ui = f.frame(vec![],[1280.,720.]);
    assert!(label_rect(&ui,"Newly Placed Atom").is_some());
}
