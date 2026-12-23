//! The molecule/cluster editor, using the existing placement and fragment tools.
//! Layout preferences live in egui, never in a molecular undo snapshot.

use super::*;
use crate::molecule::{atomic_number, composition, element_symbol, is_dummy};
use crate::molecule_builder::{chelate, coordination};
use crate::structure_history::StructureHistory;
use crate::trajectory::TrajectoryState;

#[path = "coordination_panel.rs"]
mod coordination_panel;
#[path = "chelate_panel.rs"]
mod chelate_panel;

const ACCENT: egui::Color32 = egui::Color32::from_rgb(104, 174, 255);
const COMMON_ATOMS: &[&str] = &["H", "C", "N", "O", "S", "F", "Cl"];
const FRAGMENT_COLUMNS: usize = 4;
// Library fragments left off the palette: -SH is -OH with O changed to S.
const HIDDEN_FRAGMENTS: &[&str] = &["-SH"];
const FRAGMENT_TILE_HEIGHT: f32 = 26.0;
// One text size for the fragment tiles and the library row above them.
const FRAGMENT_TILE_FONT: f32 = 13.5;
// Add and Replace are both primary actions, told apart by colour.
const ADD_FILL: egui::Color32 = egui::Color32::from_rgb(38, 96, 159);
const REPLACE_FILL: egui::Color32 = egui::Color32::from_rgb(168, 98, 32);

#[derive(Clone, Copy, PartialEq, Default)]
enum Library {
    #[default]
    BuiltIn,
    Personal,
    Coordination,
}

#[derive(Clone, Default)]
struct PanelState {
    docked: bool,
    close_requested: bool,
    search: String,
    library: Library,
    template: coordination::Template,
    configure_chelate: bool,
    placement_open: bool,
    reveal_adjustment: bool,
    last_body_height: f32,
    last_form_height: f32,
    save_fragment: super::super::custom_fragments::SaveForm,
    status: String,
}

fn panel_state(ctx: &egui::Context) -> PanelState {
    ctx.data_mut(|data| {
        data.get_temp_mut_or_default::<PanelState>(egui::Id::new("molecular_editor_layout"))
            .clone()
    })
}

fn store_panel_state(ctx: &egui::Context, state: PanelState) {
    ctx.data_mut(|data| data.insert_temp(egui::Id::new("molecular_editor_layout"), state));
}

pub(crate) fn restore_editor_docking(ctx: &egui::Context, docked: bool) {
    let mut state = panel_state(ctx);
    state.docked = docked;
    store_panel_state(ctx, state);
}

pub(crate) fn editor_docked(ctx: &egui::Context) -> bool {
    panel_state(ctx).docked
}

pub(crate) fn take_close_request(ctx: &egui::Context) -> bool {
    let mut state = panel_state(ctx);
    let close = std::mem::take(&mut state.close_requested);
    store_panel_state(ctx, state);
    close
}

fn style_panel(ui: &mut egui::Ui) {
    let style = ui.style_mut();
    style.spacing.item_spacing = egui::vec2(8.0, 8.0);
    style.spacing.button_padding = egui::vec2(10.0, 6.0);
    style.spacing.interact_size.y = 30.0;
    style.visuals.selection.bg_fill = egui::Color32::from_rgb(35, 75, 117);
    style.visuals.selection.stroke = egui::Stroke::new(1.0, ACCENT);
    for widget in [
        &mut style.visuals.widgets.inactive,
        &mut style.visuals.widgets.hovered,
        &mut style.visuals.widgets.active,
    ] {
        widget.corner_radius = egui::CornerRadius::same(6);
    }
}

fn card(ui: &egui::Ui) -> egui::Frame {
    egui::Frame::new()
        .fill(ui.visuals().faint_bg_color)
        .stroke(ui.visuals().widgets.noninteractive.bg_stroke)
        .corner_radius(8)
        .inner_margin(10)
}

#[derive(Clone)]
enum Action {
    Peptide(Box<super::super::peptide::Build>),
    Template(coordination::Template),
    BeginChelate(usize, chelate::Plan),
    BeginMixed(usize),
    PlaceChelate,
    Fill { site: usize, all: bool },
    Place,
    Add,
    Replace,
    Delete(usize),
    ChangeElement(usize, String),
    Hydrogens,
    Cleanup,
    Undo,
    Redo,
    References,
}

fn pending_fragment_edit(
    state: &EditorRotateState,
    zmat: &ZMatrixBuilderState,
    mol: &Molecule,
) -> bool {
    [state, &zmat.placed_editor].iter().any(|editor| {
        editor
            .base_pos
            .as_ref()
            .is_some_and(|base| base != &mol.pos)
    })
}

/// Only the main editor receives these shortcuts. A text field, popup or the
/// independent Fragment Editor keeps ownership of its keyboard interaction.
fn shortcut_action(ui: &egui::Ui, available: bool, zmat: &ZMatrixBuilderState) -> Option<Action> {
    if !available
        || ui.ctx().egui_wants_keyboard_input()
        || ui.ctx().any_popup_open()
        || !ui.rect_contains_pointer(ui.max_rect())
    {
        return None;
    }
    ui.input_mut(|input| {
        if input.consume_key(
            egui::Modifiers::COMMAND.plus(egui::Modifiers::SHIFT),
            egui::Key::Z,
        ) {
            Some(Action::Redo)
        } else if input.consume_key(egui::Modifiers::COMMAND, egui::Key::Z) {
            Some(Action::Undo)
        } else if zmat.chelating.is_none()
            && input.consume_key(egui::Modifiers::NONE, egui::Key::Delete)
        {
            zmat.selected_index.map(Action::Delete)
        } else {
            None
        }
    })
}

pub(super) fn contents(
    ui: &mut egui::Ui,
    editor: &mut EditorRotateState,
    zmat: &mut ZMatrixBuilderState,
    mol: &mut Molecule,
    settings: &mut MolSettings,
    history: &mut StructureHistory,
    traj: &mut TrajectoryState,
) -> BuilderChange {
    let mut panel = panel_state(ui.ctx());
    if zmat.selection.sync(mol) {
        settings.geometry_dirty = true;
    }
    let original_style = ui.style().clone();
    // Only the separate Fragment Editor window blocks the panel. Moving the
    // newly placed fragment with its sliders does not: the panel must not
    // change under the slider, and any edit applies that move first.
    let pending = editor.base_pos.as_ref().is_some_and(|base| base != &mol.pos);
    let available = !pending && !traj.playing && !zmat.confirm_clear;
    let mut action = shortcut_action(
        ui,
        available && !editor.active && !zmat.add_atom_active,
        zmat,
    );

    ui.scope(|ui| {
        style_panel(ui);
        header(ui, &mut panel, zmat, mol, history, available, &mut action);
        selection(ui, zmat, mol, settings, available, &mut action);

        // Reserve the footer before laying out the scroll area: its controls
        // never disappear behind a long library or the placed-fragment form.
        let remaining = ui.available_rect_before_wrap();
        let footer_height = 116.0;
        let body_bottom = (remaining.bottom() - footer_height - 8.0).max(remaining.top() + 80.0);
        let body_rect =
            egui::Rect::from_min_max(remaining.min, egui::pos2(remaining.right(), body_bottom));
        let footer_rect = egui::Rect::from_min_max(
            egui::pos2(remaining.left(), body_bottom + 8.0),
            egui::pos2(
                remaining.right(),
                (body_bottom + 8.0 + footer_height).max(remaining.bottom()),
            ),
        );

        let mut body = ui.new_child(
            egui::UiBuilder::new()
                .id_salt("modern_editor_body")
                .max_rect(body_rect),
        );
        egui::ScrollArea::vertical()
            .id_salt("modern_editor_scroll")
            .auto_shrink([false, false])
            .max_height(body_rect.height())
            .show(&mut body, |ui| {
                if traj.playing {
                    ui.label("Pause trajectory playback to edit this structure.");
                }
                ui.add_enabled_ui(available && !zmat.add_atom_active, |ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing.x = 4.0;
                        ui.spacing_mut().button_padding.x = 4.0;
                        let text = |s: &str| egui::RichText::new(s).size(12.5);
                        ui.selectable_value(&mut panel.library, Library::BuiltIn, text("Built-in"));
                        ui.selectable_value(&mut panel.library, Library::Personal, text("My fragments"));
                        if ui.selectable_value(&mut panel.library, Library::Coordination, text("Coordination"))
                            .on_hover_text("Coordination geometries and ligands")
                            .changed() && coordination::ligand(&zmat.frag_name).is_none()
                        {
                            zmat.frag_name = "Ligand: CO".into();
                        }
                        if ui
                            .selectable_label(false, text("Peptide Builder…"))
                            .on_hover_text("Build peptides and edit residues")
                            .clicked()
                        {
                            zmat.peptide.open = true;
                        }
                    });
                    if panel.library == Library::Coordination {
                        coordination_panel::show(ui, &mut panel, zmat, mol, &mut action);
                        return;
                    }
                    zmat.chelating = None;
                    panel.configure_chelate = false;
                    if panel.library == Library::Personal {
                        ui.add(
                            egui::TextEdit::singleline(&mut panel.search)
                                .hint_text("Search my fragments")
                                .desired_width(f32::INFINITY),
                        );
                        let moving = zmat
                            .placed_editor
                            .moving
                            .as_deref()
                            .or(editor.moving.as_deref());
                        super::super::custom_fragments::show(
                            ui,
                            &mut zmat.custom_fragments,
                            &mut panel.save_fragment,
                            &mut zmat.frag_name,
                            mol,
                            zmat.selected_index,
                            moving,
                            &panel.search,
                        );
                    } else {
                        palette(ui, zmat);
                    }
                    placement_controls(ui, &mut panel, zmat, mol, &mut action);
                });
                reference_controls(ui, &mut panel, zmat, editor, mol, available, &mut action);

                if let Some(error) = &zmat.last_error {
                    ui.colored_label(egui::Color32::LIGHT_RED, error);
                }
                if let Some(report) = &zmat.cleanup_report {
                    match report {
                        Ok(message) => {
                            ui.small(message);
                        }
                        Err(message) => {
                            ui.colored_label(egui::Color32::LIGHT_RED, message);
                        }
                    }
                }
                crate::molecule_builder::hydrogens::report(ui, &zmat.hydrogen_state);

                // This is the existing form, with its original style restored.
                // Its sliders, state, Apply/Cancel/Reset and geometry code are
                // deliberately shared, not copied or restyled.
                let form = ui.scope(|ui| {
                    ui.set_style(original_style.clone());
                    placed_fragment_editor(ui, zmat, mol, settings);
                });
                let shrank = body_rect.height() + 1.0 < panel.last_body_height;
                panel.last_body_height = body_rect.height();
                // A validation message above the sliders must not push
                // Cancel or Reset below the visible part of the editor.
                let grew = form.response.rect.height() > panel.last_form_height + 1.0;
                panel.last_form_height = form.response.rect.height();
                if std::mem::take(&mut panel.reveal_adjustment)
                    || ((shrank || grew) && zmat.placed_editor.placed_atom().is_some())
                {
                    form.response.scroll_to_me_animation(None, egui::style::ScrollAnimation::none());
                }
            });

        let mut footer_ui = ui.new_child(
            egui::UiBuilder::new()
                .id_salt("modern_editor_footer")
                .max_rect(footer_rect),
        );
        footer(
            &mut footer_ui,
            &panel,
            editor,
            zmat,
            mol,
            available,
            &mut action,
        );
        ui.allocate_rect(remaining, egui::Sense::hover());
    });

    // A finished cleanup is applied straight away, as one undoable step.
    if let Some(error) = zmat.cleanup.take_error() {
        zmat.cleanup_report = Some(Err(error));
    }
    if action.is_none() && available && zmat.cleanup.ready(mol) {
        action = Some(Action::Cleanup);
    }
    let mut change = BuilderChange::None;
    if let Some(action) = action {
        let picked = matches!(action, Action::References);
        match perform(action, editor, zmat, mol, settings, traj) {
            Ok(Some((result, message))) => {
                change = result;
                panel.status = message;
                panel.reveal_adjustment = zmat.placed_editor.moving.is_some();
                if picked {
                    panel.placement_open = false;
                }
            }
            Ok(None) => {}
            Err(error) => zmat.last_error = Some(error),
        }
    }
    store_panel_state(ui.ctx(), panel);
    change
}

fn header(
    ui: &mut egui::Ui,
    panel: &mut PanelState,
    zmat: &mut ZMatrixBuilderState,
    mol: &Molecule,
    history: &mut StructureHistory,
    available: bool,
    action: &mut Option<Action>,
) {
    let comp = composition(&mol.atoms);
    // The floating window shows the title in its title bar; docked, it gets
    // a line of its own above the formula and the Dock and close buttons.
    if panel.docked {
        ui.label(egui::RichText::new("Molecular Editor").size(21.0).strong());
    }
    ui.horizontal(|ui| {
        // Formula and atom count share the row with Dock and close; an empty
        // structure has nothing to summarise.
        if comp.natoms > 0 {
            let summary = format!(
                "{}  ·  {} atoms",
                comp.formula.replace(" : ", ""),
                comp.natoms
            );
            let response = ui.label(egui::RichText::new(summary).color(ACCENT));
            if let Some(mass) = comp.mass_amu {
                response.on_hover_text(format!("Molecular weight: {mass:.3} g/mol"));
            } else if !comp.unknown.is_empty() {
                response.on_hover_text(format!("Unknown elements: {}", comp.unknown.join(", ")));
            }
        }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.small_button("×").on_hover_text("Close editor").clicked() {
                panel.close_requested = true;
            }
            if ui
                .small_button(if panel.docked { "Float" } else { "Dock" })
                .clicked()
            {
                panel.docked = !panel.docked;
            }
        });
    });
    ui.horizontal_wrapped(|ui| {
        if ui
            .add_enabled(
                available && zmat.history.next_undo().is_some(),
                egui::Button::new("Undo"),
            )
            .on_hover_text(
                zmat.history
                    .next_undo()
                    .map(|s| format!("Undo: {s}\nCtrl/Cmd+Z over this panel"))
                    .unwrap_or_else(|| "Nothing to undo".into()),
            )
            .clicked()
        {
            *action = Some(Action::Undo);
        }
        if ui
            .add_enabled(
                available && zmat.history.next_redo().is_some(),
                egui::Button::new("Redo"),
            )
            .on_hover_text(
                zmat.history
                    .next_redo()
                    .map(|s| format!("Redo: {s}"))
                    .unwrap_or_else(|| "Nothing to redo".into()),
            )
            .clicked()
        {
            *action = Some(Action::Redo);
        }
        ui.add_enabled_ui(available && !mol.atoms.is_empty(), |ui| {
            // Short labels keep this row, and so the panel, narrow.
            ui.menu_button("Save", |ui| {
                // Every option also keeps this version in the editing history.
                // File names are chosen in the save dialog.
                let name = "structure";
                let mut saved = None;
                if ui.button("Copy XYZ to clipboard").clicked() {
                    ui.ctx()
                        .copy_text(super::super::export::xyz_text(mol, name));
                    saved = Some("Copied XYZ to the clipboard".to_owned());
                }
                if ui.button("Save XYZ file…").clicked() {
                    saved = save_text_file(
                        &format!("{name}.xyz"),
                        ("XYZ", &["xyz"]),
                        &super::super::export::xyz_text(mol, name),
                    );
                }
                if ui.button("Save Z-matrix file…").clicked() {
                    saved = save_text_file(
                        &format!("{name}.zmat"),
                        ("Z-matrix", &["zmat", "txt"]),
                        &super::super::export::zmat_text(mol),
                    );
                }
                if ui.button("Save to editing history").clicked() {
                    saved = Some("Saved to history".to_owned());
                }
                if let Some(message) = saved {
                    history.save_current(mol);
                    panel.status = message;
                    ui.close();
                }
            })
            .response
            .on_hover_text("Save to history");
        });
        if ui
            .add_enabled(
                available && !mol.atoms.is_empty(),
                egui::Button::new("Clear…"),
            )
            .on_hover_text("Clear Display")
            .clicked()
        {
            zmat.confirm_clear = true;
        }
    });
    if history.is_error {
        if let Some(message) = &history.message {
            ui.colored_label(egui::Color32::LIGHT_RED, message);
        }
    }
    // Separates the structure-wide controls above from the builder below.
    ui.separator();
}

fn selection(
    ui: &mut egui::Ui,
    zmat: &mut ZMatrixBuilderState,
    mol: &Molecule,
    settings: &mut MolSettings,
    available: bool,
    action: &mut Option<Action>,
) {
    // Shown only when there is something to act on: the active atom, or
    // hidden/frozen atoms (which undo can bring back) that need a way out.
    // The chelate card already shows the ordered picks. Opening a second
    // selection card would move the site buttons under the pointer.
    let selected = zmat.selected_index.filter(|&i| i < mol.atoms.len() && zmat.chelating.is_none());
    let hidden = !zmat.selection.hidden.is_empty();
    let frozen = zmat.selection.frozen.len();
    if selected.is_none() && !hidden && frozen == 0 {
        return;
    }
    card(ui).show(ui, |ui| {
        ui.set_min_width((ui.available_width() - 1.0).max(0.0));
        if let Some(index) = selected {
            ui.horizontal(|ui| {
                ui.strong(format!("Active atom  {}{}", mol.atoms[index], index + 1));
                ui.menu_button("Atom…", |ui| {
                    if ui.button("Deselect").clicked() {
                        set_selected_atom(zmat, &mol.atoms, None);
                        zmat.selection.atoms.clear();
                        ui.close();
                    }
                    ui.add_enabled_ui(available, |ui| {
                        ui.menu_button("Change element…", |ui| {
                            if let Some(symbol) = element_picker(ui, "change_selected_element", true) {
                                *action = Some(Action::ChangeElement(index, symbol));
                                ui.close();
                            }
                        });
                        if ui.button("Delete atom").clicked() {
                            *action = Some(Action::Delete(index));
                            ui.close();
                        }
                    });
                });
            });
        }
        if hidden || frozen > 0 {
            ui.horizontal(|ui| {
                if hidden && ui.small_button("Show all atoms").clicked() {
                    zmat.selection.hidden.clear();
                    settings.geometry_dirty = true;
                }
                if frozen > 0 && ui.small_button(format!("Unfreeze all · {frozen}")).clicked() {
                    zmat.selection.frozen.clear();
                }
            });
        }
    });
}

/// Asks where to write `text`; `None` when the dialog is cancelled, so a
/// cancelled save adds nothing to the history either.
fn save_text_file(suggested: &str, filter: (&str, &[&str]), text: &str) -> Option<String> {
    let dialog = crate::recent_dir::save(suggested).add_filter(filter.0, filter.1);
    let path = crate::recent_dir::save_file(dialog)?;
    Some(match std::fs::write(&path, text) {
        Ok(()) => format!("Saved {}", path.display()),
        Err(error) => format!("Could not save {}: {error}", path.display()),
    })
}

fn choose_atom(zmat: &mut ZMatrixBuilderState, symbol: &str) {
    zmat.new_symbol = symbol.to_owned();
    zmat.frag_name = format!("Atom: {symbol}");
    zmat.last_error = None;
}

fn element_picker(ui: &mut egui::Ui, id: &str, include_dummy: bool) -> Option<String> {
    let mut result = None;
    ui.push_id(id, |ui| {
        ui.label("Choose an element");
        egui::ScrollArea::vertical()
            .max_height(300.0)
            .show(ui, |ui| {
                egui::Grid::new("elements")
                    .spacing(egui::vec2(4.0, 4.0))
                    .show(ui, |ui| {
                        for (index, symbol) in (1..=118)
                            .filter_map(element_symbol)
                            .chain(include_dummy.then_some("X"))
                            .enumerate()
                        {
                            if ui
                                .add_sized([35.0, 30.0], egui::Button::new(symbol))
                                .on_hover_text(if symbol == "X" {
                                    "Dummy / attachment centre"
                                } else {
                                    symbol
                                })
                                .clicked()
                            {
                                result = Some(symbol.to_owned());
                            }
                            if index % 8 == 7 {
                                ui.end_row();
                            }
                        }
                    });
            });
    });
    result
}

fn fragment_description(name: &str) -> &'static str {
    match name {
        "-CH3" => "Methyl",
        "-OH" => "Hydroxyl",
        "-NH2" => "Amino",
        "-Phenyl" => "Phenyl / aromatic ring",
        "-Pyrrole" => "Pyrrole ring",
        "-OCH3" => "Methoxy",
        "-COOH" => "Carboxyl",
        "-NO2" => "Nitro",
        "-OOH" => "Hydroperoxy",
        "-CCH" => "Ethynyl / alkyne",
        "-CH=CH2" => "Vinyl / alkene",
        "-CH=O" => "Formyl / aldehyde",
        "-CycloPentane" => "Cyclopentane ring",
        "-CycloHexane" => "Cyclohexane ring",
        "-SH" => "Thiol",
        "5-Ring centered" => "Cyclopentadienyl with dummy centre",
        "6-Ring centered" => "Benzene with dummy centre",
        _ => "Fragment",
    }
}

fn palette(ui: &mut egui::Ui, zmat: &mut ZMatrixBuilderState) {
    ui.horizontal_wrapped(|ui| {
        for symbol in COMMON_ATOMS {
            if ui
                .add_sized(
                    [28.0, 24.0],
                    egui::Button::new(egui::RichText::new(*symbol).size(13.0))
                        .selected(zmat.frag_name == format!("Atom: {symbol}")),
                )
                .clicked()
            {
                choose_atom(zmat, symbol);
            }
        }
        ui.menu_button("More…", |ui| {
            if let Some(symbol) = element_picker(ui, "insert_element", true) {
                choose_atom(zmat, &symbol);
                ui.close();
            }
        });
    });
    let groups: Vec<_> = tile_fragments()
        .into_iter()
        .filter(|fragment| {
            !HIDDEN_FRAGMENTS.contains(&fragment.name)
        })
        .collect();
    // Every built-in fragment, four compact tiles to a row.
    let gap = 4.0;
    let columns = FRAGMENT_COLUMNS;
    let tile_width =
        ((ui.available_width() - gap * (columns as f32 - 1.0)) / columns as f32).max(40.0);
    // On a short panel the grid scrolls by itself, so Add stays in view.
    let max_grid_height = (ui.clip_rect().height() * 0.4).max(3.0 * (FRAGMENT_TILE_HEIGHT + gap));
    egui::ScrollArea::vertical()
        .id_salt("modern_fragment_palette_scroll")
        .max_height(max_grid_height)
        .auto_shrink([false, true])
        .show(ui, |ui| {
            egui::Grid::new("modern_fragment_palette")
                .spacing(egui::vec2(gap, gap))
                .show(ui, |ui| {
                    for (index, fragment) in groups.iter().enumerate() {
                        let name = fragment.name.trim_start_matches('-');
                        let label = match name {
                            "CycloPentane" => "5-ring",
                            "CycloHexane" => "6-ring",
                            "5-Ring centered" => "5-ring + centre",
                            "6-Ring centered" => "6-ring + centre",
                            _ => name,
                        };
                        if ui
                            .add_sized(
                                [tile_width, FRAGMENT_TILE_HEIGHT],
                                egui::Button::new(
                                    egui::RichText::new(label).size(FRAGMENT_TILE_FONT),
                                )
                                .truncate()
                                .selected(zmat.frag_name == fragment.name),
                            )
                            .on_hover_text(fragment_description(fragment.name))
                            .clicked()
                        {
                            zmat.frag_name = fragment.name.to_owned();
                            zmat.last_error = None;
                        }
                        if index % columns == columns - 1 {
                            ui.end_row();
                        }
                    }
                });
        });
}

fn placement_controls(
    ui: &mut egui::Ui,
    panel: &mut PanelState,
    zmat: &mut ZMatrixBuilderState,
    mol: &Molecule,
    action: &mut Option<Action>,
) {
    if let Some(site) = zmat.selected_index.filter(|&i| coordination::is_site(mol, i)) {
        coordination_panel::fill_controls(ui, zmat, Some(site), Some(site), action);
        return;
    }
    card(ui).show(ui, |ui| {
        ui.set_min_width((ui.available_width() - 1.0).max(0.0));
        // The highlighted tile already shows what is chosen.
        let selection = zmat.selected_index.filter(|&i| i < mol.atoms.len());
        let chosen = find_selected_fragment(zmat).is_some();
        let primary = if mol.atoms.is_empty() { "Place" } else { "Add" };
        let target = selection.map(|i| format!("{}{}", mol.atoms[i], i + 1));
        ui.horizontal_wrapped(|ui| {
            let button =
                egui::Button::new(egui::RichText::new(primary).color(egui::Color32::WHITE))
                    .fill(ADD_FILL)
                    .min_size(egui::vec2(80.0, 30.0));
            let add = ui
                .add_enabled(
                    chosen && (mol.atoms.is_empty() || selection.is_some()),
                    button,
                )
                .on_disabled_hover_text("Select an atom in the 3D view first.");
            let add = match &target {
                Some(t) if !mol.atoms.is_empty() => add.on_hover_text(format!("Add to {t}")),
                _ => add,
            };
            if add.clicked()
            {
                *action = Some(if mol.atoms.is_empty() {
                    Action::Place
                } else {
                    Action::Add
                });
            }
            if !mol.atoms.is_empty() {
                let button = egui::Button::new(
                    egui::RichText::new("Replace").color(egui::Color32::WHITE),
                )
                .fill(REPLACE_FILL)
                .min_size(egui::vec2(80.0, 30.0));
                let replace = ui
                    .add_enabled(chosen && selection.is_some(), button)
                    .on_disabled_hover_text("Select the atom you want to replace.");
                let replace = match &target {
                    Some(t) => replace.on_hover_text(format!("Replace {t}")),
                    None => replace,
                };
                if replace.clicked() {
                    *action = Some(Action::Replace);
                }
            }
            if ui
                .add(
                    // Short, so it shares the row with Add and Replace in the
                    // narrow panel; ↗ marks a button that opens a window, as on
                    // Z-matrix ↗ and Fragment Editor ↗.
                    egui::Button::new("Set Angles ↗")
                        .wrap_mode(egui::TextWrapMode::Extend)
                        .min_size(egui::vec2(0.0, 30.0))
                        .selected(panel.placement_open),
                )
                .on_hover_text("Bond order, angle, dihedral and atom references")
                .clicked()
            {
                panel.placement_open = !panel.placement_open;
            }
        });
    });
}

fn reference_controls(
    ui: &mut egui::Ui,
    panel: &mut PanelState,
    zmat: &mut ZMatrixBuilderState,
    editor: &EditorRotateState,
    mol: &Molecule,
    available: bool,
    action: &mut Option<Action>,
) {
    let ctx = ui.ctx().clone();
    egui::Window::new("Set Angles")
        .id(egui::Id::new("modern_placement_settings_window"))
        .open(&mut panel.placement_open)
        .resizable(false)
        .collapsible(false)
        .show(&ctx, |ui| {
        ui.add_enabled_ui(available, |ui| {
            ui.small("Attachment direction is chosen automatically. Set orientation or pick exact atom references here.");
            ui.horizontal_wrapped(|ui| {
                ui.label("Bond");
                egui::ComboBox::from_id_salt("modern_bond_order")
                    .width(75.0)
                    .selected_text(zmat.frag_bond_order.label())
                    .show_ui(ui, |ui| {
                        for order in [BondOrder::Single, BondOrder::Double, BondOrder::Triple] {
                            if ui
                                .selectable_value(&mut zmat.frag_bond_order, order, order.label())
                                .changed()
                            {
                                zmat.frag_angle_deg = order.default_angle();
                                zmat.frag_dihedral_deg = order.default_dihedral();
                            }
                        }
                    });
            });
            ui.horizontal_wrapped(|ui| {
                ui.label("Angle");
                ui.add(egui::DragValue::new(&mut zmat.frag_angle_deg).speed(0.1).suffix("°"));
                ui.label("Dihedral");
                ui.add(egui::DragValue::new(&mut zmat.frag_dihedral_deg).speed(0.1).suffix("°"));
            });
            if zmat.frag_name.starts_with("Atom: ") && !mol.atoms.is_empty() && !zmat.add_atom_active {
                if ui.button("Pick references…").clicked() {
                    zmat.new_angle_deg = zmat.frag_angle_deg;
                    zmat.new_dihedral_deg = zmat.frag_dihedral_deg;
                    zmat.new_bond_order = zmat.frag_bond_order;
                    zmat.add_atom_active = true;
                    zmat.add_atom_auto = false;
                    zmat.add_atom_picks.clear();
                    zmat.add_atom_status = None;
                }
            }
        });
    });
    if zmat.add_atom_active {
        if let Some(prompt) = next_click_meaning(zmat, editor) {
            ui.strong(prompt);
        }
        if let Some(message) = &zmat.add_atom_status {
            ui.label(message);
        }
        if ui.button("Cancel picking").clicked() {
            zmat.add_atom_active = false;
            zmat.add_atom_picks.clear();
            zmat.add_atom_status = None;
        }
        let needed = if zmat.add_atom_auto {
            1
        } else {
            add_atom_picks_required(mol.atoms.len())
        };
        if available && zmat.add_atom_active && needed > 0 && zmat.add_atom_picks.len() >= needed {
            *action = Some(Action::References);
        }
    }
}

fn footer(
    ui: &mut egui::Ui,
    panel: &PanelState,
    editor: &mut EditorRotateState,
    zmat: &mut ZMatrixBuilderState,
    mol: &mut Molecule,
    available: bool,
    action: &mut Option<Action>,
) {
    ui.separator();
    ui.horizontal(|ui| {
        if ui
            .add_enabled(
                available && !mol.atoms.is_empty(),
                egui::Button::new("Add missing H"),
            )
            .on_hover_text(
                "Restore peptide H atoms and fill supported carbon, nitrogen and oxygen sites. Existing atoms stay fixed.",
            )
            .clicked()
        {
            *action = Some(Action::Hydrogens);
        }
        if zmat.cleanup.running() {
            ui.spinner();
            ui.label("Cleaning up…");
            if ui.small_button("Cancel").clicked() {
                zmat.cleanup.cancel();
            }
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(50));
        } else if ui
            .add_enabled(
                available && !mol.atoms.is_empty(),
                egui::Button::new("Clean up geometry"),
            )
            .on_hover_text(
                "Optimise the whole structure with DREIDING. Dummy atoms are removed first; changes can be undone.",
            )
            .clicked()
        {
            zmat.cleanup_report = None;
            match crate::calculation_geometry::prepare_display(ui.ctx(), mol) {
                Ok(()) => zmat.cleanup.start(mol),
                Err(error) => zmat.cleanup_report = Some(Err(error)),
            }
        }
    });
    ui.horizontal(|ui| {
        if ui.button("Z-matrix ↗").clicked() {
            zmat.zmat_window_open = !zmat.zmat_window_open;
        }
        if ui.button("Fragment Editor ↗").clicked() {
            if editor.window_open {
                editor.window_open = false;
            } else {
                // Hand the known target to the existing window. Only one
                // editor owns its live preview, so the inline form steps aside.
                if zmat.placed_editor.moving.is_some() {
                    *editor = std::mem::take(&mut zmat.placed_editor);
                }
                editor.window_open = true;
            }
        }
    });
    let status = if zmat.add_atom_active {
        "Picking atom references — see Set Angles"
    } else if editor.active {
        "Fragment Editor is picking atoms in the 3D view"
    } else {
        &panel.status
    };
    ui.add(egui::Label::new(egui::RichText::new(status).small().weak()).truncate())
        .on_hover_text(status);
}

/// Existing geometry operations run within a single transaction boundary,
/// including deletion and hydrogen completion. Failed
/// operations do not add undo entries or destroy the last good geometry.
fn perform(
    action: Action,
    editor: &mut EditorRotateState,
    zmat: &mut ZMatrixBuilderState,
    mol: &mut Molecule,
    settings: &mut MolSettings,
    traj: &mut TrajectoryState,
) -> Result<Option<(BuilderChange, String)>, String> {
    // A slider move on the newly placed fragment is kept, as its own undo
    // step, before the next edit.
    commit_placed_preview(zmat, mol, settings);
    if pending_fragment_edit(editor, zmat, mol) {
        return Err("Apply or cancel the fragment adjustment first.".into());
    }
    if traj.playing {
        return Err("Pause trajectory playback before editing.".into());
    }
    if matches!(action, Action::Undo | Action::Redo) {
        let now = current_step(zmat, mol);
        let undo = matches!(action, Action::Undo);
        let name = if undo {
            zmat.history.next_undo()
        } else {
            zmat.history.next_redo()
        }
        .map(str::to_owned);
        let step = if undo {
            zmat.history.undo(now)
        } else {
            zmat.history.redo(now)
        };
        if let Some(step) = step {
            restore_step(step, zmat, mol, settings);
            zmat.selection = Default::default();
            zmat.selection.sync(mol);
            zmat.cleanup.cancel();
            reset_fragment_targets(editor, zmat);
            zmat.hydrogen_state = Default::default();
            zmat.cleanup_report = None;
            finish_edit(zmat, traj);
            return Ok(Some((
                BuilderChange::Edited,
                format!(
                    "{}: {}",
                    if undo { "Undid" } else { "Redid" },
                    name.unwrap_or_default()
                ),
            )));
        }
        return Ok(None);
    }
    let action = match (action, zmat.selected_index) {
        (Action::Add | Action::Replace, Some(site)) if coordination::is_site(mol, site) => {
            Action::Fill { site, all: false }
        }
        // Pendant substitution chooses a single host. Rebuilding a metal
        // or a chelating donor that way would sever its other explicit bonds.
        (Action::Replace, Some(i))
            if mol.topology.as_ref().is_some_and(|t| {
                t.bonds.iter().filter(|&&(a, b, _)| a == i || b == i).nth(1).is_some()
            }) =>
        {
            let fragment = find_selected_fragment(zmat).ok_or("Choose a replacement first.")?;
            let (_, symbols, _) = crate::molecule::parse_xyz_angstrom(&fragment.xyz);
            match symbols.as_slice() {
                [symbol] if !is_dummy(symbol) => Action::ChangeElement(i, symbol.clone()),
                _ => return Err(
                    "This atom has several bonds. Choose an element or replace a terminal atom with the fragment."
                        .into(),
                ),
            }
        }
        (action, _) => action,
    };
    let before = current_step(zmat, mol);
    let empty_before = mol.atoms.is_empty();
    // Finish automatic placement in the same edit, even if the panel is
    // closed before another frame. Preserve the bare shell for Undo only
    // after the whole request has succeeded.
    let mut shell_step = None;
    let outcome = perform_mutation(&action, editor, zmat, mol, settings).and_then(|message| {
        if matches!(action, Action::Template(_) | Action::BeginChelate(..))
            && zmat.chelating.as_ref().is_some_and(chelate::Picking::automatic)
        {
            if matches!(action, Action::Template(_)) {
                shell_step = Some(current_step(zmat, mol));
            }
            return chelate_panel::place(zmat, mol, settings);
        }
        Ok(message)
    });
    let message = match outcome {
        Ok(message) => message,
        Err(error) => {
            // Some older operations reconstruct before reporting an error.
            // Preserve the exact displayed Cartesian snapshot in that case.
            if mol.atoms != before.atoms || mol.pos != before.pos || mol.topology != before.topology
            {
                restore_step(before, zmat, mol, settings);
                reset_fragment_targets(editor, zmat);
            }
            return Err(error);
        }
    };
    if before.atoms == mol.atoms && before.pos == mol.pos && before.topology == mol.topology {
        return Ok(None);
    }
    let mut record = |name: &str, step: &super::super::history::BuilderStep| {
        zmat.history
            .record(name, &step.atoms, &step.pos, &step.zmat);
        zmat.history.set_last_topology(step.topology.clone());
    };
    if let Some(shell) = shell_step {
        record("Placed octahedral template", &before);
        record(&message, &shell);
    } else {
        record(&message, &before);
    }
    if !matches!(action, Action::Cleanup) {
        zmat.cleanup_report = None;
    }
    if !matches!(
        action,
        Action::Add
            | Action::Replace
            | Action::References
            | Action::Peptide(_)
            | Action::Fill { .. }
    ) {
        reset_fragment_targets(editor, zmat);
    }
    if !matches!(action, Action::Template(_) | Action::PlaceChelate) {
        zmat.chelating = None;
    }
    if matches!(
        action,
        Action::ChangeElement(..)
            | Action::Fill { .. }
            | Action::PlaceChelate
            | Action::BeginChelate(..)
    ) {
        zmat.selection.sync_indices_unchanged(mol);
    } else if !matches!(action, Action::Peptide(_))
        && (!mol.atoms.starts_with(&before.atoms) || matches!(action, Action::Replace))
    {
        zmat.selection = Default::default();
        zmat.selection.sync(mol);
    }
    settings.geometry_dirty = true;
    settings.bond_topology_dirty = true;
    zmat.hydrogen_state.invalidate_if_changed(mol);
    zmat.edit_refresh = true;
    zmat.last_error = None;
    finish_edit(zmat, traj);
    Ok(Some((
        if empty_before {
            BuilderChange::Replaced
        } else {
            BuilderChange::Edited
        },
        message,
    )))
}

fn finish_edit(zmat: &mut ZMatrixBuilderState, traj: &mut TrajectoryState) {
    zmat.skip_next_sync = true;
    zmat.add_atom_active = false;
    zmat.add_atom_auto = false;
    zmat.add_atom_picks.clear();
    zmat.add_atom_status = None;
    zmat.edit_preview.clear();
    traj.clear_for_structure();
}

fn reset_fragment_targets(editor: &mut EditorRotateState, zmat: &mut ZMatrixBuilderState) {
    let open = editor.window_open;
    *editor = EditorRotateState::default();
    editor.window_open = open;
    zmat.placed_editor = EditorRotateState::default();
    zmat.placed_atom_count = 0;
}

fn perform_mutation(
    action: &Action,
    editor: &mut EditorRotateState,
    zmat: &mut ZMatrixBuilderState,
    mol: &mut Molecule,
    settings: &mut MolSettings,
) -> Result<String, String> {
    match action {
        Action::Template(template) => {
            let placed = coordination::place(mol, zmat.selected_index, template)?;
            mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
            zmat.zmat = zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos);
            zmat.chelating = None;
            let message = match template.geometry {
                coordination::Geometry::Chelate(plan) => {
                    chelate_panel::begin(placed.centre, plan, zmat, mol)?;
                    return Ok("Placed octahedral template".into());
                }
                coordination::Geometry::MixedChelates => {
                    chelate_panel::begin_mixed(placed.centre, zmat, mol)?;
                    return Ok("Placed octahedral template".into());
                }
                coordination::Geometry::Standard(shape) => {
                    format!("Placed {} template", shape.name())
                }
                coordination::Geometry::Sandwich(plan) => plan.summary(),
                coordination::Geometry::Crown(plan) => plan.summary(),
            };
            set_selected_atom(zmat, &mol.atoms, placed.first_site);
            zmat.selection.click(placed.first_site, false);
            Ok(message)
        }
        Action::BeginChelate(centre, plan) => {
            chelate_panel::begin(*centre, *plan, zmat, mol)?;
            reset_fragment_targets(editor, zmat);
            Ok(String::new())
        }
        Action::BeginMixed(centre) => {
            chelate_panel::begin_mixed(*centre, zmat, mol)?;
            reset_fragment_targets(editor, zmat);
            Ok(String::new())
        }
        Action::PlaceChelate => chelate_panel::place(zmat, mol, settings),
        Action::Fill { site, all } => {
            coordination_panel::fill(*site, *all, editor, zmat, mol, settings)
        }
        Action::Peptide(build) => {
            if zmat.selection.frozen.iter().any(|&i| {
                build.host_mapping.get(i).copied().flatten()
                    .is_none_or(|j| build.molecule.pos.get(j) != mol.pos.get(i))
            }) {
                return Err("This edit would move or remove frozen atoms. Unfreeze them first.".into());
            }
            *mol = build.molecule.clone();
            if let Some(t) = &mol.topology { t.display_defaults(settings); }
            mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
            zmat.zmat = zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos);
            let frozen = zmat.selection.frozen.iter().filter_map(|&i|
                build.host_mapping.get(i).copied().flatten()).collect();
            let hidden = zmat.selection.hidden.iter().filter_map(|&i|
                build.host_mapping.get(i).copied().flatten()).collect();
            zmat.selection = Default::default();
            zmat.selection.sync(mol);
            zmat.selection.frozen = frozen;
            zmat.selection.hidden = hidden;
            zmat.cleanup.cancel();
            set_selected_atom(zmat, &mol.atoms, None);
            let open = editor.window_open;
            *editor = EditorRotateState::default();
            editor.window_open = open;
            zmat.placed_editor = EditorRotateState {
                picks: build.picks.to_vec(),
                chosen_side: Some(RotateSide::B),
                moving: Some(build.moving.clone()),
                session_origin: Some(mol.pos.clone()),
                ..Default::default()
            };
            zmat.placed_atom_count = mol.atoms.len();
            Ok(format!("Peptide: {}", build.sequence))
        }
        Action::Place => {
            if !mol.atoms.is_empty() {
                return Err("Select an atom to attach to.".into());
            }
            let fragment =
                find_selected_fragment(zmat).ok_or("Choose an atom or fragment first.")?;
            zmat.zmat.clear();
            add_fragment_to_zmat(
                &mut zmat.zmat,
                &fragment.xyz,
                None,
                0.0,
                zmat.frag_angle_deg,
                zmat.frag_dihedral_deg,
            );
            mol.atoms = zmat.zmat.iter().map(|atom| atom.symbol.clone()).collect();
            mol.pos = zmat2xyz::zmat_to_xyz(&zmat.zmat);
            mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
            Ok(format!("Placed {}", zmat.frag_name))
        }
        Action::Add | Action::Replace => {
            let i = zmat
                .selected_index
                .filter(|&i| i < mol.atoms.len())
                .ok_or(NOTHING_SELECTED)?;
            let target = format!("{}{}", mol.atoms[i], i + 1);
            // The independent Fragment Editor may have moved the Cartesian
            // structure since its Z-matrix was last displayed.
            zmat.zmat = zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos);
            zmat.last_error = None;
            if matches!(action, Action::Add) {
                zmat.frag_mode = FragmentInsertMode::Connect;
                commit_fragment_connect(zmat, mol, settings);
            } else {
                zmat.frag_mode = FragmentInsertMode::Replace;
                commit_fragment_replace(zmat, mol, settings, editor);
            }
            if let Some(error) = &zmat.last_error {
                return Err(error.clone());
            }
            // Keep the auto-targeted placed_editor intact. An old independent
            // target must not later restore coordinates from before insertion.
            let open = editor.window_open;
            *editor = EditorRotateState::default();
            editor.window_open = open;
            Ok(if matches!(action, Action::Add) {
                format!("Added {} to {target}", zmat.frag_name)
            } else {
                format!("Replaced {target} with {}", zmat.frag_name)
            })
        }
        Action::Delete(index) => {
            let symbol = mol
                .atoms
                .get(*index)
                .ok_or("Select an atom first.")?
                .clone();
            let open = editor.window_open;
            if !delete_atom_cartesian(mol, settings, zmat, editor, *index) {
                return Err("Could not delete this atom.".into());
            }
            editor.window_open = open;
            Ok(format!("Deleted {symbol}{}", index + 1))
        }
        Action::ChangeElement(index, symbol) => {
            if atomic_number(symbol).is_none() && !is_dummy(symbol) {
                return Err("Choose a recognised element.".into());
            }
            let site = coordination::is_site(mol, *index);
            let atom = mol.atoms.get_mut(*index).ok_or("Select an atom first.")?;
            if atom == symbol {
                return Ok(String::new());
            }
            let old = std::mem::replace(atom, symbol.clone());
            if let Some(t) = &mut mol.topology {
                t.elements[*index] = symbol.clone();
                t.atoms[*index].charge = None;
                if site {
                    t.atoms[*index].name.clear();
                }
            }
            mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
            zmat.zmat = zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos);
            set_selected_atom(zmat, &mol.atoms, Some(*index));
            Ok(format!("Changed {old}{} to {symbol}", index + 1))
        }
        Action::Hydrogens => {
            let before_count = mol.atoms.len();
            zmat.hydrogen_state.add(mol, settings);
            zmat.zmat = crate::molecule_builder::hydrogens::builder_zmat(mol, before_count);
            set_selected_atom(zmat, &mol.atoms, None);
            Ok(format!(
                "Added {} hydrogens",
                mol.atoms.len().saturating_sub(before_count)
            ))
        }
        Action::Cleanup => {
            let preview = zmat.cleanup.accepted(mol)?;
            mol.set_pos(preview.positions);
            mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
            let report = preview.report;
            zmat.zmat = zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos);
            zmat.cleanup_report = Some(Ok(report));
            set_selected_atom(zmat, &mol.atoms, None);
            Ok("Cleaned up geometry".into())
        }
        Action::References => {
            zmat.last_error = None;
            if zmat.add_atom_auto {
                commit_add_atom_auto(zmat, mol, settings);
            } else {
                commit_add_atom_with_refs(zmat, mol, settings);
            }
            if let Some(error) = zmat.last_error.as_ref().or(zmat.add_atom_status.as_ref()) {
                return Err(error.clone());
            }
            let open = editor.window_open;
            editor.reset();
            editor.window_open = open;
            set_selected_atom(zmat, &mol.atoms, None);
            zmat.selection.atoms.clear();
            Ok(format!("Added {} using picked references", zmat.new_symbol))
        }
        Action::Undo | Action::Redo => unreachable!("handled before mutation"),
    }
}

pub(crate) fn insert_peptide(
    build: super::super::peptide::Build,
    editor: &mut EditorRotateState,
    zmat: &mut ZMatrixBuilderState,
    mol: &mut Molecule,
    settings: &mut MolSettings,
    traj: &mut TrajectoryState,
) -> Result<BuilderChange, String> {
    if zmat.confirm_clear || zmat.add_atom_active || editor.active {
        return Err("Finish atom picking or the pending clear action first.".into());
    }
    perform(Action::Peptide(Box::new(build)), editor, zmat, mol, settings, traj)
        .map(|result| result.map_or(BuilderChange::None, |(change, _)| change))
}

#[cfg(test)]
#[path = "editor_panel_tests.rs"]
mod tests;
