//! Coordination tab in the molecular editor. Uses the same selection,
//! history and newly placed atom/fragment controls as the other libraries.
use super::*;

pub(super) fn show(
    ui: &mut egui::Ui,
    panel: &mut PanelState,
    zmat: &mut ZMatrixBuilderState,
    mol: &Molecule,
    action: &mut Option<Action>,
) {
    let vacant = coordination::vacancies(mol);
    let active = zmat.selected_index.filter(|&i| i < mol.atoms.len());
    if vacant.is_empty() {
        let template = &mut panel.template;
        let centre = active.or((mol.atoms.len() == 1).then_some(0));
        card(ui).show(ui, |ui| {
            ui.set_min_width((ui.available_width() - 1.0).max(0.0));
            ui.horizontal_wrapped(|ui| {
                ui.label("Centre");
                if mol.atoms.is_empty() {
                    ui.menu_button(format!("{}…", template.centre), |ui| {
                        if let Some(s) = element_picker(ui, "centre", false) {
                            template.centre = s;
                            ui.close();
                        }
                    });
                } else if let Some(i) = centre {
                    ui.strong(format!("{}{}", mol.atoms[i], i+1));
                } else {
                    ui.small("Select an atom in the 3D view");
                }
            });
            egui::ComboBox::from_id_salt("coordination_shape")
                .selected_text(template.shape.name())
                .width(ui.available_width())
                .show_ui(ui, |ui| {
                    for shape in coordination::Shape::ALL {
                        ui.selectable_value(&mut template.shape, shape, shape.name());
                    }
                });
            ui.horizontal_wrapped(|ui| {
                ui.label("Site distance");
                ui.add(egui::DragValue::new(&mut template.length)
                    .range(0.1..=15.0).speed(0.01).fixed_decimals(2).suffix(" Å"));
            });
            if ui.add_enabled(mol.atoms.is_empty() || centre.is_some(), egui::Button::new(egui::RichText::new("Place template").color(egui::Color32::WHITE)).fill(ADD_FILL)).clicked() {
                *action = Some(Action::Template(template.clone()));
            }
            ui.small(if mol.atoms.is_empty() {
                "Choose a centre and geometry, then fill the X sites with atoms or ligands."
            } else {
                "An existing centre can have one bond. Its direction sets the first axis."
            });
        });
        if mol.atoms.is_empty() {
            return;
        }
    } else {
        ui.small("Select a vacant X here or in the 3D view.");
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 4.0;
            ui.spacing_mut().button_padding.x = 7.0;
            for &(centre, site) in &vacant {
                if ui.add_enabled(!zmat.selection.hidden.contains(&site),
                    egui::Button::new(format!("X{}", site+1)).selected(active == Some(site)))
                    .on_hover_text(format!("Site on {}{}", mol.atoms[centre], centre+1)).clicked() {
                    set_selected_atom(zmat, &mol.atoms, Some(site));
                    zmat.selection.click(Some(site), false);
                    zmat.last_error = None;
                }
            }
        });
    }
    ligand_palette(ui, zmat);
    if vacant.is_empty() {
        placement_controls(ui, panel, zmat, mol, action);
    } else {
        let active = zmat.selected_index;
        let site = active.filter(|&i| coordination::is_site(mol, i));
        let same_centre = vacant.iter().all(|&(i, _)| i == vacant[0].0);
        let all = site.or_else(|| vacant.iter().find(|&&(i, _)| Some(i) == active || same_centre).map(|&(_, j)| j));
        fill_controls(ui, zmat, site, all, action);
        ui.small("Vacant sites are omitted from calculation inputs.");
    }
}

fn ligand_palette(ui: &mut egui::Ui, zmat: &mut ZMatrixBuilderState) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 4.0;
        ui.spacing_mut().button_padding.x = 7.0;
        for s in ["H", "F", "Cl", "Br", "I"] {
            if ui.add(egui::Button::new(s).selected(zmat.frag_name == format!("Atom: {s}"))).clicked() {
                choose_atom(zmat, s);
            }
        }
        ui.menu_button("More…", |ui| {
            if let Some(s) = element_picker(ui, "site_element", false) {
                choose_atom(zmat, &s);
                ui.close();
            }
        });
    });
    let width = ((ui.available_width()-12.0)/4.0).max(40.0);
    egui::Grid::new("ligands").spacing(egui::vec2(4.0,4.0)).show(ui, |ui| {
        for (i, ligand) in coordination::LIGANDS.iter().enumerate() {
            let name = format!("Ligand: {}", ligand.name);
            if ui.add_sized([width, FRAGMENT_TILE_HEIGHT],
                egui::Button::new(egui::RichText::new(ligand.name).size(FRAGMENT_TILE_FONT)).selected(zmat.frag_name == name))
                .on_hover_text(ligand.description).clicked() {
                zmat.frag_name = name;
                zmat.last_error = None;
            }
            if i % 4 == 3 { ui.end_row(); }
        }
    });
}

pub(super) fn fill_controls(
    ui: &mut egui::Ui,
    zmat: &ZMatrixBuilderState,
    site: Option<usize>,
    all: Option<usize>,
    action: &mut Option<Action>,
) {
    let chosen = find_selected_fragment(zmat).is_some() && zmat.frag_name != "Atom: X";
    ui.horizontal_wrapped(|ui| {
        if ui.add_enabled(chosen && site.is_some(), egui::Button::new(egui::RichText::new("Fill site").color(egui::Color32::WHITE)).fill(ADD_FILL))
            .on_disabled_hover_text("Select an open X site and an atom or ligand.").clicked() {
            *action = site.map(|site| Action::Fill { site, all: false });
        }
        if ui.add_enabled(chosen && all.is_some(), egui::Button::new("Fill all"))
            .on_hover_text("Fill every vacant site on this centre in one undo step.").clicked() {
            *action = all.map(|site| Action::Fill { site, all: true });
        }
        ui.small(&zmat.frag_name);
    });
}

pub(super) fn fill(
    site: usize,
    all: bool,
    editor: &mut EditorRotateState,
    zmat: &mut ZMatrixBuilderState,
    mol: &mut Molecule,
    settings: &mut MolSettings,
) -> Result<String, String> {
    let vacant = coordination::vacancies(mol);
    let &(centre, _) = vacant.iter().find(|&&(_, i)| i == site).ok_or("Select an open site.")?;
    let sites: Vec<_> = vacant.iter().filter(|&&(c, i)| c == centre && (all || i == site))
        .map(|&(_, i)| i).collect();
    if sites.iter().any(|i| zmat.selection.frozen.contains(i)) {
        return Err("Unfreeze the selected coordination sites first.".into());
    }
    let fragment = find_selected_fragment(zmat).ok_or("Choose an atom or ligand first.")?;
    let moving = coordination::fill(mol, centre, &sites, &fragment.xyz, coordination::ligand(&zmat.frag_name))?;
    mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
    zmat.zmat = zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos);
    for &i in &sites {
        let (angle, dihedral) = attach::host_reference_chain(&zmat.zmat[..i], centre);
        let row = &mut zmat.zmat[i];
        row.bond_ref = Some(centre + 1);
        row.angle_ref = angle.map(|j| j+1);
        row.dihedral_ref = dihedral.map(|j| j+1);
    }
    attach::derive_internals(&mol.pos, &mut zmat.zmat, &sites);
    reset_fragment_targets(editor, zmat);
    set_selected_atom(zmat, &mol.atoms, None);
    zmat.selection.atoms.clear();
    if sites.len() == 1 {
        target_placement(zmat, mol, centre, moving);
        Ok(format!("Filled X{} with {}", site+1, zmat.frag_name))
    } else {
        Ok(format!("Filled {} sites with {}", sites.len(), zmat.frag_name))
    }
}
