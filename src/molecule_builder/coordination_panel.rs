//! Coordination tab in the molecular editor. Uses the same selection,
//! history and newly placed atom/fragment controls as the other libraries.
use super::*;
use crate::molecule_builder::{crown, sandwich};
use coordination::Geometry;

fn shape_picker(ui: &mut egui::Ui, choice: &mut Geometry) -> bool {
    let title = match choice {
        Geometry::Standard(shape) => shape.name().to_owned(),
        Geometry::Chelate(plan) => format!(
            "Octahedral · {}",
            chelate_panel::denticity(plan.ligand.binding.donors())
        ),
        Geometry::MixedChelates => "Mixed chelates".to_owned(),
        Geometry::Sandwich(_) => "Sandwich".to_owned(),
        Geometry::Crown(_) => "Crown ether".to_owned(),
    };
    let mut start_mixed = false;
    egui::ComboBox::from_id_salt("coordination_shape")
        .selected_text(title)
        .width(ui.available_width())
        .height(480.0)
        .show_ui(ui, |ui| {
            for shape in coordination::Shape::ALL {
                if ui
                    .selectable_label(
                        matches!(*choice, Geometry::Standard(s) if s == shape),
                        shape.name(),
                    )
                    .clicked()
                {
                    *choice = Geometry::Standard(shape);
                }
            }
            ui.separator();
            ui.strong("Octahedral chelates");
            start_mixed = chelate_panel::options(ui, choice);
            ui.separator();
            ui.strong("Sandwich complexes");
            let active = matches!(choice, Geometry::Sandwich(_));
            if ui.selectable_label(active, "Sandwich").clicked() && !active {
                *choice = Geometry::Sandwich(Default::default());
            }
            ui.separator();
            ui.strong("Crown ethers");
            let active = matches!(choice, Geometry::Crown(_));
            if ui.selectable_label(active, "Crown ether").clicked() && !active {
                *choice = Geometry::Crown(Default::default());
            }
        });
    start_mixed
}

fn crown_counter(ui: &mut egui::Ui, value: &mut usize, range: std::ops::RangeInclusive<usize>) {
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 3.0;
        ui.spacing_mut().button_padding.x = 6.0;
        if ui
            .add_enabled(*value > *range.start(), egui::Button::new("−"))
            .clicked()
        {
            *value -= 1;
        }
        ui.add(egui::DragValue::new(value).speed(0.1).range(range.clone()))
            .on_hover_text("Drag to adjust or click to type a number");
        if ui
            .add_enabled(*value < *range.end(), egui::Button::new("+"))
            .clicked()
        {
            *value += 1;
        }
    });
}

fn crown_options(
    ui: &mut egui::Ui,
    plan: &mut crown::Plan,
    mol: &Molecule,
    active: Option<usize>,
) -> bool {
    use crown::Guest;
    ui.separator();
    ui.horizontal_wrapped(|ui| {
        ui.label("Units per ring");
        crown_counter(ui, &mut plan.units, crown::MIN_UNITS..=crown::MAX_UNITS);
        ui.strong(plan.name());
    });
    ui.small("Each unit adds –CH₂–CH₂–O– to the closed ring.");
    for pair in [[4, 5], [6, 8]] {
        ui.columns(2, |cols| {
            for (ui, n) in cols.iter_mut().zip(pair) {
                let button =
                    egui::Button::new(format!("{}-crown-{n}", 3 * n)).selected(plan.units == n);
                if ui.add_sized([ui.available_width(), 28.], button).clicked() {
                    plan.units = n;
                }
            }
        });
    }
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 5.;
        ui.label("Guest");
        let label = match plan.guest {
            Guest::None => "Free ring",
            Guest::Element(symbol) => symbol,
            Guest::Selected => "Selected atom",
        };
        egui::ComboBox::from_id_salt("crown_guest")
            .selected_text(label)
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut plan.guest, Guest::None, "Free ring");
                for symbol in crown::GUESTS {
                    ui.selectable_value(&mut plan.guest, Guest::Element(symbol), symbol);
                }
                if !mol.atoms.is_empty() {
                    ui.selectable_value(&mut plan.guest, Guest::Selected, "Selected atom");
                }
            });
        if plan.guest == Guest::Selected {
            plan.copies = 1;
        } else {
            ui.label("Copies");
            crown_counter(ui, &mut plan.copies, 1..=crown::MAX_COPIES);
        }
    });
    if plan.guest != Guest::None {
        ui.small("Guest at the ring centre. Set charge and multiplicity in the calculator.");
    }
    match plan.selected_centre(mol, active) {
        Ok(_) => true,
        Err(message) => {
            ui.colored_label(egui::Color32::YELLOW, message);
            false
        }
    }
}

fn face_picker(ui: &mut egui::Ui, title: &str, face: &mut sandwich::Face) {
    use sandwich::Group::{Acene, Legs};
    ui.horizontal_wrapped(|ui| {
        ui.strong(title);
        if let Acene(count) = face.group {
            ui.label("Bind ring");
            ui.add(egui::DragValue::new(&mut face.ring).range(1..=count))
                .on_hover_text("Numbered from one end of the fused rings.");
        }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            ui.add(
                egui::DragValue::new(&mut face.distance)
                    .range(0.1..=15.0)
                    .speed(0.01)
                    .fixed_decimals(2)
                    .suffix(" Å"),
            )
            .on_hover_text(if matches!(face.group, Legs(_)) {
                "Metal to each X site"
            } else {
                "Metal to the centre of the coordinated ring"
            });
        });
    });
    egui::ComboBox::from_id_salt(title)
        .selected_text(face.group.label())
        .width(ui.available_width())
        .height(312.0)
        .truncate()
        .show_ui(ui, |ui| {
            for &(group, label) in sandwich::GROUPS {
                if matches!(group, Legs(1) | Acene(2) | sandwich::Group::Indenyl) {
                    ui.separator();
                }
                if ui.selectable_label(group == face.group, label).clicked() && group != face.group
                {
                    *face = sandwich::Face::new(group);
                }
            }
        });
}

fn sandwich_options(ui: &mut egui::Ui, plan: &mut sandwich::Plan) {
    ui.separator();
    face_picker(ui, "Upper ring", &mut plan.upper);
    face_picker(ui, "Bottom ring", &mut plan.bottom);
    ui.horizontal_wrapped(|ui| {
        ui.label("Twist");
        ui.add(
            egui::DragValue::new(&mut plan.twist)
                .range(-180.0..=180.0)
                .speed(1.0)
                .suffix("°"),
        )
        .on_hover_text("Rotate the bottom group about the sandwich axis.");
        if ui
            .button("Swap")
            .on_hover_text("Exchange the upper and bottom groups")
            .clicked()
        {
            std::mem::swap(&mut plan.upper, &mut plan.bottom);
            plan.twist = -plan.twist;
        }
    });
    ui.small("Distances run from the metal to the ring centre or each X. Choose a dummy for fillable legs.");
}

pub(super) fn show(
    ui: &mut egui::Ui,
    panel: &mut PanelState,
    zmat: &mut ZMatrixBuilderState,
    mol: &Molecule,
    action: &mut Option<Action>,
) {
    if chelate_panel::picking(ui, zmat, mol, action) {
        return;
    }
    let vacant = coordination::vacancies(mol);
    let active = zmat.selected_index.filter(|&i| i < mol.atoms.len());
    if vacant.is_empty() {
        panel.configure_chelate = false;
        let template = &mut panel.template;
        let centre = active.or((mol.atoms.len() == 1).then_some(0));
        let degree = centre.map_or(0, |c| {
            mol.bonds
                .iter()
                .filter(|&&(a, b, _)| a == c || b == c)
                .count()
        });
        card(ui).show(ui, |ui| {
            ui.set_min_width((ui.available_width() - 1.0).max(0.0));
            let old_plan = template
                .geometry
                .chelate()
                .map(|p| (p.ligand.binding, p.copies));
            let was_sandwich = matches!(template.geometry, Geometry::Sandwich(_));
            let was_crown = matches!(template.geometry, Geometry::Crown(_));
            if !was_crown {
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
                        ui.strong(format!("{}{}", mol.atoms[i], i + 1));
                    } else {
                        ui.small("Select an atom in the 3D view");
                        return;
                    }
                    if was_sandwich {
                        return;
                    }
                    ui.label("Site distance");
                    ui.add(
                    egui::DragValue::new(&mut template.length)
                        .range(0.1..=15.0)
                        .speed(0.01)
                        .fixed_decimals(2)
                        .suffix(" Å"),
                )
                .on_hover_text(
                    "Initial X distance. Chelates retain the distances of their ligand templates.",
                );
                });
            }
            let start_mixed = shape_picker(ui, &mut template.geometry);
            let mut can_place = mol.atoms.is_empty() || centre.is_some();
            if matches!(template.geometry, Geometry::MixedChelates) {
                if !can_place {
                    return;
                }
                if degree != 0 {
                    ui.colored_label(egui::Color32::YELLOW, "Choose an isolated centre for mixed chelates.");
                } else if start_mixed || ui.button("Place template").clicked() {
                    *action = Some(Action::Template(template.clone()));
                }
                return;
            }
            if let Geometry::Chelate(plan) = &mut template.geometry {
                chelate_panel::configure(ui, plan);
                if degree > 1 || degree + plan.copies * plan.ligand.binding.donors() > 6 {
                    can_place = false;
                    ui.colored_label(
                        egui::Color32::YELLOW,
                        "Choose an isolated centre for this template.",
                    );
                }
                let reveal = old_plan != Some((plan.ligand.binding, plan.copies));
                let plan = *plan;
                let controls = ui.horizontal_wrapped(|ui| {
                    if let Some(request) =
                        chelate_panel::place_buttons(ui, plan, can_place, false)
                    {
                        *action = Some(Action::Template(coordination::Template {
                            geometry: Geometry::Chelate(request),
                            ..template.clone()
                        }));
                    }
                });
                if reveal {
                    controls
                        .response
                        .scroll_to_me_animation(None, egui::style::ScrollAnimation::none());
                }
                return;
            }
            if let Geometry::Crown(plan) = &mut template.geometry {
                can_place = crown_options(ui, plan, mol, active);
            } else if let Geometry::Sandwich(plan) = &mut template.geometry {
                sandwich_options(ui, plan);
                if degree != 0 {
                    can_place = false;
                    ui.colored_label(
                        egui::Color32::YELLOW,
                        "Choose an isolated centre for a sandwich complex.",
                    );
                }
            }
            let place = ui.add_enabled(
                can_place,
                egui::Button::new(
                    egui::RichText::new("Place template").color(egui::Color32::WHITE),
                )
                .fill(ADD_FILL),
            );
            if place.clicked() {
                *action = Some(Action::Template(template.clone()));
            }
            if matches!(
                template.geometry,
                Geometry::Sandwich(_) | Geometry::Crown(_)
            ) {
                if matches!(template.geometry, Geometry::Sandwich(_)) && !was_sandwich
                    || matches!(template.geometry, Geometry::Crown(_)) && !was_crown
                {
                    place.scroll_to_me_animation(None, egui::style::ScrollAnimation::none());
                }
                return;
            }
            ui.small(if mol.atoms.is_empty() {
                "Choose a centre and geometry, then fill the X sites with atoms or ligands."
            } else {
                "An existing centre can have one bond. Its direction sets the first axis."
            });
        });
        if matches!(panel.template.geometry, Geometry::Crown(_))
            || mol.atoms.is_empty()
            || (!matches!(panel.template.geometry, Geometry::Standard(_))
                && centre.is_some()
                && degree <= 1)
        {
            return;
        }
    } else {
        let centre = vacant
            .iter()
            .find(|&&(c, s)| Some(c) == active || Some(s) == active)
            .map_or(vacant[0].0, |&(c, _)| c);
        if chelate_panel::existing(ui, panel, mol, centre, &zmat.selection, action) {
            return;
        }
        ui.small("Select a vacant X here or in the 3D view.");
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 4.0;
            ui.spacing_mut().button_padding.x = 7.0;
            for &(centre, site) in &vacant {
                if ui
                    .add_enabled(
                        !zmat.selection.hidden.contains(&site),
                        egui::Button::new(format!("X{}", site + 1)).selected(active == Some(site)),
                    )
                    .on_hover_text(format!("Site on {}{}", mol.atoms[centre], centre + 1))
                    .clicked()
                {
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
        let all = site.or_else(|| {
            vacant
                .iter()
                .find(|&&(i, _)| Some(i) == active || same_centre)
                .map(|&(_, j)| j)
        });
        fill_controls(ui, zmat, site, all, action);
        ui.small("Vacant sites are omitted from calculation inputs.");
    }
}

fn ligand_palette(ui: &mut egui::Ui, zmat: &mut ZMatrixBuilderState) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 4.0;
        ui.spacing_mut().button_padding.x = 7.0;
        for s in ["H", "F", "Cl", "Br", "I"] {
            if ui
                .add(egui::Button::new(s).selected(zmat.frag_name == format!("Atom: {s}")))
                .clicked()
            {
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
    let width = ((ui.available_width() - 12.0) / 4.0).max(40.0);
    egui::Grid::new("ligands")
        .spacing(egui::vec2(4.0, 4.0))
        .show(ui, |ui| {
            for (i, ligand) in coordination::LIGANDS.iter().enumerate() {
                let name = format!("Ligand: {}", ligand.name);
                if ui
                    .add_sized(
                        [width, FRAGMENT_TILE_HEIGHT],
                        egui::Button::new(
                            egui::RichText::new(ligand.name).size(FRAGMENT_TILE_FONT),
                        )
                        .selected(zmat.frag_name == name),
                    )
                    .on_hover_text(ligand.description)
                    .clicked()
                {
                    zmat.frag_name = name;
                    zmat.last_error = None;
                }
                if i % 4 == 3 {
                    ui.end_row();
                }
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
        if ui
            .add_enabled(
                chosen && site.is_some(),
                egui::Button::new(egui::RichText::new("Fill site").color(egui::Color32::WHITE))
                    .fill(ADD_FILL),
            )
            .on_disabled_hover_text("Select an open X site and an atom or ligand.")
            .clicked()
        {
            *action = site.map(|site| Action::Fill { site, all: false });
        }
        if ui
            .add_enabled(chosen && all.is_some(), egui::Button::new("Fill all"))
            .on_hover_text("Fill every vacant site on this centre in one undo step.")
            .clicked()
        {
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
    let &(centre, _) = vacant
        .iter()
        .find(|&&(_, i)| i == site)
        .ok_or("Select an open site.")?;
    let sites: Vec<_> = vacant
        .iter()
        .filter(|&&(c, i)| c == centre && (all || i == site))
        .map(|&(_, i)| i)
        .collect();
    if sites.iter().any(|i| zmat.selection.frozen.contains(i)) {
        return Err("Unfreeze the selected coordination sites first.".into());
    }
    let fragment = find_selected_fragment(zmat).ok_or("Choose an atom or ligand first.")?;
    let moving = coordination::fill(
        mol,
        centre,
        &sites,
        &fragment.xyz,
        coordination::ligand(&zmat.frag_name),
    )?;
    mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
    zmat.zmat = zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos);
    for &i in &sites {
        let (angle, dihedral) = attach::host_reference_chain(&zmat.zmat[..i], centre);
        let row = &mut zmat.zmat[i];
        row.bond_ref = Some(centre + 1);
        row.angle_ref = angle.map(|j| j + 1);
        row.dihedral_ref = dihedral.map(|j| j + 1);
    }
    attach::derive_internals(&mol.pos, &mut zmat.zmat, &sites);
    reset_fragment_targets(editor, zmat);
    set_selected_atom(zmat, &mol.atoms, None);
    zmat.selection.atoms.clear();
    if sites.len() == 1 {
        target_placement(zmat, mol, centre, moving);
        Ok(format!("Filled X{} with {}", site + 1, zmat.frag_name))
    } else {
        Ok(format!(
            "Filled {} sites with {}",
            sites.len(),
            zmat.frag_name
        ))
    }
}
