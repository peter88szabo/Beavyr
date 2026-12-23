//! Configuration and ordered site selection for the Coordination library.
use super::*;
use chelate::{Binding, Helicity, Ligand, Mixed, OrderedSites, Picking, Plan, Shell, LIGANDS};
use coordination::Geometry;

pub(super) fn denticity(n: usize) -> &'static str {
    match n {
        2 => "Bidentate",
        3 => "Tridentate",
        _ => "Tetradentate",
    }
}

/// Returns true on the click that requests a fresh mixed template, including
/// after undoing a previous template while the menu choice is still selected.
pub(super) fn options(ui: &mut egui::Ui, choice: &mut Geometry) -> bool {
    for n in 2..=4 {
        let active = choice
            .chelate()
            .is_some_and(|p| p.ligand.binding.donors() == n);
        if ui.selectable_label(active, denticity(n)).clicked() && !active {
            *choice = Geometry::Chelate(Plan {
                ligand: LIGANDS.iter().find(|l| l.binding.donors() == n).unwrap(),
                ..Default::default()
            });
        }
    }
    let mixed = ui
        .selectable_label(matches!(choice, Geometry::MixedChelates), "Mixed chelates")
        .clicked();
    if mixed {
        *choice = Geometry::MixedChelates;
    }
    mixed
}

fn ligand_picker(ui: &mut egui::Ui, plan: &mut Plan) {
    let n = plan.ligand.binding.donors();
    let label = |ligand: &chelate::Ligand| match ligand.binding {
        Binding::Mer => format!("{} · mer", ligand.name),
        Binding::Fac => format!("{} · fac", ligand.name),
        _ => ligand.name.to_owned(),
    };
    egui::ComboBox::from_id_salt("chelate_ligand")
        .selected_text(label(plan.ligand))
        .width(ui.available_width())
        .height(290.0)
        .truncate()
        .show_ui(ui, |ui| {
            for ligand in LIGANDS.iter().filter(|l| l.binding.donors() == n) {
                let same = std::ptr::eq(plan.ligand, ligand);
                if ui
                    .selectable_label(same, label(ligand))
                    .on_hover_text(ligand.code)
                    .clicked()
                    && !same
                {
                    plan.reversed = [false; 3];
                    plan.ligand = ligand;
                }
            }
        });
    let donors = plan.ligand.atoms[..n]
        .iter()
        .map(|a| a.0)
        .collect::<Vec<_>>()
        .join(", ");
    let charge: i32 = plan.ligand.atoms.iter().map(|a| i32::from(a.2)).sum();
    ui.small(format!(
        "{}   ·   {donors}   ·   ligand charge {charge}",
        plan.ligand.code
    ));
}

pub(super) fn configure(ui: &mut egui::Ui, plan: &mut Plan) {
    ui.spacing_mut().item_spacing.y = 5.;
    ui.spacing_mut().button_padding = egui::vec2(6., 3.);
    ui.spacing_mut().interact_size.y = 26.;
    let n = plan.ligand.binding.donors();
    let copies = plan.copies;
    ui.separator();
    ligand_picker(ui, plan);
    if n < 4 {
        ui.horizontal_wrapped(|ui| {
            ui.label("Ligands");
            ui.selectable_value(&mut plan.copies, 1, "Single");
            ui.selectable_value(&mut plan.copies, 2, "Bis");
            if n == 2 {
                ui.selectable_value(&mut plan.copies, 3, "Tris");
            }
        });
    }
    if copies != plan.copies {
        plan.reversed = [false; 3];
    }
    if plan.is_tris() {
        ui.horizontal_wrapped(|ui| {
            ui.label("Helicity");
            ui.selectable_value(&mut plan.helicity, Helicity::Delta, "Δ Right-handed");
            ui.selectable_value(&mut plan.helicity, Helicity::Lambda, "Λ Left-handed");
        });
        if let Some(ends) = plan.ligand.donor_ends() {
            arrangements(ui, &mut plan.reversed, [false; 3]);
            let names = short_ends(ui, ends.names);
            ui.small("Click a donor pair to flip that ligand.");
            ui.horizontal_wrapped(|ui| {
                for (i, reverse) in plan.reversed.iter_mut().enumerate() {
                    let [a, b] = ordered(names, *reverse);
                    if ui
                        .add(egui::Button::new(format!("{}  {a} / {b}", i + 1)).selected(*reverse))
                        .on_hover_text(format!("Flip ligand {}", i + 1))
                        .clicked()
                    {
                        *reverse = !*reverse;
                    }
                }
            });
        } else {
            ui.small("All six sites are paired automatically.");
        }
    } else if plan.is_bis_bidentate() {
        ui.small("Pick two adjacent pairs on the octahedron before placing both ligands.");
    } else {
        ui.small("Place automatically or pick the X sites yourself.");
    }
}

pub(super) fn place_buttons(
    ui: &mut egui::Ui,
    plan: Plan,
    enabled: bool,
    existing: bool,
) -> Option<Plan> {
    let bis = plan.is_bis_bidentate();
    let label = match (existing, bis, plan.copies) {
        (false, _, _) => "Place template",
        (_, true, _) => "Pick 4 X sites",
        (_, _, 3) => "Place tris complex",
        (_, _, 2) => "Place both",
        _ => "Place chelate",
    };
    let place = ui
        .add_enabled(
            enabled,
            egui::Button::new(egui::RichText::new(label).color(egui::Color32::WHITE))
                .fill(ADD_FILL),
        )
        .on_hover_text(if bis {
            "Choose sites 1–2 for the first ligand and 3–4 for the second."
        } else {
            "Place all chosen ligands on compatible sites."
        });
    let pick = !bis
        && !plan.is_tris()
        && ui
            .add_enabled(enabled, egui::Button::new("Pick sites…"))
            .on_hover_text(plan.ligand.binding.instruction())
            .clicked();
    (place.clicked() || pick).then_some(Plan {
        pick_sites: pick || (bis && existing),
        ..plan
    })
}

/// Existing octahedra can receive a new chelate after a partial fill or undo.
pub(super) fn existing(
    ui: &mut egui::Ui,
    panel: &mut PanelState,
    mol: &Molecule,
    centre: usize,
    selection: &crate::molecule_builder::selection::Selection,
    action: &mut Option<Action>,
) -> bool {
    let Some(shell) = Shell::new(mol, centre) else {
        return false;
    };
    // A trans pair left by a macrocycle can only take ordinary ligands.
    if !shell.accepts(Plan::default(), &[], &Default::default()) {
        panel.configure_chelate = false;
        return false;
    }
    if !panel.configure_chelate {
        if ui.small_button("Add chelate…").clicked() {
            panel.configure_chelate = true;
            if panel.template.geometry.chelate().is_none() {
                panel.template.geometry = Geometry::Chelate(Plan::default());
            }
        }
        return false;
    }
    card(ui).show(ui, |ui| {
        ui.set_min_width((ui.available_width() - 1.).max(0.));
        ui.horizontal_wrapped(|ui| options(ui, &mut panel.template.geometry));
        if matches!(panel.template.geometry, Geometry::MixedChelates) {
            if shell.sites.len() == 6 {
                *action = Some(Action::BeginMixed(centre));
                panel.configure_chelate = false;
            } else {
                ui.colored_label(
                    egui::Color32::YELLOW,
                    "Mixed chelates need six open X sites.",
                );
                if ui.button("Cancel").clicked() {
                    panel.configure_chelate = false;
                }
            }
            return;
        }
        let Geometry::Chelate(plan) = &mut panel.template.geometry else {
            panel.configure_chelate = false;
            return;
        };
        configure(ui, plan);
        let fits = shell.accepts(*plan, &[], selection);
        if !fits {
            ui.colored_label(
                egui::Color32::YELLOW,
                "Not enough compatible sites. Check hidden or frozen atoms.",
            );
        }
        ui.horizontal_wrapped(|ui| {
            if let Some(request) = place_buttons(ui, *plan, fits, true) {
                *action = Some(Action::BeginChelate(centre, request));
                panel.configure_chelate = false;
            }
            if ui.button("Cancel").clicked() {
                panel.configure_chelate = false;
            }
        });
    });
    true
}

pub(super) fn begin(
    centre: usize,
    plan: Plan,
    zmat: &mut ZMatrixBuilderState,
    mol: &Molecule,
) -> Result<(), String> {
    if !Shell::new(mol, centre).is_some_and(|s| s.accepts(plan, &[], &zmat.selection)) {
        return Err(
            "The requested chelates do not fit. Select a centre with enough vacant sites.".into(),
        );
    }
    zmat.chelating = Some(Picking::Repeated(OrderedSites::new(centre, plan)));
    zmat.selection.atoms.clear();
    set_selected_atom(zmat, &mol.atoms, None);
    zmat.last_error = None;
    Ok(())
}

pub(super) fn begin_mixed(
    centre: usize,
    zmat: &mut ZMatrixBuilderState,
    mol: &Molecule,
) -> Result<(), String> {
    if !Shell::new(mol, centre).is_some_and(|s| s.sites.len() == 6) {
        return Err("Mixed chelates need an octahedron with six open X sites.".into());
    }
    zmat.chelating = Some(Picking::Mixed(Mixed::new(centre)));
    zmat.selection.atoms.clear();
    set_selected_atom(zmat, &mol.atoms, None);
    zmat.last_error = None;
    Ok(())
}

/// The three first donors in the unflipped tris template share one face.
/// A manually chosen mixed layout has its own face relative to pick order.
fn arrangements(ui: &mut egui::Ui, reversed: &mut [bool; 3], face: [bool; 3]) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 4.;
        ui.spacing_mut().button_padding.x = 6.;
        ui.label("Donors");
        for (i, label) in ["Fac", "Mer 1", "Mer 2", "Mer 3"].into_iter().enumerate() {
            let mut pattern = face;
            let hint = if i == 0 {
                "Put all three first donors on one face.".to_owned()
            } else {
                pattern[i - 1] = !pattern[i - 1];
                format!("Start from the facial arrangement and reverse ligand {i}.")
            };
            let selected = *reversed == pattern || *reversed == pattern.map(|v| !v);
            if ui
                .selectable_label(selected, label)
                .on_hover_text(hint)
                .clicked()
            {
                *reversed = pattern;
            }
        }
    });
}

fn ordered<T: Copy>([a, b]: [T; 2], reverse: bool) -> [T; 2] {
    if reverse {
        [b, a]
    } else {
        [a, b]
    }
}

fn short_ends(ui: &mut egui::Ui, ends: [&'static str; 2]) -> [&'static str; 2] {
    if ends[0].len() <= 2 {
        ends
    } else {
        ui.small(format!("A = {}   ·   B = {}", ends[0], ends[1]));
        ["A", "B"]
    }
}

fn donor_mapping(
    ui: &mut egui::Ui,
    index: usize,
    ligand: Option<&Ligand>,
    sites: &[usize],
    reverse: &mut bool,
) {
    let ends = ligand.and_then(Ligand::donor_ends);
    let site = |i: usize| {
        sites
            .get(i)
            .map_or_else(|| "—".to_owned(), |s| format!("X{}", s + 1))
    };
    if let Some(ends) = ends {
        let labels = ordered(ends.labels, *reverse);
        let response = ui.small(format!(
            "{} ({})    {} ({})",
            site(0),
            labels[0],
            site(1),
            labels[1]
        ));
        let [a, b] = ordered(ends.names, *reverse);
        response.on_hover_text(format!("{} binds {a} and {} binds {b}.", site(0), site(1)));
        if ui
            .small_button(format!("Flip {}", index + 1))
            .on_hover_text(format!("Swap {a} and {b} on these two sites."))
            .clicked()
        {
            *reverse = !*reverse;
        }
    } else if let Some(ligand) = ligand {
        let [a, b] = ordered([0, 1], *reverse);
        ui.small(format!(
            "{} ({})    {} ({})",
            site(a),
            ligand.atoms[0].0,
            site(b),
            ligand.atoms[1].0
        ))
        .on_hover_text("Equivalent ends shown in template donor order.");
    } else {
        ui.small(format!("{}    {}    ·    open", site(0), site(1)));
    }
}

fn sites(
    ui: &mut egui::Ui,
    shell: &Shell,
    mut state: impl FnMut(usize) -> (bool, Result<(), &'static str>),
) -> Option<usize> {
    let mut clicked = None;
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 4.;
        ui.spacing_mut().button_padding.x = 7.;
        for &site in &shell.sites {
            let (chosen, result) = state(site);
            if ui
                .add_enabled(
                    result.is_ok(),
                    egui::Button::new(format!("X{}", site + 1)).selected(chosen),
                )
                .on_disabled_hover_text(result.err().unwrap_or_default())
                .clicked()
            {
                clicked = Some(site);
            }
        }
    });
    clicked
}

fn contact_warning(ui: &mut egui::Ui) {
    ui.colored_label(
        egui::Color32::YELLOW,
        egui::RichText::new(format!(
            "Short ligand contact under {:.1} Å. Check the geometry.",
            chelate::SHORT_CONTACT
        ))
        .small(),
    )
    .on_hover_text(
        "Try another site pair or donor order. You can still place this starting geometry.",
    );
}

fn ordered_picker(
    ui: &mut egui::Ui,
    s: &mut OrderedSites,
    mol: &Molecule,
    shell: &Shell,
    selection: &crate::molecule_builder::selection::Selection,
) -> bool {
    let plan = s.plan;
    let bis = plan.is_bis_bidentate();
    let ligand = plan.ligand;
    let n = plan.required_picks();
    let centre = s.centre;
    let title = if bis {
        format!("Bis({})", ligand.code)
    } else {
        format!(
            "Ligand {} of {} · {}",
            s.total - plan.copies + 1,
            s.total,
            ligand.code
        )
    };
    ui.strong(format!("{}{}   ·   {title}", mol.atoms[centre], centre + 1));
    ui.label(ligand.name);
    if bis {
        ui.label("Ligand 1 · picks 1–2     Ligand 2 · picks 3–4");
        if !plan.pick_sites {
            ui.small("Choose two adjacent X sites for each ligand.");
            return false;
        }
        ui.small(
            "Pick adjacent X sites in the view or below. Click a pick to undo it and later picks.",
        );
    } else {
        ui.label(ligand.binding.instruction());
        ui.small("Click X in the 3D view or below. Click again to deselect.");
        if let Some(chelate::DonorEnds { names: [a, b], .. }) = ligand.donor_ends() {
            ui.small(format!("First site binds {a}, second binds {b}."));
        }
    }
    if let Some(site) = sites(ui, shell, |site| {
        let chosen = s.picks.contains(&site);
        let mut trial = s.picks.clone();
        trial.push(site);
        let valid = chosen || shell.accepts(plan, &trial, selection);
        (
            chosen,
            valid
                .then_some(())
                .ok_or("Choose an available site matching the ligand geometry."),
        )
    }) {
        s.click(mol, Some(site), selection);
    }
    if let Some(message) = &s.message {
        ui.colored_label(egui::Color32::YELLOW, message);
    }
    let ready = s.picks.len() == n;
    let available = shell.accepts(plan, &s.picks, selection);
    if bis {
        for i in 0..2 {
            let pair = s.picks.get(2 * i..).unwrap_or_default();
            ui.horizontal_wrapped(|ui| {
                ui.label(format!("Ligand {}", i + 1));
                donor_mapping(ui, i, Some(ligand), pair, &mut s.plan.reversed[i]);
            });
        }
        let open: Vec<_> = shell
            .sites
            .iter()
            .copied()
            .filter(|x| !s.picks.contains(x))
            .collect();
        if let (true, [a, b]) = (ready, open.as_slice()) {
            let relation = match shell.winding(&s.picks[..2], &s.picks[2..]) {
                Some(Helicity::Delta) => "cis · Δ",
                Some(Helicity::Lambda) => "cis · Λ",
                None => "trans",
            };
            ui.small(format!(
                "X{} and X{} remain open · {relation}",
                a + 1,
                b + 1
            ));
        } else {
            ui.small(format!("{} of 4 selected", s.picks.len()));
        }
        if ready
            && available
            && shell.crowded(
                s.picks
                    .chunks_exact(2)
                    .enumerate()
                    .map(|(i, p)| (ligand, [p[0], p[1]], s.plan.reversed[i])),
            )
        {
            contact_warning(ui);
        }
    } else {
        let names = s
            .picks
            .iter()
            .map(|i| format!("X{}", i + 1))
            .collect::<Vec<_>>()
            .join(", ");
        ui.small(format!("{} of {n} selected    {names}", s.picks.len()));
    }
    if !available {
        ui.colored_label(
            egui::Color32::YELLOW,
            "No compatible sites left. Clear picks or show and unfreeze the sites.",
        );
    }
    ready && available
}

fn mixed_picker(
    ui: &mut egui::Ui,
    s: &mut Mixed,
    mol: &Molecule,
    shell: &Shell,
    selection: &crate::molecule_builder::selection::Selection,
) -> bool {
    ui.spacing_mut().item_spacing = egui::vec2(6., 4.);
    ui.spacing_mut().button_padding = egui::vec2(6., 3.);
    ui.spacing_mut().interact_size.y = 25.;
    ui.horizontal_wrapped(|ui| {
        ui.strong(format!("{}{}   ·   Mixed chelates", mol.atoms[s.centre], s.centre + 1));
        if s.ligands[..2].iter().all(Option::is_some) {
            if let Some(h) = shell.winding(&s.pairs[0], &s.pairs[1]) {
                ui.label(match h {
                    Helicity::Delta => "Δ Right-handed",
                    Helicity::Lambda => "Λ Left-handed",
                }).on_hover_text("The two selected pairs set the helicity. Flipping the donor order preserves it.");
            }
        }
    });
    let third = s.remaining(shell);
    for (i, label) in ["First chelate", "Second chelate", "Third chelate"]
        .into_iter()
        .enumerate()
    {
        ui.horizontal(|ui| {
            ui.add_sized(
                [108., 24.],
                egui::Label::new(label).halign(egui::Align::Min),
            );
            egui::ComboBox::from_id_salt(("mixed_ligand", i))
                .selected_text(s.ligands[i].map_or("Dummy (X, X)", |l| l.name))
                .width(ui.available_width())
                .height(290.)
                .truncate()
                .show_ui(ui, |ui| {
                    if ui
                        .selectable_label(s.ligands[i].is_none(), "Dummy (X, X)")
                        .clicked()
                    {
                        s.ligands[i] = None;
                        s.reversed[i] = false;
                        s.message = None;
                    }
                    for ligand in LIGANDS.iter().filter(|l| l.binding == Binding::Cis) {
                        let same = s.ligands[i].is_some_and(|l| std::ptr::eq(l, ligand));
                        if ui
                            .selectable_label(same, ligand.name)
                            .on_hover_text(ligand.code)
                            .clicked()
                            && !same
                        {
                            s.ligands[i] = Some(ligand);
                            s.reversed[i] = false;
                            s.message = None;
                        }
                    }
                });
        });
        ui.horizontal_wrapped(|ui| {
            if i < 2 {
                if ui
                    .add_sized(
                        [108., 25.],
                        egui::Button::new(format!("Pick pair {}", i + 1))
                            .selected(s.active == Some(i)),
                    )
                    .on_hover_text(
                        "Pick two X sites in the 3D view or below. This resets only this pair.",
                    )
                    .clicked()
                {
                    s.start(i);
                }
            } else {
                ui.add_sized([108., 25.], egui::Label::new("Automatic"))
                    .on_hover_text("The two sites left after picking pairs 1 and 2.");
            }
            let pair = s.pairs.get(i).unwrap_or(&third);
            donor_mapping(ui, i, s.ligands[i], pair, &mut s.reversed[i]);
        });
    }
    if let Some(active) = s.active {
        ui.horizontal_wrapped(|ui| {
            ui.label(format!("Pair {}", active + 1));
            if let Some(site) = sites(ui, shell, |site| {
                (
                    s.pairs[active].contains(&site),
                    s.clone().pick(shell, site, selection),
                )
            }) {
                s.click(mol, Some(site), selection);
            }
        });
    }
    let valid = s.check(shell, selection, true);
    if let Some(message) = s.message.as_deref() {
        ui.colored_label(egui::Color32::YELLOW, message);
    }
    if let Err(message) = valid {
        if s.message.is_none() {
            if let Err(error) = s.check(shell, selection, false) {
                ui.colored_label(egui::Color32::YELLOW, error);
            } else {
                ui.small(message);
            }
        }
    } else if let Some(face) = s.face(shell) {
        arrangements(ui, &mut s.reversed, face);
        if s.ligands.iter().flatten().any(|l| l.donor_ends().is_none()) {
            ui.small(
                "Fac and Mer use template donor order. Equivalent ends can give the same isomer.",
            );
        } else {
            ui.small("Fac aligns first donors. Mer flips the numbered ligand.");
        }
    } else if let [a, b] = s.remaining(shell).as_slice() {
        if s.ligands[2].is_none() {
            let relation = if shell.opposite(*a, *b) {
                "trans"
            } else {
                "cis"
            };
            ui.small(format!(
                "X{} and X{} remain open · {relation}",
                a + 1,
                b + 1
            ));
        }
    }
    if valid.is_ok() {
        let remaining = s.remaining(shell);
        let rings = s.ligands.iter().enumerate().filter_map(|(i, &ligand)| {
            let ligand = ligand?;
            let pair = s.pairs.get(i).unwrap_or(&remaining);
            Some((ligand, [pair[0], pair[1]], s.reversed[i]))
        });
        if shell.crowded(rings) {
            contact_warning(ui);
        }
    }
    valid.is_ok()
}

pub(super) fn picking(
    ui: &mut egui::Ui,
    zmat: &mut ZMatrixBuilderState,
    mol: &Molecule,
    action: &mut Option<Action>,
) -> bool {
    let Some(state) = zmat.chelating.as_mut() else {
        return false;
    };
    let Some(shell) = Shell::new(mol, state.centre()) else {
        zmat.chelating = None;
        return false;
    };
    let before = state.selected_sites();
    let mut cancel = false;
    card(ui).show(ui, |ui| {
        ui.set_min_width((ui.available_width() - 1.).max(0.));
        let (ready, label, picking) = match state {
            Picking::Repeated(s) => {
                let active = s.plan.pick_sites;
                let label = if s.plan.is_bis_bidentate() {
                    "Place both"
                } else {
                    "Place chelate"
                };
                (
                    ordered_picker(ui, s, mol, &shell, &zmat.selection),
                    label,
                    active,
                )
            }
            Picking::Mixed(s) => (
                mixed_picker(ui, s, mol, &shell, &zmat.selection),
                "Place mixed",
                true,
            ),
        };
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().button_padding.x = 7.;
            if picking {
                if ui
                    .add_enabled(ready, egui::Button::new(label).fill(ADD_FILL))
                    .clicked()
                {
                    *action = Some(Action::PlaceChelate);
                }
                if ui.button("Clear picks").clicked() {
                    match state {
                        Picking::Repeated(s) => s.click(mol, None, &zmat.selection),
                        Picking::Mixed(s) => {
                            s.pairs = Default::default();
                            s.message = None;
                        }
                    }
                }
            } else if let Picking::Repeated(s) = state {
                if ui
                    .add(egui::Button::new("Pick 4 X sites").fill(ADD_FILL))
                    .clicked()
                {
                    s.plan.pick_sites = true;
                }
            }
            cancel = ui.button("Cancel").clicked();
        });
    });
    let after = state.selected_sites();
    if cancel {
        zmat.chelating = None;
        zmat.selection.atoms.clear();
        set_selected_atom(zmat, &mol.atoms, None);
        zmat.last_error = None;
        *action = None;
    } else if before != after {
        zmat.selection.atoms = after.iter().copied().collect();
        set_selected_atom(zmat, &mol.atoms, after.last().copied());
        zmat.last_error = None;
    }
    true
}

pub(super) fn place(
    zmat: &mut ZMatrixBuilderState,
    mol: &mut Molecule,
    settings: &mut MolSettings,
) -> Result<String, String> {
    let picking = zmat.chelating.as_mut().ok_or("Choose a chelate first.")?;
    let mut finished = true;
    let message = match picking {
        Picking::Mixed(s) => s.place(mol, &zmat.selection)?,
        Picking::Repeated(s) => {
            let plan = s.plan;
            chelate::place(mol, s.centre, plan, &s.picks, &zmat.selection)?;
            let code = plan.ligand.code;
            if plan.pick_sites && plan.copies == 2 && !plan.is_bis_bidentate() {
                finished = false;
                s.plan.copies -= 1;
                s.picks.clear();
                s.message = None;
            }
            if plan.is_tris() {
                let symbol = plan.helicity.symbol();
                format!("Placed {symbol}-tris({code})")
            } else if finished && plan.copies == 2 {
                format!("Placed bis({code})")
            } else {
                format!("Placed {code} chelate")
            }
        }
    };
    mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
    zmat.zmat = zmat2xyz::xyz_to_zmat(&mol.atoms, &mol.pos);
    if finished {
        zmat.chelating = None;
    }
    set_selected_atom(zmat, &mol.atoms, None);
    zmat.selection.atoms.clear();
    Ok(message)
}
