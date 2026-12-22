use super::{atom_ids, Config, State};
use crate::{
    camera::OrbitCamera,
    molecule::Molecule,
    molecule_builder::builder_ui::{self, ZMatrixBuilderState},
};
use bevy_egui::egui;

pub fn window(
    ctx: &egui::Context,
    open: &mut bool,
    state: &mut State,
    mol: &Molecule,
    zmat: &mut ZMatrixBuilderState,
    cam: &mut OrbitCamera,
) -> Option<egui::Rect> {
    state.update(mol);
    if !*open {
        return None;
    }
    let config_id = egui::Id::new("pka_backend_config_v1");
    if !state.configured {
        if let Some(config) = ctx.data_mut(|d| d.get_persisted::<Config>(config_id)) {
            state.config = config;
        }
        state.config.cores = state.config.cores.clamp(1, 4);
        state.configured = true;
    }
    if state.job.is_some() {
        ctx.request_repaint_after(std::time::Duration::from_millis(100));
    }
    egui::Window::new("pKa Estimator").id(egui::Id::new("pka_estimator"))
        .open(open).frame(crate::ui_style::window_frame(ctx)).default_size([560.0,460.0])
        .min_width(440.0).resizable(true).show(ctx,|ui| {
            crate::ui_style::modern(ui);
            let busy=state.job.is_some();
            ui.horizontal_wrapped(|ui| {
                if ui.add_enabled(!busy&&!mol.atoms.is_empty(),egui::Button::new("Add picked atoms")).on_hover_text("Pick H atoms in the viewer; Shift-click selects several. Picking a heavy atom adds its attached hydrogens.").clicked() {
                    let picked=zmat.selection.atoms.iter().copied().collect::<Vec<_>>();
                    if let Err(e)=state.add(mol,picked){state.message=Some(e);}
                }
                if ui.add_enabled(!busy&&state.rows.iter().any(|r|r.selected),crate::ui_style::primary("Estimate pKa")).clicked(){state.start(mol);}
                if busy {
                    ui.spinner();ui.weak("Predicting…");
                    if ui.button("Cancel").clicked(){state.job.as_ref().unwrap().cancel.store(true,std::sync::atomic::Ordering::Relaxed);}
                }
            });
            ui.horizontal(|ui| {
                ui.weak("Water · Fast estimate");
                ui.label("Charge");
                if ui.add_enabled(!busy,egui::DragValue::new(&mut state.charge).range(-8..=8)).on_hover_text("Starting molecule's total charge. Used for bond-order perception; known formal charges must agree.").changed(){state.invalidate();}
                ui.label("CPU");ui.add_enabled(!busy,egui::DragValue::new(&mut state.config.cores).range(1..=4));
            });
            ui.add_enabled_ui(!busy,|ui| {
                ui.horizontal(|ui| {
                    ui.add(egui::TextEdit::singleline(&mut state.ids).hint_text("Atom numbers: 8, 12, 15").desired_width(230.0));
                    if ui.small_button("Add").clicked() {
                        let result=atom_ids(&state.ids,mol.atoms.len()).and_then(|ids|state.add(mol,ids));
                        if let Err(e)=result{state.message=Some(e);}
                    }
                    if ui.small_button("Clear").clicked(){state.rows.clear();state.message=None;state.inferred=false;}
                });
            });
            if let Some(message)=&state.message{ui.colored_label(egui::Color32::LIGHT_RED,message);}
            if state.inferred{ui.colored_label(egui::Color32::YELLOW,"Provisional: bond orders or charges inferred.");}
            ui.separator();
            let height=(ui.available_height()-88.0).max(150.0);
            egui::ScrollArea::vertical().id_salt("pka_sites").max_height(height).show(ui,|ui| {
                egui::Grid::new("pka_sites_table").striped(true).min_col_width(58.0).show(ui,|ui| {
                    ui.label("Run");ui.strong("Hydrogen");ui.strong("On atom");ui.strong("pKa");ui.strong("Method");ui.label("");ui.end_row();
                    let mut remove=None;
                    for (index,row) in state.rows.iter_mut().enumerate() {
                        ui.add_enabled(!busy,egui::Checkbox::without_text(&mut row.selected));
                        if ui.selectable_label(zmat.selection.atoms.contains(&row.hydrogen),format!("H{}",row.hydrogen+1)).clicked() {
                            zmat.selection.click(Some(row.hydrogen),false);
                            builder_ui::set_selected_atom(zmat,&mol.atoms,Some(row.hydrogen));
                            cam.target=mol.pos[row.hydrogen];
                        }
                        ui.label(format!("{}{}",mol.atoms[row.donor],row.donor+1));
                        match &row.result {
                            Some(Ok(value))=>{ui.label(egui::RichText::new(format!("{value:.1}")).color(crate::ui_style::ACCENT).strong());}
                            Some(Err(error))=>{ui.label("No estimate").on_hover_text(error);}
                            None=>{ui.weak("—");}
                        }
                        ui.weak(if row.result.is_none() {"—"} else if row.rule {"Group rule"} else {"MolGpKa"})
                            .on_hover_text(if row.rule {"Rough functional-group reference value for the conjugate base. Does not resolve substituent effects."} else {"Pretrained acidity model for supported selected hydrogens."});
                        if ui.add_enabled(!busy,egui::Button::new("×").small()).clicked(){remove=Some(index);}ui.end_row();
                    }
                    if let Some(index)=remove{state.rows.remove(index);}
                });
                if state.rows.is_empty(){ui.weak("Pick hydrogens, then Add picked atoms.");}
            });
            ui.separator();
            ui.horizontal(|ui| {
                if ui.add_enabled(state.rows.iter().any(|r|r.result.is_some()),egui::Button::new("Copy results")).clicked(){ctx.copy_text(state.report(mol));}
                ui.small("Each site is estimated from the current protonation state.");
            });
            egui::CollapsingHeader::new("Backend setup & scope").show(ui,|ui| {
                let before=state.config.clone();
                ui.add_enabled_ui(!busy,|ui| {
                    ui.label("Python interpreter");ui.text_edit_singleline(&mut state.config.python);
                    ui.label("MolGpKa source folder");ui.text_edit_singleline(&mut state.config.source);
                });
                if before!=state.config{state.invalidate();}
                ui.small("Local MolGpKa acidity model; supported protonated bases use chematic-chem group reference values (rough estimates). No optimization, conformer search or frequency calculation. Equivalent H on an atom share a site estimate. No estimate is shown for unmatched sites.");
                ui.hyperlink_to("Setup and model", "https://github.com/Xundrug/MolGpKa");
                ui.small("Explicit H and correct connectivity are required. Neutral N–H acidity is distinct from the conjugate-acid pKa of an amine. Supports small organic molecules; protein environments and arbitrary C–H acidity are outside scope.");
            });
            ctx.data_mut(|d|d.insert_persisted(config_id,state.config.clone()));
        }).map(|r|r.response.rect)
}
