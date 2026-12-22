use super::{atom_label, residue_label, State};
use crate::{
    camera::OrbitCamera,
    molecule::Molecule,
    molecule_builder::builder_ui::{self, ZMatrixBuilderState},
};
use bevy_egui::egui;

pub fn window(
    ctx: &egui::Context,
    state: &mut State,
    mol: &Molecule,
    zmat: &mut ZMatrixBuilderState,
    cam: &mut OrbitCamera,
) -> Option<egui::Rect> {
    state.update(mol);
    if !state.open {
        return None;
    }
    if state.job.is_some() || state.pending.is_some() {
        ctx.request_repaint_after(std::time::Duration::from_millis(100));
    }
    let mut open = state.open;
    let response=egui::Window::new("Chirality Analysis").id(egui::Id::new("chirality_analysis"))
        .frame(crate::ui_style::window_frame(ctx)).open(&mut open).default_size([560.0,510.0])
        .min_width(420.0).max_height((ctx.content_rect().height()-32.0).max(240.0)).resizable(true).vscroll(true)
        .show(ctx,|ui| {
            crate::ui_style::modern(ui);
            ui.horizontal_wrapped(|ui| {
                if ui.add_enabled(state.job.is_none()&&!mol.atoms.is_empty(),crate::ui_style::primary("Analyze stereochemistry")).clicked(){state.start(mol);}
                ui.add_enabled(state.job.is_none(),egui::Checkbox::new(&mut state.implicit_h,"Account for missing H"))
                    .on_hover_text("Use virtual hydrogens from valence in the analysis copy. The displayed molecule is not modified. Assumes ordinary closed-shell chemistry and the selected residue states.");
                ui.checkbox(&mut state.watch,"Update after changes");
                if state.job.is_some(){ui.spinner();ui.weak("Analyzing…");}
            });
            if let Some(e)=&state.error {ui.colored_label(egui::Color32::LIGHT_RED,e);}
            let current=state.current(mol);
            if state.source.is_some()&&!current {ui.colored_label(egui::Color32::YELLOW,"Structure or settings changed — analyze again.");}
            if !current {
                if state.source.is_none()&&state.job.is_none(){ui.weak("Analyze the displayed structure to identify R/S centers and E/Z double bonds.");}
                return;
            }
            let Some(report)=&state.report else{return;};
            if report.inferred_bonds>0 {ui.colored_label(egui::Color32::YELLOW,"Provisional assignments: bond orders were inferred from geometry.");}
            if report.invalid_atoms>0 {
                ui.colored_label(egui::Color32::YELLOW,"Some components could not be assigned: incomplete or invalid chemistry.");
            }
            ui.horizontal_wrapped(|ui| {
                let count=|s:&str|report.centers.iter().filter(|c|c.label.as_deref()==Some(s)).count();
                ui.strong(format!("R {} · S {} · E {} · Z {}",count("R"),count("S"),report.double_bonds.iter().filter(|b|b.label.as_deref()==Some("E")).count(),report.double_bonds.iter().filter(|b|b.label.as_deref()==Some("Z")).count()));
                if count("r")+count("s")>0 {ui.label(format!("r {} · s {} (pseudoasymmetric)",count("r"),count("s")));}
                ui.checkbox(&mut state.show_unresolved,"Show unresolved");
                if ui.button("Copy report").clicked(){ui.ctx().copy_text(report_text(mol,report));}
            });
            ui.horizontal_wrapped(|ui| {
                ui.checkbox(&mut state.show_labels,"Viewport labels").on_hover_text("R/S at atoms; E/Z at bond midpoints. A ? marks inferred chemistry. Outdated labels are hidden.");
                if ui.button("Pin reference").on_hover_text("Keep these assignments for comparison after optimization or editing.").clicked() {
                    state.reference=Some((state.source.clone().unwrap(),report.clone())); state.watch=true;
                }
                if state.reference.is_some() && ui.small_button("Clear reference").clicked(){state.reference=None;}
            });
            if let Some((source,reference))=&state.reference {
                if super::comparison::compatible(source,state.source.as_ref().unwrap()) {
                    let changes=super::comparison::changes(reference,report);
                    if changes.is_empty(){ui.weak("Reference comparison: no assignment changes.");}
                    else {
                        ui.colored_label(egui::Color32::YELLOW,format!("{} stereochemistry changes",changes.len()));
                        for (ids,change) in &changes {
                            ui.label(format!("{}: {change}",ids.iter().map(|&i|atom_label(mol,i)).collect::<Vec<_>>().join("–")));
                        }
                    }
                    if ui.small_button("Copy comparison").clicked() {
                        let mut text=String::from("Stereochemistry reference comparison\n");
                        if changes.is_empty(){text.push_str("No assignment changes.\n");}
                        for (ids,change) in &changes {text.push_str(&format!("{}: {change}\n",ids.iter().map(|&i|atom_label(mol,i)).collect::<Vec<_>>().join("–")));}
                        if reference.inferred_bonds>0||report.inferred_bonds>0 {text.push_str("Provisional: bond orders inferred from geometry.\n");}
                        ui.ctx().copy_text(text);
                    }
                } else {ui.colored_label(egui::Color32::YELLOW,"Reference cannot be compared: atom order, connectivity, chemistry or H settings changed. Pin a new reference.");}
            }
            ui.separator();
            egui::ScrollArea::vertical().id_salt("chirality_centers").max_height(290.0).show(ui,|ui| {
                egui::Grid::new("chirality_table").striped(true).min_col_width(64.0).show(ui,|ui| {
                    ui.strong("Atom");ui.strong("Residue");ui.strong("Configuration");ui.end_row();
                    for center in report.centers.iter().filter(|c|state.show_unresolved||c.label.is_some()) {
                        if ui.selectable_label(state.selected==Some(center.atom),atom_label(mol,center.atom)).clicked(){
                            state.selected=Some(center.atom);
                            zmat.selection.click(Some(center.atom),false);
                            let selected=zmat.selection.active_atom(Some(center.atom),None);
                            builder_ui::set_selected_atom(zmat,&mol.atoms,selected);
                        }
                        ui.label(residue_label(mol,center.atom));
                        ui.label(egui::RichText::new(center.label.as_deref().unwrap_or("Unresolved")).strong()
                            .color(if center.label.is_some(){crate::ui_style::ACCENT}else{ui.visuals().weak_text_color()})).on_hover_text(&center.reason);
                        ui.end_row();
                    }
                });
                if report.centers.is_empty(){ui.weak("No tetrahedral candidates found within the supported scope.");}
            });
            if !report.double_bonds.is_empty() {
                ui.separator();ui.strong("Double bonds · E/Z");
                egui::Grid::new("ez_table").striped(true).show(ui,|ui| {
                    for bond in report.double_bonds.iter().filter(|b|state.show_unresolved||b.label.is_some()) {
                        let [a,b]=bond.atoms;
                        if ui.selectable_label(state.selected==Some(a),format!("{}–{}",atom_label(mol,a),atom_label(mol,b))).clicked(){
                            state.selected=Some(a);zmat.selection.click(Some(a),false);
                            builder_ui::set_selected_atom(zmat,&mol.atoms,Some(a));
                        }
                        ui.label(bond.label.as_deref().unwrap_or("Unresolved")).on_hover_text(&bond.reason);
                        if ui.small_button("Center").clicked(){cam.target=(mol.pos[a]+mol.pos[b])*0.5;}
                        ui.end_row();
                    }
                });
            }
            if let Some(center)=state.selected.and_then(|id|report.centers.iter().find(|c|c.atom==id)) {
                ui.separator();ui.horizontal(|ui| {
                    ui.strong(atom_label(mol,center.atom));
                    if ui.button("Center view").clicked(){cam.target=mol.pos[center.atom];}
                });
                ui.label(&center.reason);
                let mut neighbors=center.neighbors.iter().map(|&i|atom_label(mol,i)).collect::<Vec<_>>();
                if center.implicit_h{neighbors.push("H (implicit)".into());}
                ui.small(format!("Attached groups: {}",neighbors.join(", ")));
                if zmat.selection.hidden.contains(&center.atom){ui.weak("This atom is hidden by the current selection settings.");}
            }
            egui::CollapsingHeader::new("Chemistry assumptions & scope").show(ui,|ui| {
                ui.label(format!("{} inferred bond orders · {} virtual H · {} atoms with unspecified charge treated as neutral",report.inferred_bonds,report.implicit_h,report.neutral_assumptions));
                if report.invalid_atoms>0 {ui.label(format!("{} atoms flagged for invalid/incomplete chemistry; affected components are not assigned.",report.invalid_atoms));}
                for issue in report.issues.iter().take(12) {ui.small(issue);}
                ui.small("CIP engine: chematic-cip 1.0.33 (hierarchical digraph). Complex unresolved cases remain unassigned. Lowercase r/s indicate pseudoasymmetry.");
                ui.small("Scope: tetrahedral centers, including carbon and known quaternary ammonium. E/Z covers ordinary C=C bonds using hierarchical ligand ranking. Lone-pair centers, cumulenes, axial/planar chirality and isotope-only distinctions are not covered. R/S does not describe the sign of optical rotation.");
                ui.small("Virtual H assumes ordinary closed-shell valence; review protonation and bond orders for inferred structures. No atoms or coordinates are changed.");
            });
        });
    state.open = open;
    response.map(|r| r.response.rect)
}
fn report_text(mol: &Molecule, report: &super::analysis::Report) -> String {
    let mut text=format!("Chirality analysis — displayed 3D geometry\nInferred bond orders: {}; virtual H: {}; unspecified charges treated as neutral: {}\nAtom\tResidue\tCIP\tDetails\n",report.inferred_bonds,report.implicit_h,report.neutral_assumptions);
    if report.inferred_bonds > 0 {
        text.push_str("Assignments are provisional: bond orders inferred from geometry.\n");
    }
    for c in &report.centers {
        text.push_str(&format!(
            "{}\t{}\t{}\t{}{}\n",
            atom_label(mol, c.atom),
            residue_label(mol, c.atom),
            c.label.as_deref().unwrap_or("Unresolved"),
            c.reason,
            if c.implicit_h { " Implicit H." } else { "" }
        ));
    }
    for b in &report.double_bonds {
        text.push_str(&format!(
            "{}–{}\t\t{}\t{}\n",
            atom_label(mol, b.atoms[0]),
            atom_label(mol, b.atoms[1]),
            b.label.as_deref().unwrap_or("Unresolved"),
            b.reason
        ));
    }
    text
}
