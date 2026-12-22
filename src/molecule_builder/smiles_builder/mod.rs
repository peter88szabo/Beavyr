//! Floating, asynchronous SMILES-to-3D builder. Results remain previews until Insert.
pub(super) mod generate;
#[cfg(test)]
mod tests;
use super::builder_ui::{self, BuilderChange, EditorRotateState, ZMatrixBuilderState};
use crate::{molecule::Molecule, settings::MolSettings, trajectory::TrajectoryState};
use bevy_egui::egui;
use std::sync::{mpsc, Arc, Mutex};
type ResultMessage = (String, u64, Result<generate::Generated, String>);
#[derive(Clone)]
pub struct State {
    pub open: bool,
    input: String,
    fragment_name: String,
    message: Option<String>,
    seed: u64,
    source: Option<(String, u64)>,
    result: Option<generate::Generated>,
    job: Option<Arc<Mutex<mpsc::Receiver<ResultMessage>>>>,
    error: Option<String>,
    yaw: f32,
    pitch: f32,
    zoom: f32,
    show_h: bool,
}
impl Default for State {
    fn default() -> Self {
        Self {
            open: false,
            input: String::new(),
            fragment_name: String::new(),
            message: None,
            seed: 42,
            source: None,
            result: None,
            job: None,
            error: None,
            yaw: 0.3,
            pitch: -0.3,
            zoom: 1.0,
            show_h: false,
        }
    }
}
impl State {
    fn current(&self) -> bool {
        self.source
            .as_ref()
            .is_some_and(|(s, n)| s == self.input.trim() && *n == self.seed)
    }
    fn start(&mut self) {
        if self.job.is_some() {
            return;
        }
        let input = self.input.trim().to_owned();
        let seed = self.seed;
        let (send, recv) = mpsc::channel();
        self.error = None;
        self.result = None;
        self.source = None;
        match std::thread::Builder::new()
            .name("smiles-3d".into())
            .spawn(move || {
                let result = std::panic::catch_unwind(|| generate::generate(&input, seed))
                    .unwrap_or_else(|_| {
                        Err("The 3D library could not generate this molecule.".into())
                    });
                let _ = send.send((input, seed, result));
            }) {
            Ok(_) => self.job = Some(Arc::new(Mutex::new(recv))),
            Err(e) => self.error = Some(format!("Could not start generation: {e}")),
        }
    }
    fn poll(&mut self) {
        let Some(job) = &self.job else {
            return;
        };
        let outcome = job.lock().unwrap_or_else(|e| e.into_inner()).try_recv();
        match outcome {
            Ok((input, seed, result)) => {
                self.job = None;
                self.source = Some((input, seed));
                match result {
                    Ok(g) => {
                        self.result = Some(g);
                        self.error = None;
                    }
                    Err(e) => self.error = Some(e),
                }
            }
            Err(mpsc::TryRecvError::Disconnected) => {
                self.job = None;
                self.error = Some("Generation worker disconnected.".into());
            }
            Err(mpsc::TryRecvError::Empty) => {}
        }
    }
}
pub fn window(
    ctx: &egui::Context,
    zmat: &mut ZMatrixBuilderState,
    editor: &mut EditorRotateState,
    mol: &mut Molecule,
    settings: &mut MolSettings,
    traj: &mut TrajectoryState,
) -> (Option<egui::Rect>, BuilderChange) {
    let mut state = std::mem::take(&mut zmat.smiles);
    state.poll();
    if !state.open {
        zmat.smiles = state;
        return (None, BuilderChange::None);
    }
    if state.job.is_some() {
        ctx.request_repaint_after(std::time::Duration::from_millis(100));
    }
    let mut open = state.open;
    let mut insert = false;
    let window=egui::Window::new("SMILES → 3D").id(egui::Id::new("smiles_builder"))
        .frame(crate::ui_style::window_frame(ctx)).open(&mut open).default_size([500.0,430.0]).min_width(380.0).resizable(true).vscroll(true)
        .show(ctx,|ui|{
            crate::ui_style::modern(ui);
            ui.add(egui::TextEdit::multiline(&mut state.input).font(egui::TextStyle::Monospace).hint_text("Paste SMILES, e.g. CC(=O)Oc1ccccc1C(=O)O").desired_rows(3).desired_width(f32::INFINITY));
            ui.horizontal_wrapped(|ui|{
                if ui.add_enabled(state.job.is_none()&&!state.input.trim().is_empty(),crate::ui_style::primary("Generate 3D")).clicked(){state.start();}
                ui.label("Seed");ui.add(egui::DragValue::new(&mut state.seed).range(0..=u32::MAX as u64));
                ui.checkbox(&mut state.show_h,"Show H");
                if state.job.is_some(){ui.spinner();ui.weak("Generating…");}
            });
            if let Some(message)=&state.message {ui.label(message);}
            if let Some(error)=&state.error {ui.colored_label(egui::Color32::LIGHT_RED,error);}
            if state.result.is_some()&&!state.current(){ui.colored_label(egui::Color32::YELLOW,"SMILES or seed changed — generate a new preview.");}
            if state.current(){if let Some(g)=&state.result{
                ui.horizontal(|ui|{ui.strong(&g.formula);ui.label(format!("Charge {:+}",g.charge));});
                let moving=(0..g.molecule.atoms.len()).collect::<Vec<_>>();
                super::peptide_builder::draw_preview(ui,&g.molecule,&moving,&mut state.yaw,&mut state.pitch,&mut state.zoom,state.show_h);
                ui.horizontal_wrapped(|ui|{
                    if ui.add_enabled(state.job.is_none(),crate::ui_style::primary(if mol.atoms.is_empty(){"Insert molecule"}else{"Insert beside current structure"})).clicked(){insert=true;}
                });
                ui.collapsing("Save to My fragments",|ui|{
                    ui.horizontal(|ui|{
                        ui.add(egui::TextEdit::singleline(&mut state.fragment_name).hint_text("Fragment name").char_limit(80));
                        if ui.add_enabled(!state.fragment_name.trim().is_empty(),egui::Button::new("Save geometry")).clicked(){
                            let ids=(0..g.molecule.atoms.len()).collect::<Vec<_>>();
                            let outcome=super::custom_fragments::Fragment::from_selection(&state.fragment_name,&g.molecule,&ids,0)
                                .and_then(|f|zmat.custom_fragments.save(f));
                            match outcome{Ok(_)=>{state.message=Some(format!("Saved {} to My fragments.",state.fragment_name.trim()));state.error=None;},Err(e)=>state.error=Some(e)}
                        }
                    });
                    ui.small("Reusable coordinate fragment. Save a project to retain formal charges and bond orders.");
                });
                ui.collapsing("Generation details",|ui|{ui.small(&g.details);ui.small("chematic 1.0.33 · experimental 3D pipeline. Declared stereo is verified. No global-minimum claim. Hydrogen atoms, formal charges and bond orders are retained on insertion.");});
            }}
            if state.result.is_none()&&state.job.is_none(){ui.weak("One organic molecule · explicit hydrogens · verified declared stereochemistry");}
        });
    let mut change = BuilderChange::None;
    if insert && state.current() {
        if let Some(g) = &state.result {
            match generate::append(mol, g).and_then(|build| {
                builder_ui::insert_smiles(build, editor, zmat, mol, settings, traj)
            }) {
                Ok(c) => {
                    change = c;
                    state.error = None;
                    open = false;
                }
                Err(e) => state.error = Some(e),
            }
        }
    }
    state.open = open;
    zmat.smiles = state;
    (window.map(|w| w.response.rect), change)
}
