//! Open ORCA output as one job, from the CLI or either file dialog.
use std::path::{Path, PathBuf};

use bevy::prelude::*;
use bevy::tasks::{block_on, futures_lite::future, IoTaskPool, Task};
use bevy_egui::egui;

use crate::events::MoleculeChanged;
use crate::molecule::Molecule;
use crate::orbitals::{molden::OrbitalData, OrbitalState};
use crate::output_view::OutputView;
use crate::qchem_interfaces::{
    orca_output::{self, Optimization, Output, Termination},
    orca_run,
    program::QcProgram,
    xtb_freq::{self, XtbFreqPanelState, XtbFrequencyTask},
    xtb_optimize::{self, XtbPanelState},
};
use crate::ui_layout::{Tab, UiLayout};
use crate::ui_style::ResponseExt;

#[derive(Resource, Default)]
pub(crate) struct Panel {
    report: Option<Report>,
    log: Option<OutputView>,
    open: bool,
    pub pending: Option<PathBuf>,
}

struct Report {
    path: PathBuf,
    output: Output,
    loaded_modes: bool,
    vectors: usize,
    loaded_spectrum: bool,
    notes: Vec<String>,
    companions: Vec<PathBuf>,
    conversion: Option<Task<Result<(OrbitalData, String, String), String>>>,
    orbital_message: Option<String>,
}

pub(crate) struct Targets<'a> {
    pub mol: &'a mut Molecule,
    pub settings: &'a mut crate::settings::MolSettings,
    pub camera: &'a mut crate::camera::OrbitCamera,
    pub xyz: &'a mut crate::ui::XyzBuffer,
    pub trajectory: &'a mut crate::trajectory::TrajectoryState,
    pub history: &'a mut crate::structure_history::StructureHistory,
    pub frequencies: &'a mut XtbFreqPanelState,
    pub task: &'a mut XtbFrequencyTask,
    pub uvvis: &'a mut crate::uvvis::UvVisState,
    pub layout: &'a mut UiLayout,
}

fn name(path: &Path) -> String {
    path.file_name().unwrap_or_default().to_string_lossy().into_owned()
}

fn termination(output: &Output) -> (&'static str, egui::Color32) {
    match output.termination {
        Termination::Normal => ("Normal termination", egui::Color32::LIGHT_GREEN),
        Termination::Error => ("ORCA reported an error", egui::Color32::LIGHT_RED),
        Termination::Incomplete => ("Incomplete · no termination banner", egui::Color32::YELLOW),
    }
}

impl Panel {
    pub fn load(
        &mut self,
        path: &Path,
        targets: Targets<'_>,
        changed: &mut MessageWriter<MoleculeChanged>,
    ) -> Result<String, String> {
        self.load_text(path, crate::open_file::read_text(path)?, targets, changed)
            .map(|(summary, _)| summary)
    }

    pub fn load_text(
        &mut self,
        path: &Path,
        text: String,
        targets: Targets<'_>,
        changed: &mut MessageWriter<MoleculeChanged>,
    ) -> Result<(String, bool), String> {
        let mut output = orca_output::parse(&text).map_err(|e| format!("{}: {e}", name(path)))?;
        let mut notes = Vec::new();
        let mut loaded_modes = false;
        let mut loaded_spectrum = false;
        let natoms = output.geometry.as_ref().map_or(0, |g| g.atoms.len());
        let filename = name(path);
        let vectors = output.frequencies.as_ref().map_or(0, |f| f.rows.iter().filter(|r| r.vector.is_some()).count());

        let replaced = natoms > 0 && !targets.task.is_running();
        if natoms > 0 && !replaced {
            notes.push("A frequency calculation is running. Reload this output when it finishes to display the geometry and vibrations.".into());
        } else if natoms > 0 {
            let previous = targets.history.before(targets.mol, targets.trajectory);
            match xtb_freq::load_orca_modes(&mut output, path, targets.frequencies, targets.task) {
                Ok(loaded) => {
                    loaded_modes = loaded;
                    if !loaded {
                        targets.layout.open[Tab::Vibrations.index()] = false;
                    }
                }
                Err(message) => {
                    notes.push(message);
                    targets.layout.open[Tab::Vibrations.index()] = false;
                }
            }
            let geometry = output.geometry.as_ref().unwrap();
            targets.trajectory.clear_for_structure();
            targets.mol.topology = None;
            targets.mol.atoms.clone_from(&geometry.atoms);
            targets.mol.pos.clone_from(&geometry.positions);
            targets.mol.recompute_bonds(targets.settings.bond_thresh_scale, targets.settings.hbond_cutoff);
            targets.settings.geometry_dirty = true;
            targets.settings.bond_topology_dirty = true;
            if let Some(center) = crate::ui::compute_centroid(&targets.mol.pos) {
                targets.camera.target = center;
            }
            targets.xyz.last_dir = path.parent().map(Path::to_owned);
            targets.xyz.current_file = Some(path.to_owned());
            targets.xyz.text = crate::ui::format_xyz_from_molecule(targets.mol);
            targets.xyz.warning = None;
            targets.history.replaced(previous, targets.mol, targets.trajectory, &filename);
            changed.write(MoleculeChanged::parse_xyz(true));
        } else {
            notes.push("No complete geometry was found. The current structure was left unchanged.".into());
        }

        // Limit excited-state import to the same run as the report in a
        // concatenated log. Feed the original output to the existing parser.
        let offset: usize = text.split_inclusive('\n').take(output.first_line - 1).map(str::len).sum();
        let job = &text[offset..];
        // Retire only a spectrum opened by the previous report. An
        // independently loaded UV/Vis file has its own lifecycle.
        if self.report.as_ref().is_some_and(|last| {
            last.loaded_spectrum && targets.uvvis.result.as_ref().is_some_and(|s| s.source == last.path)
        }) {
            targets.uvvis.result = None;
            targets.uvvis.orbital_link = Default::default();
            targets.uvvis.spectrum_window_open = false;
            targets.uvvis.expanded_root = None;
        }
        if crate::cli::has_excited_states(job) {
            match crate::uvvis::detect_and_parse(job, path) {
                Ok(result) => {
                    targets.uvvis.orbital_link = Default::default();
                    targets.uvvis.result = Some(result);
                    targets.uvvis.load_error = None;
                    targets.uvvis.expanded_root = None;
                    targets.layout.open[Tab::UvVis.index()] = true;
                    loaded_spectrum = true;
                }
                Err(message) => notes.push(format!("Excited states could not be read. {message}")),
            }
        }
        let status = termination(&output).0;
        let structure = match natoms {
            0 => "no geometry".to_owned(),
            1 => "1 atom".to_owned(),
            _ => format!("{natoms} atoms"),
        };
        let mut summary = format!("{filename} · {status} · {structure}");
        if let Some(spin) = output.spin {
            summary.push_str(&format!(" · {} {}", spin.reference, spin.values()));
            if let Some(delta) = spin.deviation() {
                summary.push_str(&format!(" · Δ {delta:+.6}"));
            }
            if spin.large() {
                summary.push_str(" · Large spin contamination");
            }
        }
        if let Some(check) = output.mode_check() {
            summary.push_str(" · ");
            summary.push_str(&check.message());
        }
        // No vectors are needed in the report. An incompatible or oversized
        // table can still be inspected without storing duplicate matrices.
        if let Some(freq) = &mut output.frequencies {
            for row in &mut freq.rows {
                row.vector = None;
            }
        }
        let companions = ["molden.input", "molden", "gbw"]
            .map(|ext| path.with_extension(ext))
            .into_iter().filter(|p| p.is_file()).collect();
        self.report = Some(Report {
            path: path.to_owned(), output, notes, loaded_modes, vectors, loaded_spectrum, companions,
            conversion: None,
            orbital_message: None,
        });
        if let Some(log) = self.log.as_mut().filter(|log| log.path == path) {
            log.reload(text);
        } else {
            self.log = Some(OutputView::new(path.to_owned(), text));
        }
        self.open = true;
        Ok((summary, replaced))
    }

    pub fn show_text(&mut self, path: &Path, text: String) {
        self.report = None;
        self.open = false;
        let mut log = OutputView::new(path.to_owned(), text);
        log.show();
        self.log = Some(log);
    }

    pub fn button(&mut self, ui: &mut egui::Ui) {
        if let Some(report) = &self.report {
            if ui.button("ORCA output…").on_hover_text(report.path.display().to_string()).clicked_once() {
                self.open = true;
            }
        } else if let Some(log) = &mut self.log {
            if ui.button("Search output…").on_hover_text(log.path.display().to_string()).clicked_once() {
                log.show();
            }
        }
    }

    pub fn text_window(&mut self, ctx: &egui::Context) -> Option<egui::Rect> {
        let log = self.log.as_mut()?;
        if (self.open || log.is_open())
            && ctx.input_mut(|i| i.consume_key(egui::Modifiers::COMMAND, egui::Key::F))
        {
            log.show();
        }
        log.window(ctx)
    }

    pub fn window(
        &mut self,
        ctx: &egui::Context,
        mol: &Molecule,
        layout: &mut UiLayout,
        opt: &XtbPanelState,
        orbitals: &mut OrbitalState,
        task: &XtbFrequencyTask,
        spectrum: &crate::uvvis::UvVisState,
        animating_mode: bool,
    ) -> Option<egui::Rect> {
        let report = self.report.as_mut()?;
        let log = self.log.as_mut()?;
        report.poll_orbitals(mol, layout, orbitals);
        let right = (ctx.viewport_rect().right() - 480.0).max(64.0);
        let result = egui::Window::new("ORCA output")
            .open(&mut self.open)
            .frame(crate::ui_style::window_frame(ctx))
            .default_pos([right, 14.0])
            .default_size([372.0, 620.0])
            .max_height((ctx.viewport_rect().height() - 84.0).max(160.0))
            .vscroll(true)
            .show(ctx, |ui| {
                crate::ui_style::modern(ui);
                ui.horizontal_wrapped(|ui| {
                    ui.strong(name(&report.path)).on_hover_text(report.path.display().to_string());
                    if ui.small_button("Reload").on_hover_text("Read the latest output and restore its geometry").clicked_once() {
                        self.pending = Some(report.path.clone());
                    }
                });
                if ui.button("Search output…")
                    .on_hover_text("Open the full numbered file in a separate window (Ctrl+F)")
                    .clicked_once()
                {
                    log.show();
                }
                let out = &report.output;
                let (label, color) = termination(out);
                ui.colored_label(color, egui::RichText::new(label).strong());
                let search = if out.optimization == Some(Optimization::TransitionState) {
                    "Transition-state optimisation"
                } else {
                    "Geometry optimisation"
                };
                match out.converged {
                    Some(true) => { ui.label(format!("{search} converged")); }
                    Some(false) => { ui.colored_label(egui::Color32::YELLOW, format!("{search} did not converge")); }
                    None => {}
                }
                let current = out.geometry.as_ref().is_some_and(|g| g.matches(&mol.atoms, &mol.pos));
                if let Some(g) = &out.geometry {
                    let line = out.geometry_line.unwrap_or_default();
                    let count = g.atoms.len();
                    let unit = if count == 1 { "atom" } else { "atoms" };
                    ui.label(format!("Last geometry · {count} {unit} · line {line}"));
                    if !current && animating_mode && report.loaded_modes {
                        ui.weak("Mode animation in progress");
                    } else if !current {
                        ui.weak("The displayed geometry differs from this output.");
                    }
                }
                if let Some(e) = out.energy {
                    ui.monospace(format!("Last energy   {e:.10} Eh"));
                }
                ui.horizontal_wrapped(|ui| {
                    if let Some(q) = out.charge { ui.label(format!("Charge {q}")); }
                    if let Some(m) = out.multiplicity { ui.label(format!("Multiplicity {m}")); }
                    if let Some(version) = &out.version { ui.weak(format!("ORCA {version}")); }
                });
                report.spin(ui, log);
                for note in &report.notes {
                    ui.colored_label(egui::Color32::YELLOW, note);
                }
                if !out.diagnostics.is_empty() {
                    let errors = out.diagnostics.iter().filter(|d| d.error).count();
                    let warnings = out.diagnostics.len() - errors;
                    if errors > 0 {
                        ui.colored_label(egui::Color32::LIGHT_RED, format!("Errors · {errors}"));
                    }
                    if warnings > 0 {
                        ui.colored_label(egui::Color32::YELLOW, format!("Warnings · {warnings}"));
                    }
                }
                ui.separator();
                report.frequencies(ui, layout, task, current);
                if report.loaded_spectrum {
                    let active = spectrum.result.as_ref().is_some_and(|s| s.source == report.path);
                    if ui.add_enabled(active, egui::Button::new("Open UV/Vis spectrum"))
                        .on_disabled_hover_text("Reload this output to restore its spectrum.").clicked_once() {
                        layout.open[Tab::UvVis.index()] = true;
                    }
                }
                report.orbital_buttons(ui, current, opt);
                ui.separator();
                report.diagnostics(ui, log);
            });
        result.map(|r| r.response.rect)
    }
}

impl Report {
    fn spin(&self, ui: &mut egui::Ui, log: &mut OutputView) {
        let Some(spin) = self.output.spin else {
            if self.output.geometry.is_some() {
                ui.weak("Spin contamination · no value printed for this geometry");
            }
            return;
        };
        ui.horizontal_wrapped(|ui| {
            ui.strong("Spin contamination");
            if ui.link(spin.reference)
                .on_hover_text(format!(
                    "Jump to line {}. This value belongs to the reference determinant. \
                     A subsequent CCSD(T) or other correlated energy has its own wavefunction. \
                     For UKS, use this diagnostic with caution.", spin.line
                ))
                .clicked_once()
            {
                log.show_line(spin.line);
            }
        });
        ui.label(spin.values());
        if let Some(delta) = spin.deviation() {
            let label = if spin.large() {
                ui.colored_label(egui::Color32::YELLOW, format!("Large spin contamination · Δ {delta:+.6}"))
            } else {
                ui.label(format!("Deviation Δ {delta:+.6}"))
            };
            label.on_hover_text(
                "Δ = <S²> − S(S+1). Beavyr flags a deviation of at least 10% of the ideal value, \
                 or 0.10 for a singlet. This is a screening guide. Broken-symmetry states can \
                 have an intentional deviation."
            );
        }
    }

    fn frequencies(&self, ui: &mut egui::Ui, layout: &mut UiLayout, task: &XtbFrequencyTask, current: bool) {
        let check = self.output.mode_check();
        if let Some(check) = check {
            if check.excessive() {
                ui.colored_label(egui::Color32::YELLOW, egui::RichText::new(check.message()).strong());
            } else if check.imaginary.is_none() {
                ui.weak(check.message());
            } else {
                ui.label(check.message());
            }
        }
        let Some(freq) = &self.output.frequencies else {
            if check.is_none() {
                ui.weak("No frequencies printed");
            }
            return;
        };
        let n = freq.rows.iter().filter(|r| r.cm1 != 0.0).count();
        let imaginary = freq.rows.iter().filter(|r| r.cm1 < 0.0).count();
        ui.horizontal_wrapped(|ui| {
            let unit = if n == 1 { "vibration" } else { "vibrations" };
            ui.strong(format!("{n} {unit}"));
            if imaginary > 0 && check.is_none() {
                ui.colored_label(egui::Color32::YELLOW, format!("{imaginary} imaginary"));
            } else if check.is_some_and(|c| c.imaginary.is_none()) {
                ui.weak(format!("{imaginary} imaginary in printed table"));
            }
        });
        let active = task.matches_orca_output(&self.output);
        if self.loaded_modes && ui.add_enabled(current && active, crate::ui_style::primary("Open vibrations…"))
            .on_disabled_hover_text("Reload the output to restore its geometry and modes.")
            .clicked_once() {
            layout.open[Tab::Vibrations.index()] = true;
        }
        if self.loaded_modes && self.vectors < n {
            ui.small(format!("Complete displacement vectors for {} of {n} vibrations", self.vectors));
        }
        if let Some(scale) = freq.scale.filter(|s| (s - 1.0).abs() > 1e-8) {
            ui.small(format!("ORCA scale {scale} already applied"));
        }
        if let Some(first) = freq.rows.iter().filter(|r| r.cm1 != 0.0).min_by(|a, b| a.cm1.total_cmp(&b.cm1)) {
            ui.label(format!("Lowest frequency   {:.2} cm^-1", first.cm1));
        }
        ui.collapsing(format!("Printed frequencies · line {}", freq.line), |ui| {
            ui.monospace("Mode       cm^-1      IR (km/mol)");
            egui::ScrollArea::vertical().id_salt("orca_frequencies").max_height(172.0)
                .show_rows(ui, ui.text_style_height(&egui::TextStyle::Monospace), freq.rows.len(), |ui, range| {
                    for row in &freq.rows[range] {
                        let ir = row.intensity.map_or_else(|| "—".into(), |v| format!("{v:.2}"));
                        ui.monospace(format!("{:4} {:10.2} {:13}", row.number, row.cm1, ir));
                    }
                });
        });
    }

    fn diagnostics(&self, ui: &mut egui::Ui, log: &mut OutputView) {
        let diagnostics = &self.output.diagnostics;
        if diagnostics.is_empty() {
            ui.weak("No warnings or errors detected");
            return;
        }
        egui::CollapsingHeader::new("Warnings and errors")
            .default_open(true)
            .show(ui, |ui| {
                for d in diagnostics.iter().filter(|d| d.error).chain(diagnostics.iter().filter(|d| !d.error)) {
                    let color = if d.error { egui::Color32::LIGHT_RED } else { egui::Color32::YELLOW };
                    let repeats = if d.count > 1 { format!(" ×{}", d.count) } else { String::new() };
                    let label = egui::RichText::new(format!("Line {}{repeats} · {}", d.line, d.message)).color(color);
                    if ui.add(egui::Link::new(label)).on_hover_text("Show this line in the output").clicked_once() {
                        log.show_line(d.line);
                    }
                }
            });
    }
}

impl Report {
    fn orbital_buttons(&mut self, ui: &mut egui::Ui, current: bool, opt: &XtbPanelState) {
        if self.output.geometry.is_none() {
            return;
        }
        if self.conversion.is_some() {
            ui.label("Reading orbitals…");
        } else {
            let mut selected = None;
            ui.add_enabled_ui(current, |ui| {
                for path in &self.companions {
                    let label = if is_gbw(path) { "Convert .gbw and show orbitals" } else { "Show Molden orbitals" };
                    if ui.button(label)
                        .on_disabled_hover_text("Reload the output to restore its geometry.")
                        .on_hover_text(path.display().to_string()).clicked_once()
                    {
                        selected = Some(path.clone());
                    }
                }
                if ui.small_button("Choose .gbw or Molden…")
                    .on_disabled_hover_text("Reload the output to restore its geometry.")
                    .on_hover_text("Select a matching orbital file. GBW conversion uses the configured ORCA installation.")
                    .clicked_once()
                {
                    let mut dialog = crate::recent_dir::open()
                        .add_filter("ORCA wavefunction or Molden", &["gbw", "GBW", "molden", "input", "mld", "MOLDEN"]);
                    if let Some(parent) = self.path.parent() {
                        dialog = dialog.set_directory(parent);
                    }
                    selected = crate::recent_dir::pick_file(dialog);
                }
            });
            if let Some(path) = selected {
                let configured = opt.paths.iter().find(|(p, _)| *p == QcProgram::Orca)
                    .map(|(_, p)| p.clone()).unwrap_or_default();
                self.orbital_message = None;
                self.conversion = Some(IoTaskPool::get().spawn(async move {
                    read_orbitals(&path, &configured)
                }));
            }
        }
        if let Some(message) = &self.orbital_message {
            ui.colored_label(egui::Color32::LIGHT_RED, message);
        }
    }

    fn poll_orbitals(&mut self, mol: &Molecule, layout: &mut UiLayout, state: &mut OrbitalState) {
        let Some(task) = &mut self.conversion else { return };
        let Some(result) = block_on(future::poll_once(task)) else { return };
        self.conversion = None;
        match result {
            Err(message) => self.orbital_message = Some(message),
            Ok((data, text, file)) => {
                let matches = self.output.geometry.as_ref().is_some_and(|g| {
                    g.matches(&mol.atoms, &mol.pos) && g.matches(&data.atoms, &data.positions)
                });
                if !matches {
                    self.orbital_message = Some("The orbital geometry differs from the ORCA output or the current structure.".into());
                    return;
                }
                state.last_dir = self.path.parent().map(Path::to_owned);
                state.adopt(data, Some(file), Some(format!("ORCA · {}", name(&self.path))), Some(text));
                layout.open[Tab::Surface.index()] = true;
            }
        }
    }
}

fn is_gbw(path: &Path) -> bool {
    path.extension().is_some_and(|ext| ext.eq_ignore_ascii_case("gbw"))
}

/// Convert only after an explicit click. The input directory may be read-only,
/// or contain other calculations and a Molden file the user wants to keep.
fn read_orbitals(path: &Path, configured: &str) -> Result<(OrbitalData, String, String), String> {
    let (text, filename) = if is_gbw(path) {
        let binary = xtb_optimize::resolve_program_executable(QcProgram::Orca, configured)?
            .canonicalize().map_err(|e| e.to_string())?;
        let dir = xtb_optimize::create_xtb_run_dir(&xtb_optimize::xtb_scratch_dir())?;
        let result = (|| {
            let gbw = dir.join(format!("{}.gbw", orca_run::JOB_BASENAME));
            std::fs::copy(path, gbw).map_err(|e| format!("Could not copy {}: {e}", name(path)))?;
            let molden = orca_run::convert_to_molden(&binary, &dir)?;
            std::fs::read_to_string(molden).map_err(|e| format!("Could not read the converted orbitals: {e}"))
        })();
        xtb_optimize::discard_xtb_run_dir(&dir);
        (result?, name(&path.with_extension("molden.input")))
    } else {
        (std::fs::read_to_string(path).map_err(|e| format!("Cannot read {}: {e}", name(path)))?, name(path))
    };
    let data = crate::orbitals::molden::parse_molden(&text).map_err(|e| e.to_string())?;
    Ok((data, text, filename))
}

#[cfg(test)]
mod tests {
    use super::*;
    use bevy::ecs::system::SystemState;

    #[test]
    fn open_file_routes_outputs_and_preserves_a_structure_for_text_only_files() {
        let mut world = World::new();
        world.init_resource::<Messages<MoleculeChanged>>();
        let mut writers = SystemState::<MessageWriter<MoleculeChanged>>::new(&mut world);
        let mut changed = writers.get_mut(&mut world).unwrap();
        let mut panel = Panel::default();
        let mut history = crate::structure_history::StructureHistory::detached();
        let mut mol = Molecule::empty();
        let mut xyz = crate::ui::XyzBuffer::default();
        let mut camera = crate::camera::OrbitCamera::default();
        let mut settings = crate::settings::MolSettings::default();
        let mut trajectory = crate::trajectory::TrajectoryState::default();
        let mut task = XtbFrequencyTask::default();
        let mut frequencies = XtbFreqPanelState::default();
        let mut uvvis = crate::uvvis::UvVisState::default();
        let mut orbitals = OrbitalState::default();
        let mut layout = UiLayout::default();
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        macro_rules! pick {
            ($file:literal) => {
                crate::open_file::load(
                    &root.join($file),
                    Targets {
                        mol: &mut mol, settings: &mut settings, camera: &mut camera,
                        xyz: &mut xyz, trajectory: &mut trajectory, history: &mut history,
                        frequencies: &mut frequencies, task: &mut task, uvvis: &mut uvvis,
                        layout: &mut layout,
                    },
                    &mut panel, &mut orbitals, &mut changed,
                )
            };
        }
        assert!(pick!("examples/TS_Gamma-3-6_ZZ-S_11.out").unwrap());
        assert!(panel.open && panel.report.as_ref().unwrap().loaded_modes);
        assert_eq!(mol.atoms.len(), 19);
        let log = panel.log.as_mut().unwrap();
        log.show();
        panel.open = false;
        let ctx = egui::Context::default();
        let mut frame = ctx.run_ui(Default::default(), |ui| {
            assert!(panel.text_window(ui.ctx()).is_some());
        });
        frame.textures_delta.clear();
        assert!(pick!("tests/fixtures/h2o2_g98.out").unwrap());
        assert!(layout.open[Tab::Vibrations.index()]);
        assert!(panel.report.is_none());
        assert_eq!(mol.atoms.len(), 4);
        let imported = task.result.as_ref().unwrap();
        assert_eq!(imported.frequencies_cm1.len(), 6);
        assert!(imported.source_note.as_deref().unwrap().contains("xTB"));
        assert!(task.pending_geometry.is_none());
        assert!(pick!("tests/fixtures/tracking_water_a.molden").unwrap());
        assert!(layout.open[Tab::Surface.index()]);
        assert_eq!(mol.atoms.len(), 3);
        assert!(pick!("tests/fixtures/behemoth_water_trajectory.xyz").unwrap());
        assert!(layout.open[Tab::Trajectory.index()]);
        let frame_count = trajectory.frames.len();
        assert!(frame_count > 1);
        let positions = mol.pos.clone();
        xyz.text = "draft coordinates".into();
        assert!(!pick!("tests/fixtures/behemoth_ch2o_stddft.log").unwrap());
        assert!(layout.open[Tab::UvVis.index()]);
        assert!(uvvis.result.is_some());
        assert!(!pick!("tests/fixtures/behemoth_water_opt.log").unwrap());
        assert!(pick!("Cargo.toml").is_err());
        let log = panel.log.as_ref().unwrap();
        assert!(log.is_open());
        assert!(log.path.ends_with("behemoth_water_opt.log"));
        assert_eq!(mol.pos, positions);
        assert_eq!(trajectory.frames.len(), frame_count);
        assert_eq!(xyz.text, "draft coordinates");
        assert!(pick!("examples/TS_Gamma-3-6_ZZ-S_11_Compound_1.hess").unwrap());
        assert_eq!(mol.atoms.len(), 19);
        assert!(trajectory.frames.is_empty());
    }

    #[test]
    fn one_output_loads_geometry_and_modes_then_a_new_spectrum_clears_the_modes() {
        let mut world = World::new();
        world.init_resource::<Messages<MoleculeChanged>>();
        let mut writers = SystemState::<MessageWriter<MoleculeChanged>>::new(&mut world);
        let mut changed = writers.get_mut(&mut world).unwrap();
        let mut panel = Panel::default();
        let mut history = crate::structure_history::StructureHistory::detached();
        let mut mol = Molecule::empty();
        let mut xyz = crate::ui::XyzBuffer::default();
        let mut camera = crate::camera::OrbitCamera::default();
        let mut settings = crate::settings::MolSettings::default();
        let mut trajectory = crate::trajectory::TrajectoryState::default();
        let mut task = XtbFrequencyTask::default();
        let mut frequencies = XtbFreqPanelState::default();
        frequencies.frequency_scale = 0.974;
        let mut uvvis = crate::uvvis::UvVisState::default();
        let mut layout = UiLayout::default();
        for (i, relative) in [
            "examples/TS_Gamma-3-6_ZZ-S_11.out",
            "examples/AbsorptionSpectrum/Exc_TPSSh-D4-def2-TZVP_SCMwater_16.out",
            "examples/TS_Gamma-3-6_ZZ-S_11.out",
        ].iter().enumerate() {
            let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(relative);
            let summary = panel.load(&path, Targets {
                mol: &mut mol, settings: &mut settings, camera: &mut camera, xyz: &mut xyz,
                trajectory: &mut trajectory, history: &mut history, frequencies: &mut frequencies,
                task: &mut task, uvvis: &mut uvvis, layout: &mut layout,
            }, &mut changed).unwrap();
            let report = panel.report.as_ref().unwrap();
            assert!(report.output.geometry.as_ref().unwrap().matches(&mol.atoms, &mol.pos));
            assert_eq!(xyz.current_file.as_deref(), Some(path.as_path()));
            assert!(panel.open && !trajectory.playing);
            assert!(task.pending_geometry.is_none());
            if i != 1 {
                assert!(summary.contains("UHF reference"));
                assert!(summary.contains("Large spin contamination"));
                assert!(summary.contains("1 imaginary frequency, as expected"));
                assert!(task.matches_orca_output(&report.output));
                assert!(uvvis.result.is_none());
                assert!(report.loaded_modes && !report.loaded_spectrum);
                assert_eq!(mol.atoms.len(), 19);
                assert_eq!(frequencies.frequency_scale, 1.0);
                let r = task.result.as_ref().unwrap();
                assert_eq!(r.frequencies_cm1[0], -602.61);
                assert_eq!(r.negative_indices, [0]);
                assert_eq!(r.zero_indices, [1, 2, 3, 4, 5, 6]);
                assert_eq!(r.ir_intensities_km_mol[7], 3.74);
                assert!(r.is_animatable(0) && r.is_animatable(7) && !r.is_animatable(1));
                task.archive().validate().unwrap();
            } else {
                assert!(summary.contains("UKS reference"));
                assert!(!summary.contains("Large spin contamination"));
                assert!(!summary.contains("imaginary"));
                assert!(report.loaded_spectrum && !report.loaded_modes);
                assert!(task.result.is_none());
                assert!(!layout.open[Tab::Vibrations.index()]);
                assert!(layout.open[Tab::UvVis.index()]);
                assert!(!uvvis.result.as_ref().unwrap().states.is_empty());
            }
        }
    }
}
