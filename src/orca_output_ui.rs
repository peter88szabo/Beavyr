//! Open ORCA output as one job, from the CLI or either file dialog.
use std::path::{Path, PathBuf};

use bevy::prelude::*;
use bevy::tasks::{block_on, futures_lite::future, IoTaskPool, Task};
use bevy_egui::egui;

use crate::events::MoleculeChanged;
use crate::molecule::Molecule;
use crate::orbitals::{molden::OrbitalData, OrbitalState};
use crate::qchem_interfaces::{
    orca_output::{self, Output, Termination},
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
    log: LogView,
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
        let bytes = std::fs::read(path).map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
        let text = String::from_utf8(bytes)
            .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned());
        let mut output = orca_output::parse(&text).map_err(|e| format!("{}: {e}", name(path)))?;
        let mut notes = Vec::new();
        let mut loaded_modes = false;
        let mut loaded_spectrum = false;
        let natoms = output.geometry.as_ref().map_or(0, |g| g.atoms.len());
        let filename = name(path);
        let vectors = output.frequencies.as_ref().map_or(0, |f| f.rows.iter().filter(|r| r.vector.is_some()).count());

        if natoms > 0 && targets.task.is_running() {
            notes.push("A frequency calculation is running. Reload this output when it finishes to display the geometry and vibrations.".into());
        } else if natoms > 0 {
            let previous = targets.history.before(targets.mol, targets.trajectory);
            match xtb_freq::load_orca_modes(&mut output, path, targets.frequencies, targets.task) {
                Ok(loaded) => loaded_modes = loaded,
                Err(message) => notes.push(message),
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
        let summary = format!("{filename} · {status} · {structure}");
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
            log: LogView { text, ..Default::default() },
            conversion: None,
            orbital_message: None,
        });
        self.open = true;
        Ok(summary)
    }

    pub fn button(&mut self, ui: &mut egui::Ui) {
        if let Some(report) = &self.report {
            if ui.button("ORCA output…").on_hover_text(report.path.display().to_string()).clicked_once() {
                self.open = true;
            }
        }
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
                let out = &report.output;
                let (label, color) = termination(out);
                ui.colored_label(color, egui::RichText::new(label).strong());
                match out.converged {
                    Some(true) => { ui.label("Geometry optimisation converged"); }
                    Some(false) => { ui.colored_label(egui::Color32::YELLOW, "Geometry optimisation did not converge"); }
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
                report.diagnostics(ui);
                report.log.show(ui);
            });
        result.map(|r| r.response.rect)
    }
}

impl Report {
    fn frequencies(&self, ui: &mut egui::Ui, layout: &mut UiLayout, task: &XtbFrequencyTask, current: bool) {
        let Some(freq) = &self.output.frequencies else {
            ui.weak("No frequencies printed");
            return;
        };
        let n = freq.rows.iter().filter(|r| r.cm1 != 0.0).count();
        let imaginary = freq.rows.iter().filter(|r| r.cm1 < 0.0).count();
        ui.horizontal_wrapped(|ui| {
            let unit = if n == 1 { "vibration" } else { "vibrations" };
            ui.strong(format!("{n} {unit}"));
            if imaginary > 0 {
                ui.colored_label(egui::Color32::YELLOW, format!("{imaginary} imaginary"));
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

    fn diagnostics(&self, ui: &mut egui::Ui) {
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
                    ui.colored_label(color, format!("Line {}{repeats} · {}", d.line, d.message));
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

#[derive(Default)]
struct LogView {
    text: String,
    query: String,
    // Line number and byte range. Build only on demand and lay out only
    // visible rows, even for long optimisation or coupled-cluster jobs.
    visible: Vec<(usize, std::ops::Range<usize>)>,
    indexed: bool,
}

impl LogView {
    fn show(&mut self, ui: &mut egui::Ui) {
        ui.collapsing("Search output", |ui| {
            let changed = ui.add(egui::TextEdit::singleline(&mut self.query)
                .hint_text("Filter lines, e.g. SCF or Mulliken")).changed();
            if changed || !self.indexed {
                self.visible.clear();
                let query = self.query.to_ascii_lowercase();
                let mut start = 0;
                for (i, line) in self.text.split_inclusive('\n').enumerate() {
                    let end = start + line.len();
                    if query.is_empty() || line.to_ascii_lowercase().contains(&query) {
                        self.visible.push((i + 1, start..end));
                    }
                    start = end;
                }
                self.indexed = true;
            }
            let count = self.visible.len();
            let unit = if count == 1 { "line" } else { "lines" };
            ui.small(format!("{count} {unit}"));
            let mut view = egui::ScrollArea::both().id_salt("orca_text").max_height(280.0);
            if changed { view = view.vertical_scroll_offset(0.0); }
            view.show_rows(ui, ui.text_style_height(&egui::TextStyle::Monospace), self.visible.len(), |ui, range| {
                for (line, span) in &self.visible[range] {
                    let text = self.text[span.clone()].trim_end();
                    ui.add(egui::Label::new(egui::RichText::new(format!("{line:5}   {text}")).monospace())
                        .wrap_mode(egui::TextWrapMode::Extend)).on_hover_text(text);
                }
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use bevy::ecs::system::SystemState;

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
            panel.load(&path, Targets {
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
                assert!(report.loaded_spectrum && !report.loaded_modes);
                assert!(task.result.is_none());
                assert!(layout.open[Tab::UvVis.index()]);
                assert!(!uvvis.result.as_ref().unwrap().states.is_empty());
            }
        }
    }
}
