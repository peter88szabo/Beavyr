//! Runs `xtb --opt` in the background and hands back its optimization
//! trajectory. Ported from `Tautomer`'s `qchem_interface/xtbrun.rs`, which
//! already solved cancellation and non-blocking process management; adapted
//! here to Beavyr's own `AsyncComputeTaskPool` idiom (see
//! `src/orbitals/mod.rs`) rather than importing Tautomer's plugin shape.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use bevy::prelude::*;
use bevy::tasks::{block_on, futures_lite::future, AsyncComputeTaskPool, Task};

use crate::events::MoleculeChanged;
use crate::molecule::Molecule;
use crate::settings::MolSettings;
use crate::trajectory::{self, TrajectoryState};

use bevy_egui::egui;
use crate::ui_style::ResponseExt;

use super::config;
use super::method::MethodConfig;
use super::method_ui::method_config_ui;
use super::program::QcProgram;
use super::valence::validate_electronic_state;

/// Charge/multiplicity inputs and the xTB path field, plus the last
/// validation result -- everything the panel needs to redraw itself and
/// nothing that belongs to the optimization run itself (that lives in
/// `XtbOptimizationTask`).
#[derive(Resource)]
#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct XtbPanelState {
    pub charge: i32,
    pub multiplicity: i32,
    /// Which external program runs the optimization.
    pub program: QcProgram,
    /// One path per program, so switching programs switches paths rather than
    /// overwriting the one the user set for the other.
    pub paths: Vec<(QcProgram, String)>,
    /// The level of theory to optimize at. Its own copy, not shared with the
    /// frequency panel: optimizing and then taking a Hessian at a different
    /// level is a legitimate thing to want.
    pub method: MethodConfig,
    /// Whether the energy-vs-iteration plot window is open. Kept here rather
    /// than in `XtbOptimizationTask` because it is purely a UI toggle, not
    /// part of the run itself.
    pub energy_plot_open: bool,
    /// Whether the optimization summary window is open. Like the plot flag,
    /// a UI toggle rather than part of the run.
    pub summary_open: bool,
    /// Valence warnings are only shown once the user has actually tried to
    /// optimize with the current charge/multiplicity -- not the instant the
    /// panel is drawn for whatever structure happens to be on screen, which
    /// read as unsolicited noise for a perfectly ordinary molecule (an
    /// aromatic ring, before the bond-order fix, or any atom the heuristic
    /// is simply unsure about). A hard `ElectronicStateError` is different:
    /// it explains why the Optimize button is disabled, so it stays visible
    /// immediately.
    pub show_warnings: bool,
}

impl XtbPanelState {
    /// The path currently entered for the selected program.
    pub fn path(&self) -> &str {
        self.paths
            .iter()
            .find(|(p, _)| *p == self.program)
            .map(|(_, path)| path.as_str())
            .unwrap_or("")
    }

    /// Editable access to the selected program's path, so the one text field
    /// always writes to the program it is showing.
    pub fn path_mut(&mut self) -> &mut String {
        let program = self.program;
        if !self.paths.iter().any(|(p, _)| *p == program) {
            self.paths.push((program, String::new()));
        }
        self.paths
            .iter_mut()
            .find(|(p, _)| *p == program)
            .map(|(_, path)| path)
            .expect("just inserted if missing")
    }
}

impl Default for XtbPanelState {
    fn default() -> Self {
        Self {
            program: QcProgram::default(),
            // A saved path per program; xTB falls back to a sensible guess so
            // a first run needs no configuration on a normal installation.
            paths: QcProgram::ALL
                .iter()
                .map(|&p| {
                    let saved = config::load_path(p);
                    let path = match (saved.is_empty(), p) {
                        (true, QcProgram::Xtb) => default_xtb_executable(),
                        _ => saved,
                    };
                    (p, path)
                })
                .collect(),
            method: MethodConfig::default(),
            charge: 0,
            multiplicity: 1,
            energy_plot_open: false,
            summary_open: false,
            show_warnings: false,
        }
    }
}

static XTB_RUN_SEQUENCE: AtomicU64 = AtomicU64::new(0);

/// One optimizer iteration's energy, for the "how did this run behave" plot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnergyHistoryPoint {
    pub iteration: u32,
    pub energy_hartree: f64,
}

/// A successful `--opt` run: the whole trajectory, its final energy, and the
/// per-iteration energy history (from xTB's own stdout) for the energy plot.
pub struct XtbOptimizationOutput {
    pub trajectory_text: String,
    pub final_energy_hartree: Option<f64>,
    pub energy_history: Vec<EnergyHistoryPoint>,
    /// The program's own stdout, read here rather than left on disk because a
    /// successful run's scratch directory is discarded moments later. It is
    /// what the summary window reads its convergence table from.
    pub log: String,
}

/// A run that did not finish successfully. It still carries whatever energy
/// history xTB had printed before it stopped, precisely so a failed run can
/// still be inspected on the same plot -- how far did it get, and was it
/// still descending or already diverging?
pub struct XtbOptimizationFailure {
    pub message: String,
    pub energy_history: Vec<EnergyHistoryPoint>,
}

/// Background xTB optimization, plus everything needed to cancel it cleanly.
#[derive(Resource, Default)]
pub struct XtbOptimizationTask {
    task: Option<Task<Result<XtbOptimizationOutput, XtbOptimizationFailure>>>,
    cancel: Option<Arc<AtomicBool>>,
    child: Option<Arc<Mutex<Option<Child>>>>,
    run_dir: Option<PathBuf>,
    started_at: Option<Instant>,
    /// Set once the task finishes, success or failure, for the panel to show.
    pub last_message: Option<String>,
    pub last_is_error: bool,
    /// The finished run's stdout, its wall-clock duration and which program
    /// produced it -- everything the summary window needs after the scratch
    /// directory is gone.
    pub last_log: Option<String>,
    pub last_duration: Option<Duration>,
    pub last_program: Option<QcProgram>,
    /// The finished run's per-iteration energies, success or failure alike,
    /// kept until the next run starts so the plot button stays available.
    ///
    /// Written by this panel's own runs and by the general quantum-chemistry
    /// panel's, so an optimisation started from either place gets the same
    /// energy plot and the same summary rather than a second set built to look
    /// almost the same.
    pub last_energy_history: Vec<EnergyHistoryPoint>,
}

impl XtbOptimizationTask {
    pub fn is_running(&self) -> bool {
        self.task.is_some()
    }

    /// How long the current run has been going, for a live "is this stuck?"
    /// readout -- `None` once nothing is running.
    pub fn elapsed(&self) -> Option<Duration> {
        self.started_at.map(|t| t.elapsed())
    }

    /// Where the run is writing its scratch files, so the panel can read
    /// xTB's own live stdout for progress. `None` once nothing is running.
    pub fn run_dir(&self) -> Option<&Path> {
        self.run_dir.as_deref()
    }

    pub fn cancel_now(&self) {
        if let Some(cancel) = &self.cancel {
            cancel.store(true, Ordering::Relaxed);
        }
        if let Some(child) = &self.child {
            if let Ok(mut child) = child.lock() {
                if let Some(mut process) = child.take() {
                    let _ = process.kill();
                    let _ = process.wait();
                }
            }
        }
    }

    /// Start optimizing `atoms`/`pos` with xTB. `charge` and `uhf` (unpaired
    /// electrons, i.e. `multiplicity - 1`) are assumed already validated by
    /// `qchem_interfaces::valence::validate_electronic_state` -- this
    /// function does not re-check them.
    pub fn start(
        &mut self,
        program: QcProgram,
        binary: &Path,
        mol: &Molecule,
        charge: i32,
        uhf: i32,
        multiplicity: i32,
        method: &MethodConfig,
    ) {
        if self.is_running() {
            return;
        }
        let input_xyz = match write_xyz_string(&mol.atoms, &mol.pos) {
            Ok(text) => text,
            Err(error) => {
                self.last_message = Some(error);
                self.last_is_error = true;
                return;
            }
        };
        let explicit_molecule = (program == QcProgram::Dreiding).then(|| mol.clone());
        // Owned, because the task outlives the caller's borrow.
        let method = method.clone();
        // A new run invalidates the previous one's summary; leaving it would
        // show a table belonging to a different structure.
        self.last_program = Some(program);
        self.last_log = None;
        self.last_duration = None;
        let binary = binary.to_path_buf();
        let cancel = Arc::new(AtomicBool::new(false));
        let child_slot = Arc::new(Mutex::new(None));
        let run_dir = match create_xtb_run_dir(&xtb_scratch_dir()) {
            Ok(dir) => dir,
            Err(err) => {
                self.last_message = Some(err);
                self.last_is_error = true;
                return;
            }
        };

        let task_cancel = cancel.clone();
        let task_child = child_slot.clone();
        let task_dir = run_dir.clone();
        let task = AsyncComputeTaskPool::get().spawn(async move {
            let result = if let Some(mol) = explicit_molecule {
                super::dreiding_run::optimize_molecule(&task_dir, &mol)
            } else { run_optimize_cancellable(
                program,
                &binary,
                &task_dir,
                &input_xyz,
                charge,
                uhf,
                multiplicity,
                &method,
                &task_cancel,
                &task_child,
            ) };
            result.map_err(|message| XtbOptimizationFailure {
                energy_history: energy_history_for(program, &task_dir),
                message,
            })
        });

        self.task = Some(task);
        self.cancel = Some(cancel);
        self.child = Some(child_slot);
        self.run_dir = Some(run_dir);
        self.started_at = Some(Instant::now());
        self.last_message = None;
        self.last_energy_history.clear();
    }
}

fn program_geometry_convergence(program: QcProgram, log: &str) -> Option<bool> {
    match program {
        QcProgram::Xtb => parse_geometry_convergence(log),
        QcProgram::Behemoth => super::behemoth::parse_geometry_convergence(log),
        QcProgram::Dreiding => parse_dreiding_convergence(log),
        QcProgram::Psi4 | QcProgram::Psi4Py => {
            super::psi4_run::parse_geometry_convergence(log)
        }
        QcProgram::PySCF => super::pyscf_run::parse_geometry_convergence(log),
        QcProgram::Orca => super::orca_run::parse_geometry_convergence(log),
        _ => None,
    }
}

fn explicit_geometry_status_required(program: QcProgram) -> bool {
    matches!(
        program,
        QcProgram::Xtb
            | QcProgram::Behemoth
            | QcProgram::Dreiding
            | QcProgram::Psi4
            | QcProgram::Psi4Py
            | QcProgram::PySCF
            | QcProgram::Orca
    )
}

/// Poll the running task and, once it finishes, apply the result: load a
/// successful trajectory (auto-playing it, per the user's own choice) or
/// surface the failure message. The displayed structure is left untouched on
/// failure.
pub fn poll_xtb_optimization(
    mut xtb_task: ResMut<XtbOptimizationTask>,
    mut panel_state: ResMut<XtbPanelState>,
    mut traj: ResMut<TrajectoryState>,
    mut mol: ResMut<Molecule>,
    mut settings: ResMut<MolSettings>,
    mut freq_panel: ResMut<super::xtb_freq::XtbFreqPanelState>,
    mut freq_task: ResMut<super::xtb_freq::XtbFrequencyTask>,
    mut cam: Query<&mut crate::camera::OrbitCamera>,
    mut ev_changed: MessageWriter<MoleculeChanged>,
) {
    let Some(task) = xtb_task.task.as_mut() else {
        return;
    };
    let Some(result) = block_on(future::poll_once(task)) else {
        return;
    };
    xtb_task.task = None;
    xtb_task.cancel = None;
    xtb_task.child = None;
    // Read before `started_at` is cleared: this is the run's wall-clock time,
    // which the summary reports.
    xtb_task.last_duration = xtb_task.started_at.map(|t| t.elapsed());
    xtb_task.started_at = None;
    let run_dir = xtb_task.run_dir.take();

    match result {
        Ok(output) => {
            let convergence = xtb_task
                .last_program
                .and_then(|program| program_geometry_convergence(program, &output.log));
            let convergence_error = match convergence {
                Some(false) => Some(
                    "optimization did not converge; the trajectory is retained as an unconverged result",
                ),
                None if xtb_task
                    .last_program
                    .is_some_and(explicit_geometry_status_required) => Some(
                    "optimization ended without an explicit convergence status; the trajectory is retained as unconverged",
                ),
                _ => None,
            };
            match trajectory::parse_multi_xyz(&output.trajectory_text) {
                Ok(frames) if frames.is_empty() => {
                    xtb_task.last_message = Some(match &run_dir {
                        Some(dir) => format!(
                            "The optimization returned no trajectory frames; no success was reported (see {})",
                            dir.display()
                        ),
                        None => "The optimization returned no trajectory frames; no success was reported".into(),
                    });
                    xtb_task.last_is_error = true;
                }
                Ok(frames) => {
                    super::xtb_freq::invalidate_frequency_for_new_geometry(
                        &mut freq_panel,
                        &mut freq_task,
                        &mut traj,
                    );
                    if let Some(dir) = &run_dir {
                        discard_xtb_run_dir(dir);
                    }
                    let frame_count = frames.len();
                    let unconverged = convergence_error.is_some();
                    traj.frames = frames;
                    traj.current_frame = if unconverged {
                        frame_count.saturating_sub(1)
                    } else {
                        0
                    };
                    traj.accum = 0.0;
                    traj.last_applied = None;
                    traj.overlay_dirty = true;
                    let mut cam = cam.iter_mut().next();
                    trajectory::apply_current_frame(
                        &mut traj,
                        &mut mol,
                        &mut settings,
                        &mut ev_changed,
                        true,
                        cam.as_deref_mut(),
                    );
                    ev_changed.write(MoleculeChanged::parse_xyz(false));
                    // Auto-play once, per the user's own choice: switch to
                    // the Trajectory tool and press play for them. Forced to
                    // `Once` regardless of whatever mode was left over from a
                    // previous trajectory -- watching an optimization loop or
                    // ping-pong back and forth makes no physical sense.
                    traj.mode = trajectory::PlaybackMode::Once;
                    traj.direction = 1;
                    traj.playing = !unconverged;

                    let energy_text = output
                        .final_energy_hartree
                        .map(|e| format!(", final energy {e:.6} Eh"))
                        .unwrap_or_default();
                    // How many cycles it took and how long it ran, which is
                    // the first thing asked of a finished optimization.
                    let cycles = super::behemoth::parse_optimization_steps(&output.log).len();
                    let cycle_text = if cycles > 0 {
                        format!(
                            ", {cycles} iteration{}",
                            if cycles == 1 { "" } else { "s" }
                        )
                    } else {
                        String::new()
                    };
                    let time_text = xtb_task
                        .last_duration
                        .map(|d| format!(", {} wall clock", format_elapsed(d)))
                        .unwrap_or_default();
                    let program = xtb_task
                        .last_program
                        .map(|p| p.label())
                        .unwrap_or("The optimizer");
                    if let Some(error) = convergence_error {
                        xtb_task.last_message = Some(format!(
                            "{program} {error} ({frame_count} frames{cycle_text}{energy_text}{time_text}). \
                             Open the Trajectory tool to inspect the unconverged path."
                        ));
                        xtb_task.last_is_error = true;
                    } else {
                        xtb_task.last_message = Some(format!(
                            "{program} optimization succeeded ({frame_count} frames\
                             {cycle_text}{energy_text}{time_text}). \
                             Open the Trajectory tool to watch or replay it."
                        ));
                        xtb_task.last_is_error = false;
                    }
                }
                Err(err) => {
                    xtb_task.last_message = Some(match &run_dir {
                        Some(dir) => format!(
                            "The optimization trajectory could not be read: {err} (see {})",
                            dir.display()
                        ),
                        None => format!("The optimization trajectory could not be read: {err}"),
                    });
                    xtb_task.last_is_error = true;
                }
            }
            xtb_task.last_energy_history = output.energy_history;
            xtb_task.last_log = Some(output.log);
            // A finished optimisation opens its energy plot straight away.
            if xtb_task.last_energy_history.len() > 1 {
                panel_state.energy_plot_open = true;
            }
        }
        Err(failure) => {
            // A failed run's scratch directory is kept (not discarded) so
            // `xtb.stdout`/`xtb.stderr` remain inspectable -- matching
            // Tautomer's own rule (confirmed at its `ui.rs:2561` call site).
            //
            // The run may still have written a partial `xtbopt.log` before
            // it stopped. That is loaded into the trajectory player too --
            // paused, not auto-played, since it never converged -- so the
            // user can scrub to any attempted step and use it as a new
            // starting geometry for another try, exactly as they would with
            // a successful run's trajectory.
            // A failed or cancelled run still printed however much of the
            // convergence table it got through, and that is exactly what is
            // worth looking at, so the summary gets it too.
            if let Some(dir) = &run_dir {
                xtb_task.last_log = fs::read_to_string(dir.join("xtb.stdout")).ok();
            }
            let mut partial_note = String::new();
            if let Some(dir) = &run_dir {
                if let Ok(text) = fs::read_to_string(dir.join("xtbopt.log")) {
                    if let Ok(frames) = trajectory::parse_multi_xyz(&text) {
                        if !frames.is_empty() {
                            super::xtb_freq::invalidate_frequency_for_new_geometry(
                                &mut freq_panel,
                                &mut freq_task,
                                &mut traj,
                            );
                            let frame_count = frames.len();
                            traj.frames = frames;
                            traj.current_frame = frame_count - 1;
                            traj.mode = trajectory::PlaybackMode::Once;
                            traj.direction = 1;
                            traj.playing = false;
                            traj.accum = 0.0;
                            traj.last_applied = None;
                            traj.overlay_dirty = true;
                            let mut cam = cam.iter_mut().next();
                            trajectory::apply_current_frame(
                                &mut traj,
                                &mut mol,
                                &mut settings,
                                &mut ev_changed,
                                true,
                                cam.as_deref_mut(),
                            );
                            ev_changed.write(MoleculeChanged::parse_xyz(false));
                            partial_note = format!(
                                " A partial trajectory ({frame_count} step(s)) was loaded \
                                 into the Trajectory tool -- scrub to any step and use it \
                                 as a new starting geometry."
                            );
                        }
                    }
                }
            }
            xtb_task.last_message = Some(match &run_dir {
                Some(dir) => format!("{}{partial_note} (see {})", failure.message, dir.display()),
                None => format!("{}{partial_note}", failure.message),
            });
            xtb_task.last_is_error = true;
            xtb_task.last_energy_history = failure.energy_history;
        }
    }
}

/// Draws the geometry-optimization section: charge/multiplicity, the xTB
/// path, validation feedback, and the Optimize/Cancel controls. Called from
/// `ui.rs`, matching how `molecule_builder::builder_ui_contents` is a free
/// function the main panel invokes rather than a system of its own.
pub fn xtb_optimization_panel(
    ui: &mut egui::Ui,
    panel_state: &mut XtbPanelState,
    task: &mut XtbOptimizationTask,
    mol: &mut Molecule,
    // Whether a trajectory or mode animation is playing. While one is, the
    // molecule on screen is a frame of it, not the structure the user means
    // to optimize.
    animating: bool,
) {
    ui.scope(|ui| {
        crate::ui_style::modern(ui);
        crate::ui_style::heading(
            ui,
            "Optimize a structure",
            "Choose an energy model and relax the displayed geometry.",
        );
        optimization_panel_body(ui, panel_state, task, mol, animating);
    });
}

fn optimization_panel_body(
    ui: &mut egui::Ui,
    panel_state: &mut XtbPanelState,
    task: &mut XtbOptimizationTask,
    mol: &mut Molecule,
    // Whether a trajectory or mode animation is playing. While one is, the
    // molecule on screen is a frame of it, not the structure the user means
    // to optimize.
    animating: bool,
) {
    let running = task.is_running();

    ui.horizontal_wrapped(|ui| {
        ui.label("Charge");
        if ui
            .add_enabled(
                !running,
                egui::DragValue::new(&mut panel_state.charge).range(-10..=10),
            )
            .changed()
        {
            panel_state.show_warnings = false;
        }
        ui.label("Multiplicity");
        if ui
            .add_enabled(
                !running,
                egui::DragValue::new(&mut panel_state.multiplicity).range(1..=10),
            )
            .changed()
        {
            panel_state.show_warnings = false;
        }
        if ui
            .add_enabled(!running, egui::Button::new("Reset to defaults"))
            .clicked_once()
        {
            panel_state.charge = 0;
            panel_state.multiplicity = 1;
            panel_state.show_warnings = false;
        }
    });

    ui.horizontal_wrapped(|ui| {
        ui.label("Program");
        let before = panel_state.program;
        egui::ComboBox::from_id_salt("opt_program")
            .selected_text(panel_state.program.label())
            .show_ui(ui, |ui| {
                for program in QcProgram::ALL.into_iter().filter(|p| !matches!(p, QcProgram::StdaXtb | QcProgram::Mrcc)) {
                    ui.selectable_value(&mut panel_state.program, program, program.label());
                }
            });
        // Each program reads its own catalogue and they do not translate
        // between each other -- ORCA's `M062X` is an input error to Behemoth
        // and Behemoth's `m06-2x` is one to ORCA. Carrying a name across would
        // leave the panel showing a level of theory the new program cannot run,
        // so switching resets it to that program's own default.
        if panel_state.program != before {
            super::method::adopt_program_defaults(&mut panel_state.method, panel_state.program);
        }
    });

    // A backend reached through Python is blocked before it starts if the
    // configured Python environment cannot find the module.
    let python_ready = python_environment_row(ui, panel_state.program, running);
    // A built-in backend has no executable, so offering a path field would be a dead end.
    if panel_state.program.runs_in_process() {
        ui.label(
            egui::RichText::new(
                "Built into Beavyr -- no program to install, and it answers in milliseconds. \
                 A generic force field, so use it to clean up a structure or to check that a \
                 geometry is a minimum, not in place of a quantum-chemical result.",
            )
            .small()
            .weak(),
        );
    } else {
        ui.horizontal_wrapped(|ui| {
            let program = panel_state.program;
            ui.label(format!("{} path", program.label()));
            let response = ui.add_enabled(
                !running,
                egui::TextEdit::singleline(panel_state.path_mut())
                    .desired_width(220.0)
                    .hint_text(program.binary_hint()),
            );
            if response.lost_focus() {
                config::save_path(program, panel_state.path());
            }
            if ui
                .add_enabled(!running, egui::Button::new("Browse…"))
                .clicked_once()
            {
                let mut dlg = rfd::FileDialog::new();
                if let Some(dir) = std::path::Path::new(panel_state.path())
                    .parent()
                    .filter(|p| p.is_dir())
                {
                    dlg = dlg.set_directory(dir);
                }
                if let Some(path) = dlg.pick_file() {
                    *panel_state.path_mut() = path.display().to_string();
                    config::save_path(program, panel_state.path());
                }
            }
        });
    }

    // The level of theory, in the same block the frequency panel uses.
    // Returns whether anything about it forbids running -- a heavy element
    // with no ECP behind it, TASI on an element it has no parameters for, a
    // correlated method on an open shell -- which gates the button below.
    let method_blocked = {
        let program = panel_state.program;
        let atoms = mol.atoms.clone();
        method_config_ui(
            ui,
            program,
            &mut panel_state.method,
            panel_state.multiplicity,
            &atoms,
            running,
            "opt",
        )
    };

    // A playing frame is a distorted geometry, so its bond lengths -- and
    // every valence conclusion drawn from them -- are about that frame, not
    // about the molecule. Checking it would produce warnings that change from
    // frame to frame and mean nothing.
    let validation = validate_electronic_state(mol, panel_state.charge, panel_state.multiplicity);
    let (uhf, warnings) = match &validation {
        Ok((uhf, warnings)) => (Some(*uhf), warnings.as_slice()),
        Err(_) => (None, &[][..]),
    };

    if animating {
        ui.weak("Playback is running \u{2014} stop it to optimize this structure.");
    } else if let Err(err) = &validation {
        // A hard error explains why Optimize is disabled, so it is shown
        // immediately rather than waiting for an attempt that the disabled
        // button cannot register anyway.
        ui.colored_label(egui::Color32::from_rgb(220, 80, 80), err.to_string());
    } else if panel_state.show_warnings {
        if !warnings.is_empty() {
            ui.colored_label(
                egui::Color32::from_rgb(210, 160, 40),
                super::valence::BONDING_WARNING,
            );
        }
    }

    ui.horizontal_wrapped(|ui| {
        let can_optimize = !running
            && !mol.atoms.is_empty()
            && uhf.is_some()
            && !animating
            && !method_blocked
            && python_ready;
        if ui
            .add_enabled(can_optimize, egui::Button::new("Optimize"))
            .on_disabled_hover_text(if animating {
                "Stop the animation first: the structure on screen is a frame of it."
            } else if method_blocked {
                "This method cannot run on this structure -- see the note above."
            } else if !python_ready {
                "This backend needs a Python that can import it -- see the note above."
            } else {
                "Nothing to optimize with the current structure and electronic state."
            })
            .clicked_once()
        {
            panel_state.show_warnings = true;
            let program = panel_state.program;
            let entered = panel_state.path().to_string();
            match (uhf, resolve_program_executable(program, &entered)) {
                (Some(uhf), Ok(binary)) => {
                    if let Err(error) = crate::calculation_geometry::prepare_display(ui.ctx(), mol) {
                        task.last_message = Some(error);
                        task.last_is_error = true;
                        return;
                    }
                    config::save_path(program, &entered);
                    task.start(
                        program,
                        &binary,
                        mol,
                        panel_state.charge,
                        uhf,
                        panel_state.multiplicity,
                        &panel_state.method,
                    );
                }
                (_, Err(err)) => {
                    task.last_message = Some(err);
                    task.last_is_error = true;
                }
                _ => {}
            }
        }
        if running && ui.button("Cancel").clicked_once() {
            task.cancel_now();
        }
    });

    if running {
        ui.horizontal_wrapped(|ui| {
            let elapsed = task.elapsed().unwrap_or_default();
            ui.weak(format!("Running… {}", format_elapsed(elapsed)));
            let log = task
                .run_dir()
                .and_then(|dir| std::fs::read_to_string(dir.join("xtb.stdout")).ok());
            // Each program reports its progress in its own format, so each is
            // read in its own way. Behemoth's is the convergence table it is
            // part way through printing, which carries more than xTB's running
            // line does: the energy change and both gradient measures.
            let line = match (panel_state.program, log.as_deref()) {
                (QcProgram::Behemoth, Some(log)) => {
                    super::behemoth::parse_optimization_steps(log).last().map(|step| {
                        format!(
                            "\u{2014} iteration {}, energy {:.6} Eh, dE {:+.4} kJ/mol,                              gradient {:.2e} max / {:.2e} rms Eh/bohr",
                            step.step,
                            step.energy_hartree,
                            step.de_kj_mol,
                            step.max_grad,
                            step.rms_grad
                        )
                    })
                }
                (QcProgram::Xtb, Some(log)) => parse_xtb_progress(log).map(|progress| {
                    let energy = progress
                        .energy_hartree
                        .map(|e| format!(", energy {e:.6} Eh"))
                        .unwrap_or_default();
                    let gnorm = progress
                        .gradient_norm
                        .map(|g| format!(", gradient norm {g:.5} Eh/\u{03b1}"))
                        .unwrap_or_default();
                    format!("\u{2014} iteration {}{energy}{gnorm}", progress.iteration)
                }),
                _ => None,
            };
            match line {
                Some(line) => ui.weak(line),
                None => ui.weak("\u{2014} starting…"),
            };
        });
    }

    if let Some(message) = &task.last_message {
        let color = if task.last_is_error {
            egui::Color32::from_rgb(220, 80, 80)
        } else {
            egui::Color32::from_rgb(80, 180, 100)
        };
        ui.colored_label(color, message);
    }

    // The convergence table is Behemoth's: it prints one, and xTB does not,
    // so the button only appears for a run that has one to show.
    let summary = task
        .last_log
        .as_deref()
        .filter(|_| task.last_program == Some(QcProgram::Behemoth))
        .map(|log| OptimizationReport::from_log(log, task.last_duration));

    ui.horizontal_wrapped(|ui| {
        if !task.last_energy_history.is_empty() {
            let label = if panel_state.energy_plot_open {
                "Hide Energy Plot"
            } else {
                "Show Energy Plot"
            };
            if ui.button(label).clicked_once() {
                panel_state.energy_plot_open = !panel_state.energy_plot_open;
            }
        }
        if summary.as_ref().is_some_and(|r| r.has_content()) {
            let label = if panel_state.summary_open {
                "Hide Optimization Summary"
            } else {
                "Show Optimization Summary"
            };
            if ui.button(label).clicked_once() {
                panel_state.summary_open = !panel_state.summary_open;
            }
        }
    });

    let ctx = ui.ctx().clone();
    energy_history_window(
        &ctx,
        &mut panel_state.energy_plot_open,
        task.last_program,
        &task.last_energy_history,
        task.last_is_error,
    );
    if let Some(report) = &summary {
        optimization_summary_window(&ctx, &mut panel_state.summary_open, report);
    }
}

/// Hartree to kcal/mol, the same CODATA 2018-derived value as
/// `normalmode::thermofuncs::AU_TO_KCAL`, which is private to that module.
const HARTREE_TO_KCAL: f64 = 627.509_474_062_897_4;

/// Everything the summary window shows, read out of one program log.
///
/// Gathered into a struct so the window is only drawing and the reading is
/// testable: what converged, how many cycles it took, how long it ran, and the
/// cycle-by-cycle energy, energy change and gradient behind that.
pub struct OptimizationReport {
    pub summary: super::behemoth::OptimizationSummary,
    pub steps: Vec<super::behemoth::OptimizationStep>,
    pub thresholds: Option<super::behemoth::ConvergenceThresholds>,
    pub duration: Option<Duration>,
}

impl OptimizationReport {
    pub fn from_log(log: &str, duration: Option<Duration>) -> Self {
        OptimizationReport {
            summary: super::behemoth::parse_summary(log),
            steps: super::behemoth::parse_optimization_steps(log),
            thresholds: super::behemoth::parse_convergence_thresholds(log),
            duration,
        }
    }

    /// Whether there is anything to show. A log with no cycles and no final
    /// energy -- a run that died before it started optimizing -- would open an
    /// empty window, so the button is not offered for one.
    pub fn has_content(&self) -> bool {
        !self.steps.is_empty() || self.summary.final_energy_hartree.is_some()
    }

    /// How many cycles it took, preferring the count in the table over the
    /// summary's own figure: a cancelled run has rows but no summary.
    pub fn cycles(&self) -> Option<usize> {
        if !self.steps.is_empty() {
            return Some(self.steps.len());
        }
        self.summary.cycles
    }
}

/// The optimization summary: what it converged to, how long it took, and the
/// cycle-by-cycle convergence table Behemoth prints -- energy, energy change
/// and both gradient measures -- with each of the final cycle's five criteria
/// marked against the threshold it had to meet.
pub(crate) fn optimization_summary_window(
    ctx: &egui::Context,
    open: &mut bool,
    report: &OptimizationReport,
) {
    if !*open {
        return;
    }
    egui::Window::new("Optimization Summary")
        .frame(crate::ui_style::window_frame(ctx))
        .open(open)
        .resizable(true)
        .default_size([620.0, 420.0])
        .show(ctx, |ui| {
            crate::ui_style::modern(ui);
            let summary = &report.summary;
            ui.horizontal_wrapped(|ui| {
                if summary.converged {
                    ui.colored_label(egui::Color32::from_rgb(80, 180, 100), "\u{2714} Converged");
                } else {
                    ui.colored_label(
                        egui::Color32::from_rgb(210, 160, 40),
                        "\u{26a0} Did not converge",
                    );
                }
                if let Some(cycles) = report.cycles() {
                    ui.label(format!(
                        "in {cycles} iteration{}",
                        if cycles == 1 { "" } else { "s" }
                    ));
                }
                if let Some(duration) = report.duration {
                    ui.label(format!("\u{2014} {} wall clock", format_elapsed(duration)));
                }
            });

            ui.add_space(4.0);
            egui::Grid::new("opt_summary_totals")
                .num_columns(2)
                .spacing([16.0, 2.0])
                .show(ui, |ui| {
                    if let Some(energy) = summary.final_energy_hartree {
                        ui.label("Final energy");
                        ui.monospace(format!("{energy:.10} Eh"));
                        ui.end_row();
                    }
                    if let Some(rms) = summary.rms_gradient {
                        ui.label("Final RMS gradient");
                        ui.monospace(format!("{rms:.3e} Eh/bohr"));
                        ui.end_row();
                    }
                    // The total energy released over the whole optimization is
                    // the number that says whether the starting geometry was
                    // anywhere near the minimum.
                    if let (Some(first), Some(last)) = (report.steps.first(), report.steps.last()) {
                        let drop = (last.energy_hartree - first.energy_hartree) * HARTREE_TO_KCAL;
                        ui.label("Energy change over the run");
                        ui.monospace(format!("{drop:+.3} kcal/mol"));
                        ui.end_row();
                    }
                });

            if report.steps.is_empty() {
                ui.add_space(6.0);
                ui.weak("The run printed no convergence table.");
                return;
            }

            ui.add_space(8.0);
            ui.label(egui::RichText::new("Convergence per iteration").strong());
            if let Some(t) = &report.thresholds {
                ui.weak(format!(
                    "thresholds: dE {:.2e} kJ/mol, step {:.2e}/{:.2e} bohr,                      gradient {:.2e}/{:.2e} Eh/bohr (max/rms)",
                    t.de_kj_mol, t.max_step, t.rms_step, t.max_grad, t.rms_grad
                ));
            }
            ui.add_space(4.0);

            // Fixed-width rows rather than a Grid: the columns are numeric and
            // want to line up on their digits, and a Grid would wrap them.
            egui::ScrollArea::both().max_height(240.0).show(ui, |ui| {
                let header = format!(
                    "{:>4}  {:>16}  {:>12}  {:>10}  {:>10}  {:>10}  {:>10}",
                    "iter", "E [Eh]", "dE [kJ/mol]", "max step", "rms step", "max |g|", "rms |g|"
                );
                ui.monospace(header);
                for step in &report.steps {
                    ui.monospace(format!(
                        "{:>4}  {:>16.8}  {:>12.6}  {:>10.2e}  {:>10.2e}  {:>10.2e}  {:>10.2e}",
                        step.step,
                        step.energy_hartree,
                        step.de_kj_mol,
                        step.max_step,
                        step.rms_step,
                        step.max_grad,
                        step.rms_grad
                    ));
                }
            });

            // Which criteria the last cycle actually satisfied. A run that
            // stopped short shows exactly which one was still outstanding,
            // which the single "did not converge" line cannot.
            if let (Some(t), Some(last)) = (&report.thresholds, report.steps.last()) {
                ui.add_space(8.0);
                ui.label(egui::RichText::new("Final iteration against each criterion").strong());
                ui.horizontal_wrapped(|ui| {
                    for (name, met) in
                        super::behemoth::STEP_COLUMNS.iter().zip(t.met_by(last))
                    {
                        let (mark, color) = if met {
                            ("\u{2714}", egui::Color32::from_rgb(80, 180, 100))
                        } else {
                            ("\u{2718}", egui::Color32::from_rgb(210, 120, 90))
                        };
                        ui.colored_label(color, format!("{mark} {name}"));
                    }
                });
            }
        });
}

/// A simple line plot of energy vs. iteration, in its own window -- similar
/// in spirit to Molden's own optimization-energy plot. Hand-drawn on
/// `egui::Painter` rather than pulling in a plotting crate: a straight
/// polyline through a handful of points does not need one.
pub(crate) fn energy_history_window(
    ctx: &egui::Context,
    open: &mut bool,
    program: Option<QcProgram>,
    history: &[EnergyHistoryPoint],
    run_failed: bool,
) {
    if !*open || history.is_empty() {
        return;
    }
    let title = program.map_or_else(
        || "Optimization energy".to_string(),
        |p| format!("{} · Energy history", p.label()),
    );
    egui::Window::new(title)
        .id(egui::Id::new("optimization_energy_history"))
        .frame(crate::ui_style::window_frame(ctx))
        .open(open)
        .resizable(true)
        .default_size([420.0, 300.0])
        .show(ctx, |ui| {
            crate::ui_style::modern(ui);
            let status = if run_failed {
                "The run stopped before convergence. The plot shows the steps completed."
            } else {
                "Energy at each optimizer iteration."
            };
            ui.weak(status);

            let min_e = history
                .iter()
                .map(|p| p.energy_hartree)
                .fold(f64::INFINITY, f64::min);
            let max_e = history
                .iter()
                .map(|p| p.energy_hartree)
                .fold(f64::NEG_INFINITY, f64::max);
            let min_it = history.iter().map(|p| p.iteration).min().unwrap_or(0);
            let max_it = history.iter().map(|p| p.iteration).max().unwrap_or(1);
            let e_span = (max_e - min_e).max(1.0e-9);
            let it_span = (max_it - min_it).max(1) as f64;

            const AXIS_LABEL_SIZE: f32 = 13.0;
            const AXIS_TITLE_SIZE: f32 = 16.0;
            const TICK_COUNT: u32 = 5;

            // Both dimensions must track the window's own size, not just
            // width -- a fixed height here is exactly why the window could be
            // resized horizontally but not vertically: the plot itself never
            // grew to fill the extra space.
            let desired_size = egui::vec2(
                ui.available_width().max(200.0),
                ui.available_height().max(120.0),
            );
            let (rect, response) = ui.allocate_exact_size(desired_size, egui::Sense::click());
            let painter = ui.painter_at(rect);
            let plot_color = ui.visuals().text_color();
            let grid_color = plot_color.gamma_multiply(0.25);
            let line_color = if run_failed {
                egui::Color32::from_rgb(220, 100, 60)
            } else {
                egui::Color32::from_rgb(90, 160, 220)
            };

            // Reserve room for the actual tick labels. A large negative energy
            // needs more digits than a small one, even at the same precision.
            let tick_width = [min_e, max_e].into_iter().map(|energy| {
                painter.layout_no_wrap(format!("{energy:.6}"),
                    egui::FontId::monospace(AXIS_LABEL_SIZE), plot_color).size().x
            }).fold(0., f32::max);
            let plot_rect = egui::Rect::from_min_max(
                rect.min + egui::vec2(tick_width + 36.0, 10.0),
                rect.max - egui::vec2(20.0, 46.0),
            );

            let to_screen = |iteration: u32, energy: f64| -> egui::Pos2 {
                let x = plot_rect.left()
                    + ((iteration - min_it) as f64 / it_span) as f32 * plot_rect.width();
                // Screen y grows downward, so the highest energy is at the top.
                let y = plot_rect.bottom()
                    - ((energy - min_e) / e_span) as f32 * plot_rect.height();
                egui::pos2(x, y)
            };

            // Gridlines with value labels, evenly spaced across each axis --
            // this is what turns a bare outline into a readable set of axes.
            for step in 0..=TICK_COUNT {
                let t = step as f64 / TICK_COUNT as f64;

                let energy = max_e - t * e_span; // top of the axis is the highest energy
                let y = plot_rect.top() + t as f32 * plot_rect.height();
                painter.line_segment(
                    [egui::pos2(plot_rect.left(), y), egui::pos2(plot_rect.right(), y)],
                    egui::Stroke::new(1.0, grid_color),
                );
                painter.text(
                    egui::pos2(plot_rect.left() - 6.0, y),
                    egui::Align2::RIGHT_CENTER,
                    format!("{energy:.6}"),
                    egui::FontId::monospace(AXIS_LABEL_SIZE),
                    plot_color,
                );
            }
            // Short searches may have fewer iterations than tick marks.
            let tick_count = TICK_COUNT.min(max_it - min_it);
            for step in 0..=tick_count {
                let iteration = min_it + (step as f64 * it_span / tick_count.max(1) as f64).round() as u32;
                let x = to_screen(iteration, min_e).x;
                painter.line_segment(
                    [egui::pos2(x, plot_rect.top()), egui::pos2(x, plot_rect.bottom())],
                    egui::Stroke::new(1.0, grid_color),
                );
                painter.text(
                    egui::pos2(x, plot_rect.bottom() + 6.0),
                    egui::Align2::CENTER_TOP,
                    iteration.to_string(),
                    egui::FontId::monospace(AXIS_LABEL_SIZE),
                    plot_color,
                );
            }

            painter.rect_stroke(
                plot_rect,
                0.0,
                egui::Stroke::new(1.5, plot_color.gamma_multiply(0.6)),
                egui::StrokeKind::Outside,
            );

            let points: Vec<egui::Pos2> = history
                .iter()
                .map(|p| to_screen(p.iteration, p.energy_hartree))
                .collect();
            if points.len() >= 2 {
                painter.add(egui::Shape::line(points.clone(), egui::Stroke::new(2.0, line_color)));
            }
            for &p in &points {
                painter.circle_filled(p, 2.5, line_color);
            }

            // Highlight and label whichever point the cursor is nearest to,
            // as long as it is actually close -- so hovering empty space
            // inside the plot shows nothing.
            if let Some(hover_pos) = response.hover_pos() {
                if let Some((idx, dist)) = points
                    .iter()
                    .enumerate()
                    .map(|(i, p)| (i, p.distance(hover_pos)))
                    .min_by(|a, b| a.1.total_cmp(&b.1))
                {
                    const HOVER_RADIUS: f32 = 14.0;
                    if dist <= HOVER_RADIUS {
                        let point = history[idx];
                        if response.clicked_once() {
                            crate::trajectory_analysis::energy_point_clicked(ctx, history.iter().map(|p|p.energy_hartree).collect(), idx);
                        }
                        let highlight_color = ui.visuals().strong_text_color();
                        painter.circle_stroke(
                            points[idx],
                            5.0,
                            egui::Stroke::new(2.0, highlight_color),
                        );

                        // Drawn directly at the cursor rather than via
                        // `on_hover_text_at_pointer`: egui's built-in tooltip
                        // only appears once the pointer has been *still* for
                        // its configured delay, which never fires while
                        // sweeping across the curve to compare points -- the
                        // exact way this is meant to be used.
                        let label = format!(
                            "iteration {}\nenergy {:.8} Eh",
                            point.iteration, point.energy_hartree
                        );
                        let galley = painter.layout_no_wrap(
                            label,
                            egui::FontId::proportional(AXIS_LABEL_SIZE),
                            highlight_color,
                        );
                        let padding = egui::vec2(6.0, 4.0);
                        let box_size = galley.size() + padding * 2.0;
                        let mut box_pos = points[idx] + egui::vec2(12.0, -box_size.y - 12.0);
                        // Keep the label inside the window even near an edge.
                        box_pos.x = box_pos.x.clamp(rect.left(), rect.right() - box_size.x);
                        box_pos.y = box_pos.y.clamp(rect.top(), rect.bottom() - box_size.y);
                        let box_rect = egui::Rect::from_min_size(box_pos, box_size);

                        painter.rect_filled(box_rect, 4.0, ui.visuals().extreme_bg_color);
                        painter.rect_stroke(
                            box_rect,
                            4.0,
                            egui::Stroke::new(1.0, plot_color.gamma_multiply(0.5)),
                            egui::StrokeKind::Outside,
                        );
                        painter.galley(box_rect.min + padding, galley, highlight_color);
                    }
                }
            }

            // Axis titles: "Iteration" along the bottom, "Energy (Eh)"
            // rotated upright along the left edge.
            painter.text(
                egui::pos2(plot_rect.center().x, rect.bottom() - 4.0),
                egui::Align2::CENTER_BOTTOM,
                "Iteration",
                egui::FontId::proportional(AXIS_TITLE_SIZE),
                plot_color,
            );
            let y_title_galley = painter.layout_no_wrap(
                "Energy (Eh)".to_string(),
                egui::FontId::proportional(AXIS_TITLE_SIZE),
                plot_color,
            );
            let y_title_pos = egui::pos2(
                rect.left() + 2.0,
                plot_rect.center().y + y_title_galley.size().x / 2.0,
            );
            painter.add(egui::epaint::TextShape {
                angle: -std::f32::consts::FRAC_PI_2,
                ..egui::epaint::TextShape::new(y_title_pos, y_title_galley, plot_color)
            });
        });
}

/// `mm:ss`, or `h:mm:ss` past an hour -- plain enough to read at a glance
/// while deciding whether a long run is still alive.
pub fn format_elapsed(elapsed: Duration) -> String {
    let total_secs = elapsed.as_secs();
    let (hours, rem) = (total_secs / 3600, total_secs % 3600);
    let (minutes, seconds) = (rem / 60, rem % 60);
    if hours > 0 {
        format!("{hours}:{minutes:02}:{seconds:02}")
    } else {
        format!("{minutes:02}:{seconds:02}")
    }
}

/// Draws the Python environment line for a backend that needs one, and returns
/// whether a run may start.
///
/// Returns `true` unchanged for every backend that is not reached through
/// Python, so a caller can gate its Run button on this without asking which
/// kind of backend it has.
///
/// The message always names the interpreter that was searched. Without that,
/// a wrong-environment mistake -- the common one, activating in a terminal and
/// launching from an icon -- looks exactly like a broken installation.
pub fn python_environment_row(
    ui: &mut egui::Ui,
    program: QcProgram,
    running: bool,
) -> bool {
    let Some(module) = program.python_module() else {
        return true;
    };
    super::python_env::environment_row(ui, module, running)
}

/// The structure as an XYZ file, for a program to read.
///
/// Dummies are left out, and the count in the header counts what is written.
/// A dummy is a position the user put there to build against, not an atom;
/// every program this feeds would stop on the unknown element, after the
/// queue rather than before it.
pub fn write_xyz_string(atoms: &[String], pos: &[Vec3]) -> Result<String, String> {
    let (atoms, pos) = crate::molecule::without_dummies(atoms, pos)?;
    let mut out = format!("{}\n\n", atoms.len());
    for (symbol, p) in atoms.iter().zip(&pos) {
        out.push_str(&format!(
            "{symbol:<3} {:>15.8} {:>15.8} {:>15.8}\n",
            p.x, p.y, p.z
        ));
    }
    Ok(out)
}

/// Write calculation input directly from an `f64` Angstrom coordinate slice.
///
/// This is the QC boundary for callers that already own scientific coordinates:
/// they must not be rounded through Bevy's `Vec3/f32` representation first.
/// Dummy removal and geometry validation match `calculation_geometry::real_coordinates`.
pub fn write_xyz_string_f64(
    atoms: &[String],
    positions_angstrom: &[f64],
) -> Result<String, String> {
    let (atoms, positions) =
        crate::calculation_geometry::real_coordinates(atoms, positions_angstrom)?;
    let mut out = format!("{}\n\n", atoms.len());
    for (symbol, xyz) in atoms.iter().zip(positions.chunks_exact(3)) {
        out.push_str(&format!(
            "{symbol:<3} {:>15.12} {:>15.12} {:>15.12}\n",
            xyz[0], xyz[1], xyz[2]
        ));
    }
    Ok(out)
}

pub fn default_xtb_executable() -> String {
    std::env::var("BEAVYR_XTB_PATH").unwrap_or_else(|_| "xtb".to_string())
}

/// Turns whatever the user typed into an executable to run: an absolute or
/// relative path is checked directly, a bare name is looked up on `PATH`.
///
/// The program is named in every message, because with more than one backend
/// "executable was not found" on its own does not say which one to fix.
pub fn resolve_program_executable(
    program: QcProgram,
    configured: &str,
) -> Result<PathBuf, String> {
    // A backend with no executable has nothing to resolve: DREIDING because it is built in,
    // PySCF because it is reached through `python3` rather than through a program of its own.
    // The empty path returned here is what the run functions check for.
    if !program.needs_binary_path() {
        return Ok(PathBuf::new());
    }
    let configured = configured.trim();
    if configured.is_empty() {
        return Err(format!(
            "Set the {} executable path first.",
            program.label()
        ));
    }
    let candidate = PathBuf::from(configured);
    if candidate.components().count() > 1 || candidate.is_absolute() {
        return candidate.is_file().then_some(candidate).ok_or_else(|| {
            format!(
                "{} executable was not found: {configured}",
                program.label()
            )
        });
    }
    let path = std::env::var_os("PATH")
        .ok_or_else(|| format!("Could not find {configured:?} because PATH is not available"))?;
    std::env::split_paths(&path)
        .map(|dir| dir.join(configured))
        .find(|path| path.is_file())
        .ok_or_else(|| format!("Could not find {configured:?} on PATH"))
}

/// Directory that holds every backend's working directories.
///
/// Named for Beavyr rather than for xTB: seven programs run through here now,
/// and a path reading `beavyr_xtb` under a failed ORCA job says the wrong
/// thing to whoever goes looking in it. Deliberately not derived from
/// `CARGO_MANIFEST_DIR` (a compile-time, machine-specific path) --
/// `std::env::temp_dir()` works for any installed build, on any machine.
pub fn xtb_scratch_dir() -> PathBuf {
    std::env::temp_dir().join("beavyr_runs")
}

/// Deletes a finished run directory. Failures are ignored: leaving scratch
/// files behind is untidy but never a reason to fail the user's operation.
pub fn discard_xtb_run_dir(dir: &Path) {
    let _ = fs::remove_dir_all(dir);
}

pub fn create_xtb_run_dir(base_dir: &Path) -> Result<PathBuf, String> {
    fs::create_dir_all(base_dir)
        .map_err(|e| format!("Failed to create the scratch directory: {e}"))?;
    for _ in 0..128 {
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|duration| duration.as_millis())
            .unwrap_or_default();
        let serial = XTB_RUN_SEQUENCE.fetch_add(1, Ordering::Relaxed);
        let dir = base_dir.join(format!("run_{stamp}_{}_{}", std::process::id(), serial));
        match fs::create_dir(&dir) {
            Ok(()) => return Ok(dir),
            Err(err) if err.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(err) => return Err(format!("Failed to create xTB run directory: {err}")),
        }
    }
    Err("Could not allocate a unique run directory".to_string())
}

/// A snapshot of where an in-progress `--opt` run currently stands, read
/// from xTB's own live stdout -- so a long run reads as "working, iteration 12"
/// rather than an unexplained silence the user has to just trust.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct XtbProgress {
    pub iteration: u32,
    pub energy_hartree: Option<f64>,
    pub gradient_norm: Option<f64>,
}

/// Parses xTB's optimizer log format, e.g.:
/// ```text
/// .............................. CYCLE   12 ..............................
/// ...
///  * total energy  :    -9.0838683 Eh     change       -0.123E-05 Eh
///    gradient norm :     0.0088123 Eh/α   predicted     ...
/// ```
/// Returns the *latest* iteration reached and, if xTB has printed them yet
/// for it, its energy and gradient norm. `None` if no iteration marker has
/// appeared at all (xTB is still in its initial single-point setup).
fn parse_xtb_progress(stdout_text: &str) -> Option<XtbProgress> {
    let mut iteration = None;
    let mut energy_hartree = None;
    let mut gradient_norm = None;

    for line in stdout_text.lines() {
        let trimmed = line.trim();
        // The marker sits inside a row of dots (".... CYCLE   12 ...."),
        // never at the start of the line, so the digits have to be pulled
        // out of the middle rather than stripped as a prefix.
        if let Some(pos) = trimmed.find("CYCLE") {
            let digits: String = trimmed[pos + "CYCLE".len()..]
                .chars()
                .skip_while(|c| c.is_whitespace())
                .take_while(|c| c.is_ascii_digit())
                .collect();
            if let Ok(n) = digits.parse::<u32>() {
                // A new cycle starting invalidates the previous cycle's
                // energy/gradient readout until this one prints its own.
                iteration = Some(n);
                energy_hartree = None;
                gradient_norm = None;
            }
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("* total energy") {
            energy_hartree = rest
                .trim_start_matches([':', ' '])
                .split_whitespace()
                .next()
                .and_then(|tok| tok.parse::<f64>().ok());
        } else if let Some(rest) = trimmed.strip_prefix("gradient norm") {
            gradient_norm = rest
                .trim_start_matches([':', ' '])
                .split_whitespace()
                .next()
                .and_then(|tok| tok.parse::<f64>().ok());
        }
    }

    iteration.map(|iteration| XtbProgress {
        iteration,
        energy_hartree,
        gradient_norm,
    })
}

/// Every iteration's energy from a full xTB `--opt` stdout capture, in
/// order -- unlike `parse_xtb_progress`, which only reports the latest one.
/// This is what feeds the energy-vs-iteration plot, and it is read the same
/// way for a converged run and one that stopped partway: whatever iterations
/// printed their energy line before the run ended are included.
fn parse_full_energy_history(stdout_text: &str) -> Vec<EnergyHistoryPoint> {
    let mut history = Vec::new();
    let mut current_iteration = None;

    for line in stdout_text.lines() {
        let trimmed = line.trim();
        if let Some(pos) = trimmed.find("CYCLE") {
            let digits: String = trimmed[pos + "CYCLE".len()..]
                .chars()
                .skip_while(|c| c.is_whitespace())
                .take_while(|c| c.is_ascii_digit())
                .collect();
            current_iteration = digits.parse::<u32>().ok();
            continue;
        }
        let Some(iteration) = current_iteration else {
            continue;
        };
        if let Some(rest) = trimmed.strip_prefix("* total energy") {
            if let Some(energy_hartree) = rest
                .trim_start_matches([':', ' '])
                .split_whitespace()
                .next()
                .and_then(|tok| tok.parse::<f64>().ok())
            {
                history.push(EnergyHistoryPoint {
                    iteration,
                    energy_hartree,
                });
                // Each iteration prints its energy line once; move on so a
                // later, unrelated line starting the same way (there is
                // none in practice, but this keeps the function robust to
                // xTB printing the total energy more than once per
                // iteration) cannot record a duplicate point.
                current_iteration = None;
            }
        }
    }

    history
}

/// Best-effort read of a run directory's xTB stdout, for the energy history.
/// Never errors: a missing or unreadable file just means no history to show.
/// The per-iteration energies to plot, from wherever the chosen program puts
/// them: xTB prints them to its log, Behemoth writes them into the
/// trajectory's comment lines.
///
/// Read separately from the trajectory so a run that failed or was cancelled
/// still plots how far it got.
fn energy_history_for(program: QcProgram, workdir: &Path) -> Vec<EnergyHistoryPoint> {
    match program {
        QcProgram::Mrcc => Vec::new(),
        QcProgram::StdaXtb => Vec::new(),
        QcProgram::Xtb => read_energy_history(workdir),
        QcProgram::So3lr => {
            let text = fs::read_to_string(workdir.join(super::so3lr_run::TRAJECTORY))
                .unwrap_or_default();
            history_from_beavyr_trajectory(&text)
        }
        // DREIDING writes its trajectory in Behemoth's format precisely so that this, the
        // trajectory player and the summary window all work without a second code path.
        QcProgram::Behemoth | QcProgram::Dreiding => {
            let text = fs::read_to_string(workdir.join(super::behemoth::TRAJECTORY_FILE))
                .unwrap_or_default();
            super::behemoth::parse_trajectory_energies(&text)
                .into_iter()
                .enumerate()
                .map(|(i, energy)| EnergyHistoryPoint {
                    iteration: i as u32 + 1,
                    energy_hartree: energy,
                })
                .collect()
        }
        // ORCA writes its own comment format, so it is translated here as well
        // as after a successful run: this is read for a run that failed or was
        // cancelled too, where the translation step was never reached.
        QcProgram::Orca => {
            let text = fs::read_to_string(super::orca_run::job_files(workdir).trajectory)
                .unwrap_or_default();
            history_from_beavyr_trajectory(&super::orca_run::trajectory_to_beavyr(&text))
        }
        // The generated script writes Beavyr's format directly, so there is
        // nothing to translate.
        QcProgram::PySCF => {
            let text = fs::read_to_string(super::pyscf_run::job_files(workdir).trajectory)
                .unwrap_or_default();
            history_from_beavyr_trajectory(&text)
        }
        // The generated body writes Beavyr's format directly, like PySCF's.
        QcProgram::Psi4 | QcProgram::Psi4Py => {
            let text = fs::read_to_string(super::psi4_run::job_files(workdir).trajectory)
                .unwrap_or_default();
            history_from_beavyr_trajectory(&text)
        }
        // Whatever Beavyr's own optimiser recorded, in the shared format.
        QcProgram::SparrowPy => {
            let text = fs::read_to_string(workdir.join(super::behemoth::TRAJECTORY_FILE))
                .unwrap_or_default();
            history_from_beavyr_trajectory(&text)
        }
    }
}

/// Which of Psi4's two routes a program variant means.
pub(crate) fn psi4_route(program: QcProgram) -> super::psi4_run::Route {
    if program == QcProgram::Psi4Py {
        super::psi4_run::Route::Python
    } else {
        super::psi4_run::Route::Executable
    }
}

/// Writes the Psi4 job file for whichever route was chosen.
///
/// One body, two wrappers: the executable route takes it as an input file, the
/// Python route as a script with an import on the front.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_psi4_job(
    program: QcProgram,
    job: crate::qchem_interfaces::job::JobType,
    workdir: &Path,
    atoms: &[String],
    positions_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    method: &MethodConfig,
) -> Result<(), String> {
    use crate::qchem_interfaces::job::QcMethod;
    super::psi4_run::clear_previous_outputs(workdir)?;
    let files = super::psi4_run::job_files(workdir);
    let excited = crate::qchem_interfaces::job::ExcitedStateOptions::default();
    let (path, text) = match psi4_route(program) {
        super::psi4_run::Route::Executable => (
            files.input,
            super::psi4_run::input_text(
                job, QcMethod::Dft, charge, multiplicity, method, excited, false, atoms,
                positions_angstrom,
            ),
        ),
        super::psi4_run::Route::Python => (
            files.script,
            super::psi4_run::script_text(
                job, QcMethod::Dft, charge, multiplicity, method, excited, false, atoms,
                positions_angstrom,
            ),
        ),
    };
    fs::write(&path, text).map_err(|e| format!("Failed to write the Psi4 job: {e}"))
}

/// The energy plot's points from a trajectory already in Beavyr's own format.
pub(crate) fn history_from_beavyr_trajectory(text: &str) -> Vec<EnergyHistoryPoint> {
    // FIRE includes the unrelaxed geometry as cycle zero.
    let first = u32::from(!text.lines().nth(1).is_some_and(|s| s.trim_start().starts_with("cycle 0 ")));
    super::behemoth::parse_trajectory_energies(text)
        .into_iter()
        .enumerate()
        .map(|(index, energy)| EnergyHistoryPoint {
            iteration: index as u32 + first,
            energy_hartree: energy,
        })
        .collect()
}

fn read_energy_history(workdir: &Path) -> Vec<EnergyHistoryPoint> {
    fs::read_to_string(workdir.join("xtb.stdout"))
        .map(|text| parse_full_energy_history(&text))
        .unwrap_or_default()
}

/// The last frame of a multi-frame xTB log, parsed for its
/// `energy: <value> ...` comment line.
fn parse_final_energy(trajectory_text: &str) -> Option<f64> {
    trajectory_text
        .lines()
        .filter(|line| line.trim_start().starts_with("energy:"))
        .next_back()
        .and_then(|line| line.split_whitespace().nth(1))
        .and_then(|tok| tok.parse::<f64>().ok())
}

/// Explicit xTB geometry-optimization status, independent of SCF convergence
/// and of the process exit code. These literals were checked against xTB
/// 6.7.1 success and one-cycle-limit output; missing evidence stays `None`.
pub(crate) fn parse_geometry_convergence(stdout: &str) -> Option<bool> {
    let upper = stdout.to_ascii_uppercase();
    let converged = upper.rfind("GEOMETRY OPTIMIZATION CONVERGED");
    let failed = upper.rfind("FAILED TO CONVERGE GEOMETRY OPTIMIZATION");
    match (converged, failed) {
        (Some(success), Some(failure)) => Some(success > failure),
        (Some(_), None) => Some(true),
        (None, Some(_)) => Some(false),
        (None, None) => None,
    }
}

fn parse_dreiding_convergence(stdout: &str) -> Option<bool> {
    // As with Behemoth, select the latest candidate before parsing it. A
    // malformed new status must not fall back to an older converged summary.
    let line = stdout.lines().rev().find(|line| {
        line.trim_start().split_whitespace().next() == Some("converged")
    })?;
    let mut fields = line.trim_start().split_whitespace();
    fields.next();
    let value = fields.next()?;
    if fields.next().is_some() {
        return None;
    }
    match value {
        "yes" => Some(true),
        "no" => Some(false),
        _ => None,
    }
}

/// Runs a geometry optimization with whichever program was chosen.
///
/// The process handling -- spawn, poll, cancel, kill -- is the same whatever
/// the program; only the command line and the files to read back differ, and
/// both of those are the only things that branch below.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_optimize_cancellable(
    program: QcProgram,
    binary: &Path,
    workdir: &Path,
    input_xyz: &str,
    charge: i32,
    uhf: i32,
    multiplicity: i32,
    method: &MethodConfig,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<XtbOptimizationOutput, String> {
    // Parse and validate before the built-in backend or any external backend
    // can create a directory, write an input, or launch a process.
    let (validated_atoms, validated_positions) =
        crate::calculation_geometry::real_xyz_input(input_xyz)?;
    // Headerless XYZ and an omitted comment are accepted at the API boundary,
    // but every consumer receives the same canonical, counted frame that was
    // validated. In particular, an atom row must never become an engine's
    // comment line because the original byte stream is forwarded unchanged.
    let canonical_xyz = write_xyz_string_f64(&validated_atoms, &validated_positions)?;
    // DREIDING is part of Beavyr: no executable, no child process, nothing to cancel. It answers
    // here, before any of the machinery below.
    if program == QcProgram::Dreiding {
        return super::dreiding_run::optimize(workdir, &canonical_xyz);
    }
    // A backend reached through Python has no executable to check: it is run
    // with `python3` from Beavyr's own environment, whose suitability the panel
    // settled before letting this start.
    if program.needs_binary_path() && binary.as_os_str().is_empty() {
        return Err(format!("{} path is empty", program.label()));
    }
    fs::create_dir_all(workdir).map_err(|e| format!("Failed to create workdir: {e}"))?;
    fs::write(workdir.join("input.xyz"), &canonical_xyz)
        .map_err(|e| format!("Failed to write input.xyz: {e}"))?;

    // ORCA and PySCF are told what to do by a file rather than by flags, so
    // that file is written before the process is started. xTB and Behemoth
    // take everything on their command lines and need nothing here.
    match program {
        QcProgram::Mrcc => return Err("Use the Quantum Chemistry panel for MRCC calculations.".into()),
        QcProgram::StdaXtb => return Err("sTDA-xTB calculates spectra only.".into()),
        QcProgram::So3lr => super::so3lr_run::write_xyz_job(
            workdir, super::job::JobType::Optimize, &canonical_xyz, charge, multiplicity, method,
        )?,
        QcProgram::Orca => {
            super::orca_run::clear_previous_outputs(workdir)?;
            let text = super::orca_run::input_text(
                crate::qchem_interfaces::job::JobType::Optimize,
                charge,
                multiplicity,
                method,
                &method.orca_extra,
                &super::orca_run::xyz_body(&validated_atoms, &validated_positions),
            );
            fs::write(super::orca_run::job_files(workdir).input, text)
                .map_err(|e| format!("Failed to write the ORCA input: {e}"))?;
        }
        QcProgram::PySCF => {
            let text = super::pyscf_run::script_text(
                crate::qchem_interfaces::job::JobType::Optimize,
                charge,
                multiplicity,
                method,
                // Not an excited-state job; the defaults are never read.
                crate::qchem_interfaces::job::ExcitedStateOptions::default(),
                // These panels do not offer the orbital toggle; the general
                // Quantum Chemistry panel does.
                false,
                &validated_atoms,
                &validated_positions,
            );
            fs::write(super::pyscf_run::job_files(workdir).script, text)
                .map_err(|e| format!("Failed to write the PySCF script: {e}"))?;
        }
        QcProgram::Psi4 | QcProgram::Psi4Py => {
            write_psi4_job(
                program,
                crate::qchem_interfaces::job::JobType::Optimize,
                workdir,
                &validated_atoms,
                &validated_positions,
                charge,
                multiplicity,
                method,
            )?;
        }
        // Sparrow has no optimiser. Driving it with Beavyr's own is the
        // general Quantum Chemistry panel's job, not this one's, so this panel
        // says so rather than starting something that cannot finish.
        QcProgram::SparrowPy => {
            return Err(
                "Sparrow has no geometry optimizer. Use the Quantum Chemistry panel, which \
                 drives it with Beavyr's own optimizer."
                    .to_string(),
            )
        }
        QcProgram::Xtb | QcProgram::Behemoth | QcProgram::Dreiding => {}
    }

    // ORCA has no output file of its own: it prints everything to standard
    // output, and its `.out` exists only because whoever ran it redirected
    // there. So this redirect *is* that file, and reading the results back
    // from anywhere else finds nothing. Getting this wrong makes every ORCA
    // run fail on an empty output rather than on anything real.
    let stdout_path = if program == QcProgram::Orca {
        super::orca_run::job_files(workdir).output
    } else {
        workdir.join("xtb.stdout")
    };
    let stdout = fs::File::create(&stdout_path)
        .map_err(|e| format!("Failed to create {}: {e}", stdout_path.display()))?;
    let stderr = fs::File::create(workdir.join("xtb.stderr"))
        .map_err(|e| format!("Failed to create xtb.stderr: {e}"))?;
    let mut cmd = match program {
        QcProgram::Mrcc => return Err("Use the Quantum Chemistry panel for MRCC calculations.".into()),
        QcProgram::StdaXtb => return Err("sTDA-xTB calculates spectra only.".into()),
        // Unreachable: the DREIDING branch returned above, before any command was built.
        QcProgram::Dreiding => unreachable!("DREIDING runs in process"),
        QcProgram::Orca => super::orca_run::run_command(binary, workdir),
        // Python backends use their saved interpreter and activation command.
        QcProgram::PySCF => super::pyscf_run::run_command(workdir),
        QcProgram::So3lr => super::so3lr_run::command(workdir, false),
        // Unreachable: the Sparrow branch returned above.
        QcProgram::SparrowPy => unreachable!("Sparrow has no optimizer"),
        QcProgram::Psi4 | QcProgram::Psi4Py => super::psi4_run::run_command(
            psi4_route(program),
            binary,
            workdir,
            method.nproc,
        ),
        QcProgram::Xtb => {
            let mut cmd = Command::new(binary);
            cmd.current_dir(workdir)
                .arg("input.xyz")
                .arg("--opt");
            if let Some(level) = &method.optimization.xtb_level {
                cmd.arg(level);
            }
            cmd.arg("--chrg").arg(charge.to_string());
            if uhf > 0 {
                cmd.arg("--uhf").arg(uhf.to_string());
            }
            // The parametrisation, and the thread count. xTB has no memory
            // option, so none is passed.
            cmd.args(super::method::xtb_method_args(method));
            cmd.arg("-P").arg(method.nproc.max(1).to_string());
            cmd
        }
        QcProgram::Behemoth => super::behemoth::optimize_command(
            binary,
            workdir,
            "input.xyz",
            charge,
            multiplicity,
            method,
        ),
    };
    cmd.stdout(Stdio::from(stdout)).stderr(Stdio::from(stderr));

    let child = cmd
        .spawn()
        .map_err(|e| format!("Failed to run {}: {e}", program.label()))?;
    *child_slot
        .lock()
        .map_err(|_| "xTB child-process lock was poisoned".to_string())? = Some(child);
    let status = loop {
        let mut child = child_slot
            .lock()
            .map_err(|_| "xTB child-process lock was poisoned".to_string())?;
        if cancel.load(Ordering::Relaxed) {
            if let Some(mut process) = child.take() {
                let _ = process.kill();
                let _ = process.wait();
            }
            return Err("xTB optimization cancelled".to_string());
        }
        let Some(process) = child.as_mut() else {
            return Err("xTB optimization cancelled".to_string());
        };
        if let Some(status) = process
            .try_wait()
            .map_err(|e| format!("Failed while waiting for xTB: {e}"))?
        {
            child.take();
            break status;
        }
        drop(child);
        std::thread::sleep(Duration::from_millis(50));
    };
    // ORCA can exit zero having failed, printing its error into the output
    // instead, so its own output is what decides. Every other backend is
    // judged on its exit status.
    if program == QcProgram::Orca {
        let output_text =
            fs::read_to_string(super::orca_run::job_files(workdir).output).unwrap_or_default();
        super::orca_run::check_output(&output_text, status.success())?;
    } else if !status.success() {
        if program == QcProgram::So3lr {
            return Err(super::so3lr_run::failure(&workdir.join("xtb.stderr")));
        }
        if program == QcProgram::PySCF {
            let stderr_text = fs::read_to_string(workdir.join("xtb.stderr")).unwrap_or_default();
            return Err(format!(
                "PySCF stopped: {}",
                super::pyscf_run::failure_detail(&stderr_text)
            ));
        }
        return Err(format!(
            "{} optimization failed (see xtb.stderr in the run directory)",
            program.label()
        ));
    }
    if status.success() && matches!(program, QcProgram::Psi4 | QcProgram::Psi4Py) {
        let log = super::psi4_run::captured_output(
            workdir,
            &stdout_path,
            &workdir.join("xtb.stderr"),
        );
        super::psi4_run::check_output(psi4_route(program), &log, true)?;
    }

    let (trajectory_text, final_energy_hartree) = match program {
        QcProgram::So3lr => {
            let log = fs::read_to_string(&stdout_path).map_err(|e| e.to_string())?;
            if !super::so3lr_run::convergence(&log)? {
                return Err("SO3LR FIRE reached the step limit without convergence.".into());
            }
            let text = fs::read_to_string(workdir.join(super::so3lr_run::TRAJECTORY))
                .map_err(|e| format!("Cannot read the SO3LR trajectory: {e}"))?;
            (text, Some(super::so3lr_run::energy(&log)?))
        }
        QcProgram::Mrcc => return Err("Use the Quantum Chemistry panel for MRCC calculations.".into()),
        QcProgram::StdaXtb => return Err("sTDA-xTB calculates spectra only.".into()),
        // Unreachable: see above.
        QcProgram::Dreiding => unreachable!("DREIDING runs in process"),
        QcProgram::Orca => {
            let files = super::orca_run::job_files(workdir);
            let orca_trajectory = fs::read_to_string(&files.trajectory)
                .or_else(|_| fs::read_to_string(&files.final_geometry))
                .map_err(|_| "ORCA wrote no optimized geometry".to_string())?;
            // Translated into Beavyr's one trajectory format, so the player,
            // the energy plot and the summary window need no ORCA branch.
            let text = super::orca_run::trajectory_to_beavyr(&orca_trajectory);
            let energy = super::behemoth::parse_trajectory_energies(&text)
                .last()
                .copied();
            (text, energy)
        }
        QcProgram::SparrowPy => unreachable!("Sparrow has no optimizer"),
        QcProgram::Psi4 | QcProgram::Psi4Py => {
            let files = super::psi4_run::job_files(workdir);
            let text = fs::read_to_string(&files.trajectory)
                .or_else(|_| fs::read_to_string(&files.geometry))
                .map_err(|_| "Psi4 wrote no optimized geometry".to_string())?;
            let printed = fs::read_to_string(&files.output).unwrap_or_default();
            let energy = super::psi4_run::parse_energy(&printed)
                .or_else(|| super::behemoth::parse_trajectory_energies(&text).last().copied());
            (text, energy)
        }
        QcProgram::PySCF => {
            let files = super::pyscf_run::job_files(workdir);
            let text = fs::read_to_string(&files.trajectory)
                .or_else(|_| fs::read_to_string(&files.geometry))
                .map_err(|_| "PySCF wrote no optimized geometry".to_string())?;
            // The script prints the final energy at the optimised geometry,
            // which is more precise than the last trajectory comment: that one
            // is the energy *before* the final step.
            let printed = fs::read_to_string(workdir.join("xtb.stdout")).unwrap_or_default();
            let energy = super::pyscf_run::parse_energy(&printed)
                .or_else(|| super::behemoth::parse_trajectory_energies(&text).last().copied());
            (text, energy)
        }
        QcProgram::Xtb => {
            let text = fs::read_to_string(workdir.join("xtbopt.log"))
                .or_else(|_| fs::read_to_string(workdir.join("xtbopt.xyz")))
                .map_err(|_| "No optimized geometry found".to_string())?;
            let energy = parse_final_energy(&text);
            (text, energy)
        }
        QcProgram::Behemoth => {
            let text = fs::read_to_string(workdir.join(super::behemoth::TRAJECTORY_FILE))
                .or_else(|_| {
                    fs::read_to_string(workdir.join(super::behemoth::OPTIMIZED_GEOMETRY_FILE))
                })
                .map_err(|_| "No optimized geometry found".to_string())?;
            // The summary is more precise than the last trajectory comment,
            // which is the energy *before* the final step.
            let log = fs::read_to_string(workdir.join("xtb.stdout")).unwrap_or_default();
            let energy = super::behemoth::parse_summary(&log).final_energy_hartree;
            (text, energy)
        }
    };
    let energy_history = energy_history_for(program, workdir);
    // The same file the run was redirected to, which for ORCA is its own
    // `.out` rather than the shared name.
    let log = fs::read_to_string(&stdout_path).unwrap_or_default();
    if program == QcProgram::Xtb {
        if let Some(line) = log.lines().find(|line| line.contains("Unknown option")) {
            return Err(format!("xTB rejected its input: {line}"));
        }
    }

    Ok(XtbOptimizationOutput {
        trajectory_text,
        final_energy_hartree,
        energy_history,
        log,
    })
}

#[cfg(test)]
mod summary_tests {
    use super::*;

    const REAL_LOG: &str = include_str!("../../tests/fixtures/behemoth_water_opt.log");

    #[test]
    fn the_report_reads_everything_the_window_shows() {
        let report = OptimizationReport::from_log(REAL_LOG, Some(Duration::from_millis(2500)));
        assert!(report.summary.converged);
        assert_eq!(report.cycles(), Some(3));
        assert!(report.summary.final_energy_hartree.is_some());
        assert!(report.summary.rms_gradient.is_some());
        assert!(report.thresholds.is_some());
        assert_eq!(report.steps.len(), 3);
        assert!(report.has_content());
    }

    /// The cycle count comes from the table rather than the summary, so a run
    /// that was cancelled part way -- which prints rows but never a summary --
    /// still reports how far it got.
    #[test]
    fn a_cancelled_run_still_reports_its_iteration_count() {
        let partial = "step               E[Eh]         dE[kJ/mol]    max_step    rms_step    max_grad    rms_grad\n                           1        -5.76866785          -0.573303    1.49e-02    6.88e-03    8.81e-03    3.83e-03\n                           2        -5.76877493          -0.281130    1.95e-02    8.75e-03    2.75e-05    1.51e-05\n";
        let report = OptimizationReport::from_log(partial, None);
        assert!(!report.summary.converged, "there is no summary block");
        assert_eq!(report.cycles(), Some(2), "two cycles were printed");
        assert!(report.has_content(), "there is a table worth showing");
    }

    /// A log from a run that died before it optimized anything must not offer
    /// a button that opens an empty window.
    #[test]
    fn a_log_with_nothing_in_it_has_no_content() {
        let report = OptimizationReport::from_log("behemoth: could not read input\n", None);
        assert!(!report.has_content());
        assert_eq!(report.cycles(), None);
    }

    /// The window reports the wall-clock time it is given, and copes with not
    /// having one (a run whose start time was already cleared).
    #[test]
    fn the_duration_is_carried_through_and_optional() {
        let with = OptimizationReport::from_log(REAL_LOG, Some(Duration::from_secs(75)));
        assert_eq!(with.duration, Some(Duration::from_secs(75)));
        assert_eq!(format_elapsed(Duration::from_secs(75)), format_elapsed(with.duration.unwrap()));

        let without = OptimizationReport::from_log(REAL_LOG, None);
        assert!(without.duration.is_none());
    }

    /// The energy released over the whole run, which is what the window's
    /// "energy change over the run" line reports.
    #[test]
    fn the_total_energy_change_is_the_first_step_to_the_last() {
        let report = OptimizationReport::from_log(REAL_LOG, None);
        let first = report.steps.first().unwrap().energy_hartree;
        let last = report.steps.last().unwrap().energy_hartree;
        let drop_kcal = (last - first) * HARTREE_TO_KCAL;
        // Downhill, and small: this fixture starts close to the minimum.
        assert!(drop_kcal < 0.0, "an optimization goes downhill: {drop_kcal}");
        assert!(drop_kcal > -1.0, "{drop_kcal} kcal/mol is more than this run moved");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn write_xyz_string_round_trips_through_parse_xyz_angstrom() {
        let atoms = vec!["O".to_string(), "H".to_string()];
        let pos = vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.96)];
        let text = write_xyz_string(&atoms, &pos).unwrap();
        let (n, parsed_atoms, parsed_pos) = crate::molecule::parse_xyz_angstrom(&text);
        assert_eq!(n, 2);
        assert_eq!(parsed_atoms, atoms);
        assert!((parsed_pos[1][2] - 0.96).abs() < 1.0e-6);
    }

    #[test]
    fn vec3_xyz_writer_rejects_bad_counts_and_preserves_dummy_alignment() {
        let atoms = vec!["H".to_string(), "X".to_string()];
        assert!(write_xyz_string(&atoms, &[Vec3::ZERO]).is_err());

        let all_dummy = vec!["X".to_string(), "Xx".to_string()];
        assert!(write_xyz_string(&all_dummy, &[Vec3::ZERO, Vec3::ONE]).is_err());

        let atoms = vec!["H".to_string(), "X".to_string(), "H".to_string()];
        let mut nonfinite = vec![Vec3::ZERO, Vec3::ONE, Vec3::ZERO];
        nonfinite[1].x = f32::NAN;
        assert!(write_xyz_string(&atoms, &nonfinite).is_err());

        let positions = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(9.0, 9.0, 9.0),
            Vec3::new(1.0, 0.0, 0.0),
        ];
        let text = write_xyz_string(&atoms, &positions).unwrap();
        assert_eq!(text.lines().next(), Some("2"));
        assert_eq!(text.lines().count(), 4, "header, comment, and two real rows");
        assert!(!text.contains('X'));
        assert!(text.contains("1.00000000"), "{text}");
    }

    #[test]
    fn f64_xyz_writer_preserves_precision_and_dummy_mapping() {
        let atoms = vec!["H".to_string(), "X".to_string(), "H".to_string()];
        let positions = [
            1.234_567_123_456_7,
            -0.000_000_123_456_789_1,
            2.345_678_901_234_5,
            99.0,
            98.0,
            97.0,
            -1.234_567_123_456_7,
            0.000_000_987_654_321_2,
            -2.345_678_901_234_5,
        ];
        assert!(
            (positions[0] - positions[0] as f32 as f64).abs() > 1.0e-8,
            "the fixture must distinguish f64 from an f32 round trip"
        );

        let text = write_xyz_string_f64(&atoms, &positions).unwrap();
        let (count, parsed_atoms, parsed) = crate::molecule::parse_xyz_angstrom(&text);
        assert_eq!(count, 2);
        assert_eq!(parsed_atoms, ["H", "H"]);
        let expected = [positions[0..3].to_vec(), positions[6..9].to_vec()].concat();
        for (actual, expected) in parsed.iter().flatten().zip(expected) {
            assert!(
                (actual - expected).abs() < 6.0e-13,
                "coordinate changed: {actual:.16} versus {expected:.16}"
            );
        }
    }

    #[test]
    fn f64_xyz_writer_rejects_invalid_geometry() {
        let atoms = vec!["H".to_string(), "H".to_string()];
        assert!(write_xyz_string_f64(&atoms, &[0.0; 3]).is_err());
        assert!(write_xyz_string_f64(&atoms, &[0.0, f64::NAN, 0.0, 1.0, 0.0, 0.0]).is_err());
        assert!(write_xyz_string_f64(&["X".to_string()], &[0.0; 3]).is_err());
    }

    /// A trimmed but faithful excerpt of real xTB `--opt` stdout (the exact
    /// line shapes confirmed by running xtb 6.7.1 against `examples/h2o2.xyz`
    /// during the design work for this feature): two cycles, the second only
    /// partway printed, matching a run caught mid-cycle.
    const SAMPLE_STDOUT_MID_RUN: &str = "\
........................................................................
.............................. CYCLE    1 ..............................
........................................................................
 * total energy  :    -9.0320735 Eh     change       -0.301E-13 Eh
   gradient norm :     0.2183805 Eh/\u{03b1}   predicted     0.0000000E+00 (-100.00%)
........................................................................
.............................. CYCLE    2 ..............................
........................................................................
 iter      E             dE          RMSdq      gap      omega  full diag
   1     -9.0837968 -0.908380E+01  0.899E-01    9.38       0.0  T
";

    #[test]
    fn parse_xtb_progress_reads_the_latest_cycle_only() {
        let progress = parse_xtb_progress(SAMPLE_STDOUT_MID_RUN).unwrap();
        assert_eq!(progress.iteration, 2, "cycle 2 has started, so it is now current");
        assert_eq!(
            progress.energy_hartree, None,
            "cycle 2 has not printed its own energy line yet"
        );
        assert_eq!(progress.gradient_norm, None);
    }

    #[test]
    fn parse_xtb_progress_reads_a_completed_cycles_energy_and_gradient() {
        let text = "\
.............................. CYCLE    1 ..............................
 * total energy  :    -9.0320735 Eh     change       -0.301E-13 Eh
   gradient norm :     0.2183805 Eh/\u{03b1}   predicted     0.0000000E+00 (-100.00%)
";
        let progress = parse_xtb_progress(text).unwrap();
        assert_eq!(progress.iteration, 1);
        assert!((progress.energy_hartree.unwrap() - -9.0320735).abs() < 1.0e-6);
        assert!((progress.gradient_norm.unwrap() - 0.2183805).abs() < 1.0e-6);
    }

    #[test]
    fn parse_xtb_progress_is_none_before_the_first_cycle() {
        assert_eq!(
            parse_xtb_progress("generating ANC from exact Hessian ...\n"),
            None
        );
    }

    #[test]
    fn format_elapsed_matches_common_readouts() {
        assert_eq!(format_elapsed(Duration::from_secs(7)), "00:07");
        assert_eq!(format_elapsed(Duration::from_secs(65)), "01:05");
        assert_eq!(format_elapsed(Duration::from_secs(3725)), "1:02:05");
    }

    #[test]
    fn parse_full_energy_history_collects_every_completed_iteration_in_order() {
        let history = parse_full_energy_history(SAMPLE_STDOUT_MID_RUN);
        // Iteration 1 completed and printed its energy; iteration 2 has only
        // just started (its own SCF table, no "* total energy" line yet), so
        // only one point should be collected.
        assert_eq!(history.len(), 1);
        assert_eq!(history[0].iteration, 1);
        assert!((history[0].energy_hartree - -9.0320735).abs() < 1.0e-6);
    }

    #[test]
    fn parse_full_energy_history_is_empty_for_text_with_no_iterations() {
        assert!(parse_full_energy_history("nothing relevant here\n").is_empty());
    }

    #[test]
    fn read_energy_history_returns_empty_for_a_missing_file_rather_than_erroring() {
        let dir = std::env::temp_dir().join(format!(
            "beavyr_xtb_missing_stdout_{}_{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        assert!(read_energy_history(&dir).is_empty());
    }

    /// A charge that makes the electron count impossible for xTB's own
    /// internal accounting is a reliable, fast way to make a real xTB
    /// process actually fail (as opposed to `--uhf` on a stable species,
    /// which xTB accepts silently -- see the design spec). This exercises
    /// the failure path end-to-end against the real binary: a failure must
    /// still surface whatever iteration history xTB printed before it
    /// stopped, since that partial run is exactly what the user asked to be
    /// able to inspect.
    #[test]
    fn a_failing_real_xtb_run_still_reports_whatever_history_it_produced() {
        let configured = default_xtb_executable();
        let Ok(xtb_path) = resolve_program_executable(QcProgram::Xtb, &configured) else {
            eprintln!("skipping: no xTB executable found (set BEAVYR_XTB_PATH to run this test)");
            return;
        };

        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples")
            .join("h2o2.xyz");
        let text = std::fs::read_to_string(&path).expect("examples/h2o2.xyz");
        let (_n, atoms, coords) = crate::molecule::parse_xyz_angstrom(&text);
        let pos: Vec<Vec3> = coords
            .into_iter()
            .map(|v| Vec3::new(v[0] as f32, v[1] as f32, v[2] as f32))
            .collect();

        let cancel = AtomicBool::new(false);
        let child_slot = Mutex::new(None);
        let workdir = xtb_scratch_dir().join(format!("test_fail_{}", std::process::id()));
        let input_xyz = write_xyz_string(&atoms, &pos).unwrap();

        // An enormous, impossible charge: xTB rejects this outright rather
        // than silently proceeding, unlike the `--uhf` case.
        let result = run_optimize_cancellable(
            QcProgram::Xtb,
            &xtb_path,
            &workdir,
            &input_xyz,
            99,
            0,
            1,
            &MethodConfig::default(),
            &cancel,
            &child_slot,
        );
        assert!(result.is_err(), "an impossible charge must make xTB fail");

        // Mirror exactly what `start()`'s spawned closure does on failure:
        // read whatever iteration history xTB printed to stdout before it
        // stopped. Measured behaviour: xTB reaches and prints one geometry
        // iteration's energy even for this broken a charge before its
        // internal checks abort the run, so there is a real, non-empty
        // history to surface here -- exactly the case this feature exists
        // for. The assertion is `>=1` rather than an exact count, since that
        // exact number is xTB's own implementation detail, not this code's.
        let history = read_energy_history(&workdir);
        assert!(
            !history.is_empty(),
            "a failed run that reached at least one iteration must still \
             report that iteration's history"
        );

        let _ = fs::remove_dir_all(&workdir);
    }

    #[test]
    fn parse_final_energy_reads_the_last_frames_comment_line() {
        let text = "\
2
 energy: -1.0 gnorm: 0.5 xtb: 6.7.1
H 0.0 0.0 0.0
H 0.0 0.0 0.7
2
 energy: -1.234567 gnorm: 0.0001 xtb: 6.7.1
H 0.0 0.0 0.0
H 0.0 0.0 0.74
";
        assert_eq!(parse_final_energy(text), Some(-1.234567));
    }

    #[test]
    fn parse_final_energy_is_none_for_text_without_an_energy_comment() {
        assert_eq!(parse_final_energy("2\n\nH 0 0 0\nH 0 0 1\n"), None);
    }

    #[test]
    fn geometry_convergence_uses_geometry_markers_not_scf_or_exit_status() {
        assert_eq!(
            parse_geometry_convergence("*** GEOMETRY OPTIMIZATION CONVERGED AFTER 17 ITERATIONS ***"),
            Some(true)
        );
        assert_eq!(
            parse_geometry_convergence("*** FAILED TO CONVERGE GEOMETRY OPTIMIZATION IN 1 ITERATIONS ***"),
            Some(false)
        );
        assert_eq!(parse_geometry_convergence("convergence criteria satisfied after 8 iterations"), None);
        assert_eq!(parse_geometry_convergence("normal termination of xtb"), None);
        assert_eq!(
            parse_geometry_convergence(
                "GEOMETRY OPTIMIZATION CONVERGED\nFAILED TO CONVERGE GEOMETRY OPTIMIZATION"
            ),
            Some(false)
        );
    }

    #[test]
    fn direct_status_dispatch_includes_pyscf_and_orca() {
        assert_eq!(
            program_geometry_convergence(QcProgram::PySCF, "BEAVYR_GEOMETRY_CONVERGED 0\n"),
            Some(false)
        );
        assert_eq!(
            program_geometry_convergence(QcProgram::PySCF, "SCF converged\n"),
            None
        );
        assert_eq!(
            program_geometry_convergence(
                QcProgram::Orca,
                "THE OPTIMIZATION HAS CONVERGED\nORCA TERMINATED NORMALLY\n",
            ),
            Some(true)
        );
        assert_eq!(
            program_geometry_convergence(
                QcProgram::Orca,
                "OPTIMIZATION DID NOT CONVERGE\nORCA TERMINATED NORMALLY\n",
            ),
            Some(false)
        );
        assert_eq!(
            program_geometry_convergence(QcProgram::Orca, "ORCA TERMINATED NORMALLY\n"),
            None
        );
        for program in [QcProgram::PySCF, QcProgram::Orca] {
            assert!(explicit_geometry_status_required(program), "{program:?}");
        }
    }

    #[test]
    fn dreiding_convergence_is_read_from_its_summary() {
        assert_eq!(parse_dreiding_convergence("converged             yes\n"), Some(true));
        assert_eq!(parse_dreiding_convergence("converged             no\n"), Some(false));
        assert_eq!(parse_dreiding_convergence("converged             perhaps\n"), None);
        assert_eq!(parse_dreiding_convergence("no summary\n"), None);
        for malformed in ["converged", "converged perhaps", "converged yes extra"] {
            assert_eq!(
                parse_dreiding_convergence(&format!("converged yes\n{malformed}\n")),
                None,
                "a malformed latest status hid behind an earlier success: {malformed}"
            );
        }
        assert_eq!(
            parse_dreiding_convergence("converged yes\nconverged no\n"),
            Some(false)
        );
    }

    #[test]
    fn create_xtb_run_dir_allocates_a_fresh_unique_directory() {
        let base = std::env::temp_dir().join(format!(
            "beavyr_xtb_run_dir_test_{}_{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let a = create_xtb_run_dir(&base).unwrap();
        let b = create_xtb_run_dir(&base).unwrap();
        assert_ne!(a, b);
        assert!(a.is_dir());
        assert!(b.is_dir());
        let _ = fs::remove_dir_all(&base);
    }

    /// Reproduces the exact scenario the design spec was written against:
    /// runs the real `xtb` binary (if one can be resolved) on hydrogen
    /// peroxide and checks the trajectory it writes is what
    /// `trajectory::parse_multi_xyz` expects.
    #[test]
    fn a_real_xtb_run_produces_a_trajectory_the_player_can_load() {
        let configured = default_xtb_executable();
        let Ok(xtb_path) = resolve_program_executable(QcProgram::Xtb, &configured) else {
            eprintln!("skipping: no xTB executable found (set BEAVYR_XTB_PATH to run this test)");
            return;
        };

        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples")
            .join("h2o2.xyz");
        let text = std::fs::read_to_string(&path).expect("examples/h2o2.xyz");
        let (_n, atoms, coords) = crate::molecule::parse_xyz_angstrom(&text);
        let pos: Vec<Vec3> = coords
            .into_iter()
            .map(|v| Vec3::new(v[0] as f32, v[1] as f32, v[2] as f32))
            .collect();

        let cancel = AtomicBool::new(false);
        let child_slot = Mutex::new(None);
        let workdir = xtb_scratch_dir().join(format!("test_{}", std::process::id()));
        let input_xyz = write_xyz_string(&atoms, &pos).unwrap();

        let result = run_optimize_cancellable(
            QcProgram::Xtb,
            &xtb_path,
            &workdir,
            &input_xyz,
            0,
            0,
            1,
            &MethodConfig::default(),
            &cancel,
            &child_slot,
        );
        let output = result.expect("a valid closed-shell run should succeed");
        assert!(output.final_energy_hartree.is_some());

        let frames = trajectory::parse_multi_xyz(&output.trajectory_text)
            .expect("xtb's own trajectory format must parse");
        assert!(!frames.is_empty());
        assert_eq!(frames[0].atoms.len(), 4);

        let _ = fs::remove_dir_all(&workdir);
    }

    /// A dummy must never reach a program, and the count in the header must
    /// count what was actually written.
    ///
    /// Every backend here stops on an unknown element, and it stops after the
    /// job has been queued and started -- so this is the difference between
    /// seeing the mistake now and seeing it in an hour.
    #[test]
    fn write_xyz_string_leaves_out_the_dummies() {
        let atoms: Vec<String> = ["Fe", "X", "C", "X"].iter().map(|s| s.to_string()).collect();
        let pos = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.65),
            Vec3::new(1.2, 0.0, 1.65),
            Vec3::new(0.0, 0.0, -1.65),
        ];
        let xyz = write_xyz_string(&atoms, &pos).unwrap();
        let mut lines = xyz.lines();

        let count: usize = lines.next().unwrap().trim().parse().unwrap();
        assert_eq!(count, 2, "the header counts what is written, not what was passed");
        let _comment = lines.next();
        let written: Vec<&str> = lines.filter(|l| !l.trim().is_empty()).collect();
        assert_eq!(written.len(), 2);
        assert!(written[0].starts_with("Fe"), "{:?}", written[0]);
        assert!(written[1].starts_with("C"), "{:?}", written[1]);

        // And the kept atoms keep their own coordinates, not a neighbour's.
        assert!(written[1].contains("1.2"), "carbon moved: {:?}", written[1]);
    }
}
