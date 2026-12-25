//! Running a job from the general panel, and handing its results on.
//!
//! The process handling is the shape every other backend in Beavyr uses: a task
//! on the compute pool, a child process a cancel flag can kill, a scratch
//! directory retained for inspection and complete export. What differs is that one
//! task here covers every program and every job, so the branching is in what
//! gets written before the run and what gets read after it.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Child, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use bevy::prelude::*;
use bevy::tasks::{block_on, futures_lite::future, AsyncComputeTaskPool, Task};

use crate::qchem_interfaces::job::{ExcitedStateOptions, JobType, QcMethod};
use crate::qchem_interfaces::method::MethodConfig;
use crate::qchem_interfaces::orca_run::{self, Energetics, ScfIteration};
use crate::qchem_interfaces::program::QcProgram;
use crate::qchem_interfaces::xtb_optimize::{
    create_xtb_run_dir, xtb_scratch_dir,
};

#[path = "hessian_output.rs"]
pub(crate) mod hessian_output;

#[path = "geometry_search_job.rs"]
pub(crate) mod geometry_search_job;

#[path = "calculation_objective.rs"]
mod calculation_objective;
#[path = "so3lr_job.rs"]
mod so3lr_job;
#[path = "mecp_job.rs"]
pub(crate) mod mecp_job;

#[path = "scan_job.rs"]
pub(crate) mod scan_job;

#[path = "correlated_job.rs"]
mod correlated_job;

#[path = "spectrum_job.rs"]
pub(crate) mod spectrum_job;

#[path = "wavefunction_output.rs"]
mod wavefunction_output;

#[path = "dreiding_job.rs"]
mod dreiding_job;
use dreiding_job::run as run_dreiding;

#[cfg(test)]
#[path = "wavefunction_completion_tests.rs"]
mod wavefunction_completion_tests;

#[cfg(test)]
#[path = "dreiding_completion_tests.rs"]
mod dreiding_completion_tests;

#[cfg(all(test, unix))]
#[path = "orca_launch_tests.rs"]
mod orca_launch_tests;

#[cfg(all(test, unix))]
#[path = "pyscf_completion_tests.rs"]
mod pyscf_completion_tests;

#[cfg(all(test, unix))]
#[path = "psi4_completion_tests.rs"]
mod psi4_completion_tests;

#[cfg(test)]
#[path = "calculation_files_tests.rs"]
mod calculation_files_tests;

/// How often a cancelled run is checked for having died.
#[path = "mrcc_job.rs"]
mod mrcc_job;

const POLL_INTERVAL: Duration = Duration::from_millis(50);

/// Everything a finished run produced.
///
/// Each field is `None` where the job did not produce that thing, rather than
/// empty: "no trajectory" and "a trajectory with no frames" are different, and
/// only the second is worth complaining about.
pub struct QcRunOutput {
    pub scan: Option<Arc<crate::qchem_panel::scan_results::ScanReport>>,
    pub job: JobType,
    pub program: QcProgram,
    /// The returned output, used by the results window.
    pub log: String,
    /// A multi-frame XYZ in Beavyr's own `cycle <n> E = <v> Eh` format.
    pub trajectory_text: Option<String>,
    /// Where the Hessian file was left, for the Vibrations panel to load.
    pub hessian_path: Option<PathBuf>,
    /// The Molden file, when one was asked for. Loaded into the Surface tool
    /// and offered to save.
    pub molden_path: Option<PathBuf>,
    /// Files this run produced that are worth keeping, as (what it is, where
    /// it is). The summary offers each one a Save button.

    pub saveable: Vec<(&'static str, PathBuf)>,
    /// The retained directory. Panel submissions keep all native calculation files.
    pub kept_dir: Option<PathBuf>,
    pub energetics: Energetics,
    pub scf: Vec<ScfIteration>,
    /// `None` when the job never optimised anything.
    pub converged: Option<bool>,
}

/// A run in flight, and what cancelling it needs.
#[derive(Resource, Default)]
pub struct QcRunTask {
    task: Option<Task<Result<QcRunOutput, String>>>,
    cancel: Option<Arc<AtomicBool>>,
    child: Option<Arc<Mutex<Option<Child>>>>,
    run_dir: Option<PathBuf>,
    started_at: Option<Instant>,
    wavefunction_requested: bool,
    /// Thermochemistry must use the spin state submitted with the job.
    multiplicity_used: i32,
    /// The last finished run, for the summary window.
    pub last: Option<QcRunOutput>,
    pub last_message: Option<String>,
    pub last_is_error: bool,
    pub last_duration: Option<Duration>,
    /// An unsupported DREIDING system needs an acknowledgement popup.
    pub dreiding_warning: Option<String>,
    pub live_output: super::live_output::State,
    pub export: super::calculation_export::State,
}

impl QcRunTask {
    pub fn is_running(&self) -> bool {
        self.task.is_some()
    }

    pub fn elapsed(&self) -> Option<Duration> {
        self.started_at.map(|t| t.elapsed())
    }

    /// Asks the run to stop and kills the child, so a long job does not carry
    /// on burning cores after the user has given up on it.
    pub fn cancel(&mut self) {
        if let Some(flag) = &self.cancel {
            flag.store(true, Ordering::SeqCst);
        }
        if let Some(slot) = &self.child {
            if let Ok(mut guard) = slot.lock() {
                if let Some(child) = guard.as_mut() {
                    let _ = child.kill();
                }
            }
        }
    }

    /// Starts a run. Does nothing while one is in flight, so a second click
    /// cannot spawn a competing process.
    #[allow(clippy::too_many_arguments)]
    pub fn start(
        &mut self,
        program: QcProgram,
        method: Option<QcMethod>,
        job: JobType,
        binary: PathBuf,
        atoms: Vec<String>,
        positions_angstrom: Vec<f64>,
        charge: i32,
        multiplicity: i32,
        mut config: MethodConfig,
        excited: ExcitedStateOptions,
        wavefunction: bool,
        // The input as the user wrote it, when they chose to write it. Sent
        // exactly as it stands, in place of anything generated.
        hand_written: Option<String>,
    ) {
        if self.is_running() {
            return;
        }
        // Reject malformed geometry before allocating a run directory or
        // spawning a worker. Dummy filtering remains in the execution path,
        // where its index remapping is handled deliberately.
        if let Err(error) = crate::calculation_geometry::real_coordinates(
            &atoms,
            &positions_angstrom,
        ) {
            self.last_message = Some(error);
            self.last_is_error = true;
            return;
        }
        // Record and execute the same backend-specific method configuration.
        crate::qchem_interfaces::method::synchronize_method(program, &mut config, method);
        let run_dir = match create_xtb_run_dir(&xtb_scratch_dir()) {
            Ok(dir) => dir,
            Err(err) => {
                self.last_message = Some(err);
                self.last_is_error = true;
                return;
            }
        };

        let cancel = Arc::new(AtomicBool::new(false));
        let child_slot = Arc::new(Mutex::new(None));
        let task_cancel = cancel.clone();
        let task_child = child_slot.clone();
        let task_dir = run_dir.clone();

        self.wavefunction_requested=wavefunction;
        self.multiplicity_used = multiplicity;
        let task = AsyncComputeTaskPool::get().spawn(async move {
            let started = Instant::now();
            let request = super::calculation_record::Request {
                version: env!("CARGO_PKG_VERSION"),
                program,
                method,
                job,
                executable: &binary,
                atoms: &atoms,
                coordinates_angstrom: &positions_angstrom,
                charge,
                multiplicity,
                config: &config,
                excited,
                write_orbitals: wavefunction,
                custom_input: hand_written.as_deref(),
            };
            let (mut result, record_started) = match super::calculation_record::begin(&task_dir, &request) {
                Ok(()) => (
                    run_cancellable(
                        program,
                        method,
                        job,
                        &binary,
                        &task_dir,
                        &atoms,
                        &positions_angstrom,
                        charge,
                        multiplicity,
                        &config,
                        excited,
                        wavefunction,
                        hand_written.as_deref(),
                        &task_cancel,
                        &task_child,
                    ),
                    true,
                ),
                Err(error) => (Err(error), false),
            };
            if record_started && task_cancel.load(Ordering::SeqCst) {
                result = Err("Cancelled.".into());
            }
            // A rejected request never reaches finish: doing so would create
            // status/error files for a calculation that was never submitted.
            if record_started {
                if let Err(error) = super::calculation_record::finish(&task_dir, &mut result, started.elapsed()) {
                    let original_error = result.as_ref().err()
                        .map(|e| format!("\nCalculation error: {e}")).unwrap_or_default();
                    let message = format!("The calculation record could not be completed: {error}.{original_error}\nNative files remain in {}", task_dir.display());
                    let _ = fs::write(task_dir.join(super::calculation_record::RECORD).join("status.txt"), &message);
                    return Err(message);
                }
            }
            result
        });

        self.task = Some(task);
        self.cancel = Some(cancel);
        self.child = Some(child_slot);
        self.live_output.start(run_dir.clone());
        self.run_dir = Some(run_dir);
        self.started_at = Some(Instant::now());
        self.last_message = None;
        self.dreiding_warning = None;
        self.last_duration = None;
    }
}

/// Writes the input, runs the program, reads the results.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_cancellable(
    program: QcProgram,
    method: Option<QcMethod>,
    job: JobType,
    binary: &Path,
    workdir: &Path,
    atoms: &[String],
    positions_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    excited: ExcitedStateOptions,
    wavefunction: bool,
    hand_written: Option<&str>,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<QcRunOutput, String> {
    // Every direct and recursive submission crosses this guard before method
    // dispatch, logging, directory creation, or backend launch.
    crate::calculation_geometry::real_coordinates(atoms, positions_angstrom)?;
    // Direct callers and recursive backend evaluations must obey the same
    // selected method as the general panel, not stale backend selectors.
    let mut synchronized_config = config.clone();
    crate::qchem_interfaces::method::synchronize_method(
        program,
        &mut synchronized_config,
        method,
    );
    let config = &synchronized_config;

    if hand_written.is_some()
        && (crate::qchem_interfaces::job::search::local(program, job, &config.search)
            || matches!(job, JobType::Scan | JobType::Mecp)
            || (program == QcProgram::Behemoth && job == JobType::TransitionState))
    {
        return Err(
            "Custom input cannot be replayed for a multi-geometry job because every evaluation needs new coordinates. Choose Use settings to generate the inputs from the controls."
                .into(),
        );
    }

    if program == QcProgram::So3lr {
        if method != Some(QcMethod::So3lr) {
            return Err("Select an SO3LR model first.".into());
        }
        if let Some(reason) = crate::qchem_interfaces::job::unsupported_reason(program, job) {
            return Err(reason.into());
        }
        if wavefunction {
            return Err("SO3LR does not produce molecular orbitals.".into());
        }
        config.so3lr.model.validate(atoms)?;
    }
    if hand_written.is_none() {
        crate::qchem_interfaces::method::validate_method_selection(program, method, config)?;
    }
    let mut output = run_cancellable_native(program, method, job, binary, workdir, atoms,
        positions_angstrom, charge, multiplicity, config, excited, wavefunction,
        hand_written, cancel, child_slot)?;
    hessian_output::prepare(&mut output)?;
    Ok(output)
}

#[allow(clippy::too_many_arguments)]
fn run_cancellable_native(
    program: QcProgram,
    method: Option<QcMethod>,
    job: JobType,
    binary: &Path,
    workdir: &Path,
    atoms: &[String],
    positions_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    excited: ExcitedStateOptions,
    wavefunction: bool,
    hand_written: Option<&str>,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<QcRunOutput, String> {
    if hand_written.is_none() {
        if let Some(reason) = crate::qchem_interfaces::job::search::direct_method_problem(
            program,
            method,
            job,
            &config.search,
            wavefunction,
        ) {
            return Err(reason.into());
        }
    }
    if program == QcProgram::Mrcc {
        if let Some(reason) = crate::qchem_interfaces::mrcc::job_problem(method, job) { return Err(reason.into()); }
    }
    if crate::qchem_interfaces::job::search::local(program, job, &config.search) || (program == QcProgram::Behemoth && job == JobType::TransitionState) {
        let output = geometry_search_job::run(program, method, job, binary, workdir, atoms, positions_angstrom, charge, multiplicity, config, cancel, child_slot)?;
        return if wavefunction && output.converged == Some(true) {
            geometry_search_job::write_orbitals(output, method, binary, workdir, charge, multiplicity, config, cancel, child_slot)
        } else { Ok(output) };
    }
    if job == JobType::Mecp {
        return mecp_job::run(program, method, binary, workdir, atoms, positions_angstrom, charge, multiplicity, config, cancel, child_slot);
    }
    if job == JobType::Scan {
        return scan_job::run(program, method, binary, workdir, atoms, positions_angstrom,
            charge, multiplicity, config, cancel, child_slot);
    }
    let (real_atoms, real_positions) = crate::calculation_geometry::real_coordinates(atoms, positions_angstrom)?;
    let atoms = real_atoms.as_slice();
    let positions_angstrom = real_positions.as_slice();
    if let Some(module) = program.python_module() {
        let environment = crate::qchem_interfaces::python_env::cached(module);
        if !environment.is_ready() { return Err(environment.detail()); }
    }
    if program.needs_binary_path() && binary.as_os_str().is_empty() {
        return Err(format!("Set the {} executable path first.", program.label()));
    }
    fs::create_dir_all(workdir).map_err(|e| format!("Failed to create the run directory: {e}"))?;

    if program == QcProgram::Mrcc {
        return mrcc_job::run(method.unwrap_or(QcMethod::Hf), job, binary, workdir, atoms, positions_angstrom, charge, multiplicity, config, excited, wavefunction, hand_written, cancel);
    }
    if program == QcProgram::StdaXtb || (program == QcProgram::Behemoth && job.is_excited_state()) {
        return spectrum_job::run(program, job, binary, workdir, atoms, positions_angstrom,
            charge, multiplicity, config, excited, cancel, child_slot);
    }

    if let Some(selected) = method {
        if crate::qchem_interfaces::job::correlated::energy_only(program, selected) {
            if hand_written.is_none() {
                if let Some(reason) = crate::qchem_interfaces::job::correlated::unsupported_job(program, method, job) {
                    return Err(reason.into());
                }
                crate::qchem_interfaces::job::correlated::validate_active_space(selected, &config.active_space, atoms, charge, multiplicity)?;
            }
            if program == QcProgram::PySCF {
                let generated = crate::qchem_interfaces::pyscf_run::panel_script_text(job, selected,
                    charge, multiplicity, config, excited, wavefunction, atoms, positions_angstrom);
                return run_pyscf(job, selected, workdir, atoms, positions_angstrom, charge, multiplicity,
                    config, excited, wavefunction, hand_written.or(Some(&generated)), cancel, child_slot);
            }
            if program == QcProgram::Behemoth {
                return correlated_job::run_behemoth(selected, binary, workdir, atoms, positions_angstrom,
                    charge, multiplicity, config, wavefunction, cancel, child_slot);
            }
        }
    }

    // DREIDING first, and before the method check: a force field has no level of
    // theory to choose, so `method` is rightly `None` for it and demanding one
    // would refuse the only backend that needs nothing chosen. It also runs in
    // this process, so none of the machinery below applies.
    if program == QcProgram::Dreiding {
        if let Some(t) = config.optimization.get(program) {
            let mut options = crate::qchem_interfaces::dreiding_run::optimization_options();
            options.energy_tol = t.energy;
            options.max_step = t.max_step;
            options.rms_step = t.rms_step;
            options.max_gradient = t.max_gradient;
            options.rms_gradient = t.rms_gradient;
            return dreiding_job::run_with_options(job, workdir, atoms, positions_angstrom, options, cancel);
        }
        return run_dreiding(job, workdir, atoms, positions_angstrom, cancel);
    }
    // Their backend selectors were synchronized from the selected method at
    // the entry point, so these runners can remain config-driven.
    if matches!(program, QcProgram::Xtb | QcProgram::Behemoth) {
        return run_xtb_family(
            program, job, binary, workdir, atoms, positions_angstrom, charge, multiplicity,
            config, wavefunction, cancel, child_slot,
        );
    }

    let method = method.ok_or_else(|| "Choose a method first.".to_string())?;

    match program {
        QcProgram::Orca => {}
        QcProgram::So3lr => {
            return so3lr_job::run(
                job, workdir, atoms, positions_angstrom, charge, multiplicity, config,
                hand_written, cancel, child_slot,
            );
        }
        QcProgram::Psi4 | QcProgram::Psi4Py => {
            return run_psi4(
                program, method, job, binary, workdir, atoms, positions_angstrom, charge,
                multiplicity, config, excited, wavefunction, hand_written, cancel, child_slot,
            );
        }
        QcProgram::SparrowPy => {
            return run_sparrow(
                job, workdir, atoms, positions_angstrom, charge, multiplicity, config,
                wavefunction, hand_written, cancel, child_slot,
            );
        }
        QcProgram::PySCF => {
            return run_pyscf(
                job, method, workdir, atoms, positions_angstrom, charge, multiplicity, config, excited,
                wavefunction, hand_written, cancel, child_slot,
            );
        }
        // Every program is handled above; this is only reached by a program
        // added to the list without a runner, which should say so plainly.
        _ => {
            return Err(format!(
                "{} has no runner in this panel yet.",
                program.label()
            ))
        }
    }

    let files = orca_run::job_files(workdir);
    // A hand-written input is sent exactly as it stands. Nothing is appended
    // and nothing is checked: the point of the editor is that it reaches
    // things no set of controls does, so second-guessing it would defeat it.
    let input = match hand_written {
        Some(text) => text.to_string(),
        None => orca_run::panel_input_text(
            job,
            method,
            charge,
            multiplicity,
            config,
            excited,
            &config.orca_extra,
            &orca_run::xyz_body(atoms, positions_angstrom),
        ),
    };
    orca_run::clear_previous_outputs(workdir)?;
    fs::write(&files.input, &input).map_err(|e| format!("Failed to write the ORCA input: {e}"))?;

    let stdout = fs::File::create(&files.output)
        .map_err(|e| format!("Failed to create the output file: {e}"))?;
    let stderr = fs::File::create(workdir.join("orca_job.err"))
        .map_err(|e| format!("Failed to create the error file: {e}"))?;

    let mut command = orca_run::run_command(binary, workdir);
    command.stdout(Stdio::from(stdout)).stderr(Stdio::from(stderr));

    let child = command
        .spawn()
        .map_err(|e| format!("Could not start ORCA: {e}"))?;
    *child_slot
        .lock()
        .map_err(|_| "Internal error: the run state was poisoned".to_string())? = Some(child);

    let status = loop {
        if cancel.load(Ordering::SeqCst) {
            if let Ok(mut guard) = child_slot.lock() {
                if let Some(mut child) = guard.take() {
                    let _ = child.kill();
                    let _ = child.wait();
                }
            }
            return Err("Cancelled.".to_string());
        }
        let finished = {
            let mut guard = child_slot
                .lock()
                .map_err(|_| "Internal error: the run state was poisoned".to_string())?;
            match guard.as_mut() {
                Some(child) => child
                    .try_wait()
                    .map_err(|e| format!("Failed while waiting for ORCA: {e}"))?,
                None => return Err("Cancelled.".to_string()),
            }
        };
        match finished {
            Some(status) => {
                if let Ok(mut guard) = child_slot.lock() {
                    *guard = None;
                }
                break status;
            }
            None => std::thread::sleep(POLL_INTERVAL),
        }
    };

    let log = fs::read_to_string(&files.output).unwrap_or_default();
    // ORCA can exit zero having failed, so its own output decides.
    orca_run::check_output(&log, status.success())?;

    // The optimisation path, translated into the one trajectory format every
    // consumer in Beavyr already reads. A job that claims a trajectory must
    // produce one; an old viewer must not turn a missing file into success.
    let trajectory_text = if job.produces_trajectory() {
        let text = fs::read_to_string(&files.trajectory)
            .or_else(|_| fs::read_to_string(&files.final_geometry))
            .map_err(|_| "ORCA wrote no optimized geometry".to_string())?;
        let converted = orca_run::trajectory_to_beavyr(&text);
        if converted.trim().is_empty() {
            return Err("ORCA returned an empty optimization trajectory.".into());
        }
        Some(converted)
    } else {
        None
    };

    let converged = if job.produces_trajectory() {
        Some(orca_run::parse_geometry_convergence(&log).ok_or_else(|| {
            "ORCA returned without a valid geometry-optimization convergence status.".to_string()
        })?)
    } else {
        None
    };
    let hessian_ready = !job.produces_trajectory() || converged == Some(true);
    let hessian_path = (job.produces_frequencies() && hessian_ready)
        .then(|| files.hessian.clone())
        .filter(|path| path.is_file());
    if job.produces_frequencies() && hessian_ready && hessian_path.is_none() {
        return Err(format!(
            "ORCA returned no Hessian (expected {}).",
            files.hessian.display()
        ));
    }

    // Anything worth keeping. A Hessian is offered as an adoption-ready result
    // only when any requested optimization explicitly converged; native output
    // remains available for diagnosing an unconverged combined job.
    let mut saveable: Vec<(&'static str, PathBuf)> = Vec::new();
    if matches!(job, JobType::Gradient) && files.engrad.is_file() {
        saveable.push(("Gradient (.engrad)", files.engrad.clone()));
    }
    if matches!(
        job,
        JobType::Hessian | JobType::Frequencies | JobType::OptimizeThenFrequencies
    ) && hessian_ready
        && files.hessian.is_file()
    {
        saveable.push(("Hessian (.hess)", files.hessian.clone()));
    }
    if job.produces_trajectory() && files.final_geometry.is_file() {
        saveable.push(("Final geometry (.xyz)", files.final_geometry.clone()));
    }
    saveable.push(("ORCA output (.out)", files.output.clone()));
    // The binary orbital file, which is what ORCA restarts from and what its
    // own tools read. Worth keeping even when no Molden was asked for.
    let gbw = workdir.join(format!("{}.gbw", crate::qchem_interfaces::orca_run::JOB_BASENAME));
    if gbw.is_file() {
        saveable.push(("ORCA orbitals (.gbw)", gbw));
    }

    // Molden, when asked for. ORCA writes none itself: its converter has to be
    // run afterwards on the binary orbital file, which is why this is a second
    // process rather than a flag on the first.
    let molden_path = if wavefunction {
        Some(crate::qchem_interfaces::orca_run::convert_to_molden(binary, workdir)
            .map_err(|e|format!("The calculation finished, but requested wavefunction export failed: {e}. Native files remain in {}",workdir.display()))?)
    } else {
        None
    };
    if let Some(path) = &molden_path {
        saveable.push(("Orbitals (Molden)", path.clone()));
    }

    Ok(QcRunOutput {
        scan: None,
        job,
        program,
        energetics: orca_run::parse_energetics(&log),
        scf: orca_run::parse_scf_iterations(&log),
        converged,
        molden_path,
        trajectory_text,
        // The directory has to survive while anything still has to be read or
        // copied out of it.
        kept_dir: (hessian_path.is_some() || !saveable.is_empty())
            .then(|| workdir.to_path_buf()),
        hessian_path,
        saveable,
        log,
    })
}

/// Runs a Sparrow job.
///
/// Sparrow computes an energy, a gradient and a Hessian, and nothing else. It
/// has no optimiser and no frequency analysis, so an optimisation here is
/// Beavyr's own optimiser calling the script once per step, and a frequency job
/// is Beavyr's own projection and eigensolver on the matrix Sparrow hands over.
#[allow(clippy::too_many_arguments)]
fn run_sparrow(
    job: JobType,
    workdir: &Path,
    atoms: &[String],
    positions_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    wavefunction: bool,
    hand_written: Option<&str>,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<QcRunOutput, String> {
    use crate::qchem_interfaces::sparrow_run;

    if matches!(job, JobType::TransitionState | JobType::Irc | JobType::TdDft) {
        return Err(format!(
            "Sparrow gives an energy, a gradient and a Hessian, and nothing else. It cannot do \
             {}. Use ORCA or Psi4 for that.",
            job.label()
        ));
    }

    let files = sparrow_run::job_files(workdir);

    // An optimisation is Beavyr's own, driven one gradient at a time, because
    // that is the only route Sparrow has.
    let mut trajectory_text = None;
    let mut geometry = positions_angstrom.to_vec();
    let mut converged = None;
    if job.produces_trajectory() {
        let (path, relaxed, did_converge) = optimise_with_beavyr(
            &files, workdir, atoms, &geometry, charge, multiplicity, config, cancel, child_slot,
        )?;
        converged = Some(did_converge);
        fs::write(workdir.join(crate::qchem_interfaces::behemoth::TRAJECTORY_FILE), &path)
            .map_err(|e| format!("Failed to write the trajectory: {e}"))?;
        trajectory_text = Some(path);
        geometry = relaxed;
    }

    // Never turn an unconverged combined job into a frequency calculation.
    // A single-point follow-up preserves a useful final energy without
    // claiming that the geometry is a minimum.
    let hessian_allowed = job != JobType::OptimizeThenFrequencies || converged == Some(true);
    let property_job = if job == JobType::Optimize {
        JobType::SinglePoint
    } else if job == JobType::OptimizeThenFrequencies {
        if hessian_allowed { JobType::Hessian } else { JobType::SinglePoint }
    } else {
        job
    };
    let mut log = run_sparrow_once(
        property_job, &files, workdir, atoms, &geometry, charge, multiplicity, config,
        wavefunction, hand_written, cancel, child_slot,
    )?;
    if job == JobType::OptimizeThenFrequencies && !hessian_allowed {
        log.push_str("\nFrequencies were skipped because optimization did not converge.");
    }

    let hessian_path = (job.produces_frequencies() && hessian_allowed)
        .then(|| files.hessian.clone())
        .filter(|path| path.is_file());

    let mut saveable: Vec<(&'static str, PathBuf)> = Vec::new();
    if files.gradient.is_file() {
        saveable.push(("Gradient (Turbomole $grad)", files.gradient.clone()));
    }
    if (job.produces_frequencies() || job == JobType::Hessian)
        && hessian_allowed
        && files.hessian.is_file()
    {
        saveable.push(("Hessian ($hessian)", files.hessian.clone()));
    }
    if workdir.join("sparrow.out").is_file() {
        saveable.push(("Sparrow output", workdir.join("sparrow.out")));
    }
    let molden_path = files.molden.is_file().then(|| files.molden.clone());
    if let Some(path) = &molden_path {
        saveable.push(("Orbitals (Molden)", path.clone()));
    }

    Ok(QcRunOutput {
        scan: None,
        molden_path,
        job,
        program: QcProgram::SparrowPy,
        energetics: Energetics {
            final_energy_hartree: sparrow_run::parse_energy(&log),
            ..Default::default()
        },
        // A semi-empirical calculator here reports no iteration history.
        scf: Vec::new(),
        converged,
        trajectory_text,
        kept_dir: (hessian_path.is_some() || !saveable.is_empty())
            .then(|| workdir.to_path_buf()),
        hessian_path,
        saveable,
        log,
    })
}

/// One Sparrow calculation at one geometry. Returns what it printed.
#[allow(clippy::too_many_arguments)]
fn run_sparrow_once(
    job: JobType,
    files: &crate::qchem_interfaces::sparrow_run::JobFiles,
    workdir: &Path,
    atoms: &[String],
    positions_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    wavefunction: bool,
    hand_written: Option<&str>,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<String, String> {
    use crate::qchem_interfaces::sparrow_run;

    fs::write(
        &files.geometry,
        sparrow_run::geometry_text(atoms, positions_angstrom),
    )
    .map_err(|e| format!("Failed to write the Sparrow geometry: {e}"))?;
    fs::write(
        &files.script,
        hand_written.map(str::to_string).unwrap_or_else(|| {
            sparrow_run::script_text(job, charge, multiplicity, config, wavefunction)
        }),
    )
    .map_err(|e| format!("Failed to write the Sparrow script: {e}"))?;

    let stdout = fs::File::create(workdir.join("sparrow.out"))
        .map_err(|e| format!("Failed to create the output file: {e}"))?;
    let stderr = fs::File::create(workdir.join("sparrow.err"))
        .map_err(|e| format!("Failed to create the error file: {e}"))?;
    let mut command = sparrow_run::run_command(workdir);
    command.stdout(Stdio::from(stdout)).stderr(Stdio::from(stderr));

    let status = spawn_and_wait(command, "Sparrow", cancel, child_slot)?;
    let log = fs::read_to_string(workdir.join("sparrow.out")).unwrap_or_default();
    if !status.success() {
        let stderr_text = fs::read_to_string(workdir.join("sparrow.err")).unwrap_or_default();
        return Err(format!(
            "Sparrow stopped: {}",
            sparrow_run::failure_detail(&stderr_text)
        ));
    }
    Ok(log)
}

/// Beavyr's own optimiser, driving Sparrow one gradient at a time.
///
/// Returns the trajectory, final geometry, and actual optimizer convergence.
#[allow(clippy::too_many_arguments)]
fn optimise_with_beavyr(
    files: &crate::qchem_interfaces::sparrow_run::JobFiles,
    workdir: &Path,
    atoms: &[String],
    start_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<(String, Vec<f64>, bool), String> {
    use crate::optimizer::minimum_cartesian::{
        minimize_cartesian, CartesianMinimumMethod, CartesianMinimumOptions,
    };
    use crate::optimizer::traits::Objective;
    use crate::qchem_interfaces::hessian_file::parse_turbomole_gradient;

    const BOHR_TO_ANGSTROM: f64 = 0.529_177_210_903;

    /// One Sparrow gradient call, presented as something the optimiser can use.
    struct SparrowObjective<'a> {
        files: &'a crate::qchem_interfaces::sparrow_run::JobFiles,
        workdir: &'a Path,
        atoms: &'a [String],
        charge: i32,
        multiplicity: i32,
        config: &'a MethodConfig,
        cancel: &'a AtomicBool,
        child_slot: &'a Mutex<Option<Child>>,
        /// Every geometry visited, with its energy, for the trajectory.
        frames: Vec<(Vec<f64>, f64)>,
    }

    impl SparrowObjective<'_> {
        fn evaluate(&mut self, x_bohr: &[f64]) -> anyhow::Result<(f64, Vec<f64>)> {
            let angstrom: Vec<f64> = x_bohr.iter().map(|c| c * BOHR_TO_ANGSTROM).collect();
            let log = run_sparrow_once(
                JobType::Gradient,
                self.files,
                self.workdir,
                self.atoms,
                &angstrom,
                self.charge,
                self.multiplicity,
                self.config,
                // Orbitals from an intermediate optimiser step are not wanted;
                // only the final geometry's, written by the call after the
                // optimisation finishes.
                false,
                // Each step is generated: a hand-written script would compute
                // the same geometry every time and the optimiser would never
                // move.
                None,
                self.cancel,
                self.child_slot,
            )
            .map_err(anyhow::Error::msg)?;
            let energy = crate::qchem_interfaces::sparrow_run::parse_energy(&log)
                .ok_or_else(|| anyhow::anyhow!("Sparrow printed no energy"))?;
            let text = fs::read_to_string(&self.files.gradient)
                .map_err(|e| anyhow::anyhow!("Sparrow wrote no gradient: {e}"))?;
            let gradient = parse_turbomole_gradient(&text, self.atoms.len())
                .map_err(anyhow::Error::msg)?;
            self.frames.push((x_bohr.to_vec(), energy));
            Ok((energy, gradient))
        }
    }

    impl Objective for SparrowObjective<'_> {
        fn energy(&mut self, x: &[f64]) -> anyhow::Result<f64> {
            Ok(self.evaluate(x)?.0)
        }

        fn gradient(&mut self, x: &[f64], grad: &mut [f64]) -> anyhow::Result<()> {
            let (_, g) = self.evaluate(x)?;
            grad.copy_from_slice(&g);
            Ok(())
        }

        fn energy_gradient(&mut self, x: &[f64], grad: &mut [f64]) -> anyhow::Result<f64> {
            let (energy, g) = self.evaluate(x)?;
            grad.copy_from_slice(&g);
            Ok(energy)
        }
    }

    let start_bohr: Vec<f64> = start_angstrom
        .iter()
        .map(|c| c / BOHR_TO_ANGSTROM)
        .collect();
    let mut objective = SparrowObjective {
        files,
        workdir,
        atoms,
        charge,
        multiplicity,
        config,
        cancel,
        child_slot,
        frames: Vec::new(),
    };
    let mut options = CartesianMinimumOptions {
        method: CartesianMinimumMethod::Bfgs,
        max_cycles: 300,
        // Quiet: this runs behind a panel, not in a terminal.
        verbosity: 0,
        ..CartesianMinimumOptions::default()
    };
    if let Some(t) = config.optimization.get(QcProgram::SparrowPy) {
        options.energy_tol = t.energy;
        options.max_step = t.max_step;
        options.rms_step = t.rms_step;
        options.max_gradient = t.max_gradient;
        options.rms_gradient = t.rms_gradient;
    }
    let result = minimize_cartesian(start_bohr, &mut objective, options)
        .map_err(|e| format!("Beavyr's optimizer stopped: {e}"))?;

    // The shared trajectory format, so the player and the energy plot need no
    // Sparrow branch.
    let mut text = String::new();
    for (index, (coords, energy)) in objective.frames.iter().enumerate() {
        text.push_str(&format!("{}\ncycle {} E = {energy:.10} Eh\n", atoms.len(), index + 1));
        for (atom, xyz) in atoms.iter().zip(coords.chunks_exact(3)) {
            text.push_str(&format!(
                "{atom:<3} {:18.10} {:18.10} {:18.10}\n",
                xyz[0] * BOHR_TO_ANGSTROM,
                xyz[1] * BOHR_TO_ANGSTROM,
                xyz[2] * BOHR_TO_ANGSTROM
            ));
        }
    }
    let relaxed: Vec<f64> = result.x.iter().map(|c| c * BOHR_TO_ANGSTROM).collect();
    Ok((text, relaxed, result.converged))
}

/// Runs a PySCF job, from a generated script.
///
/// Shaped like the Psi4 route: one script written, one process watched, the
/// results read from files in formats Beavyr already takes.
#[allow(clippy::too_many_arguments)]
fn run_pyscf(
    job: JobType,
    method: QcMethod,
    workdir: &Path,
    atoms: &[String],
    positions_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    excited: ExcitedStateOptions,
    wavefunction: bool,
    hand_written: Option<&str>,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<QcRunOutput, String> {
    use crate::qchem_interfaces::pyscf_run;

    // PySCF has no saddle-point search and no reaction-path follower. The
    // panel disables both, so reaching here would be a bug; it is said plainly
    // either way rather than quietly running something else.
    if matches!(job, JobType::TransitionState | JobType::Irc) {
        return Err(format!(
            "PySCF has no {}. Use ORCA or Psi4 for that.",
            job.label()
        ));
    }

    let files = pyscf_run::job_files(workdir);
    // A reused workdir must never donate a previous run's results to this one.
    // Remove every result artifact before launch, including artifacts the new
    // job did not request, so stale files cannot reappear in the saveable list.
    for path in [
        &files.trajectory,
        &files.geometry,
        &files.gradient,
        &files.hessian,
        &files.spectrum,
        &files.molden,
    ] {
        if let Err(error) = fs::remove_file(path) {
            if error.kind() != std::io::ErrorKind::NotFound {
                return Err(format!(
                    "Could not remove stale PySCF output {}: {error}",
                    path.display()
                ));
            }
        }
    }
    fs::write(
        &files.script,
        hand_written.map(str::to_string).unwrap_or_else(|| {
            pyscf_run::panel_script_text(
                job, method, charge, multiplicity, config, excited, wavefunction, atoms,
                positions_angstrom,
            )
        }),
    )
    .map_err(|e| format!("Failed to write the PySCF script: {e}"))?;

    let stdout = fs::File::create(workdir.join("pyscf.out"))
        .map_err(|e| format!("Failed to create the output file: {e}"))?;
    let stderr = fs::File::create(workdir.join("pyscf.err"))
        .map_err(|e| format!("Failed to create the error file: {e}"))?;
    let mut command = pyscf_run::run_command(workdir);
    command.stdout(Stdio::from(stdout)).stderr(Stdio::from(stderr));

    let status = spawn_and_wait(command, "PySCF", cancel, child_slot)?;
    let log = fs::read_to_string(workdir.join("pyscf.out")).unwrap_or_default();
    if !status.success() {
        let stderr_text = fs::read_to_string(workdir.join("pyscf.err")).unwrap_or_default();
        return Err(format!(
            "PySCF stopped: {}",
            pyscf_run::failure_detail(&stderr_text)
        ));
    }

    let converged = if job.produces_trajectory() {
        Some(pyscf_run::parse_geometry_convergence(&log).ok_or_else(|| {
            "PySCF returned without a valid geometry-optimization convergence status. The structure cannot be reported as converged.".to_string()
        })?)
    } else {
        None
    };
    if job.produces_frequencies() && converged == Some(false) {
        return Err(
            "PySCF geometry optimization did not converge; its Hessian and frequencies will not be returned or loaded."
                .into(),
        );
    }

    let energy = pyscf_run::parse_energy(&log)
        .ok_or_else(|| "PySCF returned no finite energy; the job cannot be reported as successful.".to_string())?;
    let trajectory_text = job
        .produces_trajectory()
        .then(|| {
            fs::read_to_string(&files.trajectory)
                .or_else(|_| fs::read_to_string(&files.geometry))
                .unwrap_or_default()
        })
        .filter(|text| !text.trim().is_empty());
    if job.produces_trajectory() && trajectory_text.is_none() {
        return Err("PySCF returned no optimization trajectory or final geometry.".into());
    }

    let require_file = |path: &Path, description: &str| -> Result<(), String> {
        let metadata = fs::metadata(path).map_err(|_| {
            format!("PySCF returned no {description} (expected {}).", path.display())
        })?;
        if metadata.len() == 0 {
            Err(format!("PySCF returned an empty {description} ({}).", path.display()))
        } else {
            Ok(())
        }
    };

    if job == JobType::Gradient {
        require_file(&files.gradient, "gradient")?;
        let text = fs::read_to_string(&files.gradient)
            .map_err(|error| format!("Could not read the PySCF gradient: {error}"))?;
        let gradient = crate::qchem_interfaces::hessian_file::parse_turbomole_gradient(
            &text,
            atoms.len(),
        )?;
        if gradient.iter().any(|value| !value.is_finite()) {
            return Err("PySCF returned a non-finite gradient.".into());
        }
    }

    if job == JobType::Hessian || job.produces_frequencies() {
        require_file(&files.hessian, "Hessian")?;
        let text = fs::read_to_string(&files.hessian)
            .map_err(|error| format!("Could not read the PySCF Hessian: {error}"))?;
        let hessian = crate::qchem_interfaces::hessian_file::parse_turbomole_hessian(
            &text,
            atoms.len(),
        )?;
        if hessian.iter().any(|value| !value.is_finite()) {
            return Err("PySCF returned a non-finite Hessian.".into());
        }
    }
    if job == JobType::TdDft {
        require_file(&files.spectrum, "excited-state spectrum")?;
    }
    if wavefunction {
        require_file(&files.molden, "Molden wavefunction")?;
    }

    let hessian_path = job.produces_frequencies().then(|| files.hessian.clone());
    let mut saveable: Vec<(&'static str, PathBuf)> = Vec::new();
    if job == JobType::Gradient {
        saveable.push(("Gradient (Turbomole $grad)", files.gradient.clone()));
    }
    if job == JobType::Hessian || job.produces_frequencies() {
        saveable.push(("Hessian ($hessian)", files.hessian.clone()));
    }
    if files.geometry.is_file() {
        saveable.push(("Final geometry (.xyz)", files.geometry.clone()));
    }
    if job == JobType::TdDft {
        saveable.push(("Excited states", files.spectrum.clone()));
    }
    if workdir.join("pyscf.out").is_file() {
        saveable.push(("PySCF output", workdir.join("pyscf.out")));
    }
    let molden_path = wavefunction.then(|| files.molden.clone());
    if let Some(path) = &molden_path {
        saveable.push(("Orbitals (Molden)", path.clone()));
    }

    Ok(QcRunOutput {
        scan: None,
        molden_path,
        job,
        program: QcProgram::PySCF,
        energetics: Energetics {
            final_energy_hartree: Some(energy),
            ..Default::default()
        },
        scf: Vec::new(),
        converged,
        trajectory_text,
        kept_dir: (hessian_path.is_some() || !saveable.is_empty())
            .then(|| workdir.to_path_buf()),
        hessian_path,
        saveable,
        log,
    })
}

/// Spawns a prepared command and waits for it, killing it if cancelled.
///
/// One copy for every backend that shells out from this panel: the polling,
/// the cancel check and the kill are identical, and three of them would drift.
fn spawn_and_wait(
    mut command: std::process::Command,
    label: &str,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<std::process::ExitStatus, String> {
    let child = command
        .spawn()
        .map_err(|e| format!("Could not start {label}: {e}"))?;
    *child_slot
        .lock()
        .map_err(|_| "Internal error: the run state was poisoned".to_string())? = Some(child);

    loop {
        if cancel.load(Ordering::SeqCst) {
            if let Ok(mut guard) = child_slot.lock() {
                if let Some(mut child) = guard.take() {
                    let _ = child.kill();
                    let _ = child.wait();
                }
            }
            return Err("Cancelled.".to_string());
        }
        let finished = {
            let mut guard = child_slot
                .lock()
                .map_err(|_| "Internal error: the run state was poisoned".to_string())?;
            match guard.as_mut() {
                Some(child) => child
                    .try_wait()
                    .map_err(|e| format!("Failed while waiting for {label}: {e}"))?,
                None => return Err("Cancelled.".to_string()),
            }
        };
        match finished {
            Some(status) => {
                if let Ok(mut guard) = child_slot.lock() {
                    *guard = None;
                }
                return Ok(status);
            }
            None => std::thread::sleep(POLL_INTERVAL),
        }
    }
}

/// Prepare xTB/Behemoth input without a round trip through Bevy's `Vec3/f32`.
/// Returns the real atoms, their coordinates in bohr, and the XYZ input text.
fn xtb_family_input_geometry(
    atoms: &[String],
    positions_angstrom: &[f64],
) -> Result<(Vec<String>, Vec<f64>, String), String> {
    use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;

    let (atoms, positions) =
        crate::calculation_geometry::real_coordinates(atoms, positions_angstrom)?;
    let input_xyz = crate::qchem_interfaces::xtb_optimize::write_xyz_string_f64(
        &atoms,
        &positions,
    )?;
    let coords_bohr = positions
        .iter()
        .map(|value| value / BOHR_TO_ANGSTROM)
        .collect();
    Ok((atoms, coords_bohr, input_xyz))
}

/// The last frame of a multi-frame XYZ, as its own single-frame XYZ.
/// Runs an xTB or Behemoth job.
///
/// Both have long had their own optimiser, Hessian and gradient code in
/// Beavyr, written for the panels that used to run them. This drives that same
/// code, so a job here is the same calculation it always was: the optimiser's
/// run, the Hessian runner's matrix, and the gradient module's energy.
#[allow(clippy::too_many_arguments)]
fn run_xtb_family(
    program: QcProgram,
    job: JobType,
    binary: &Path,
    workdir: &Path,
    atoms: &[String],
    positions_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    wavefunction: bool,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<QcRunOutput, String> {
    use crate::qchem_interfaces::{gradient, xtb_freq, xtb_optimize};

    if matches!(job, JobType::TransitionState | JobType::Irc | JobType::TdDft) {
        return Err(format!("{} cannot do {} from this panel.", program.label(), job.label()));
    }

    let (kept_atoms, coords_bohr, input_xyz) =
        xtb_family_input_geometry(atoms, positions_angstrom)?;
    let uhf = (multiplicity - 1).max(0);

    let mut log = String::new();
    let mut final_energy = None;
    let mut trajectory_text = None;
    let mut saveable: Vec<(&'static str, PathBuf)> = Vec::new();

    // One energy, with its gradient: the gradient module's own run.
    if matches!(job, JobType::SinglePoint | JobType::Gradient) {
        let dir = workdir.join("energy");
        gradient::prepare(program, &dir, &kept_atoms, &coords_bohr, charge, multiplicity, config)?;
        let mut command = gradient::command(program, binary, &dir, charge, multiplicity, config)?;
        if wavefunction {wavefunction_output::request(&mut command,program);}
        let stdout_path = dir.join("program.stdout");
        let stdout = fs::File::create(&stdout_path)
            .map_err(|e| format!("Failed to create the output file: {e}"))?;
        let stderr = fs::File::create(dir.join("program.stderr"))
            .map_err(|e| format!("Failed to create the error file: {e}"))?;
        command.stdout(Stdio::from(stdout)).stderr(Stdio::from(stderr));
        let status = spawn_and_wait(command, program.label(), cancel, child_slot)?;
        log = fs::read_to_string(&stdout_path).unwrap_or_default();
        if !status.success() {
            return Err(format!(
                "{} stopped with an error ({status}). The run directory {} has its output.",
                program.label(),
                dir.display()
            ));
        }
        let (energy, _gradient) = gradient::read(program, &dir, kept_atoms.len(), &log)?;
        final_energy = Some(energy);
        if job == JobType::Gradient {
            let path = gradient::gradient_path(program, &dir);
            if path.is_file() {
                saveable.push(("Gradient ($grad)", path));
            }
        }
    }

    // An optimisation: the optimiser's own run, its path translated into
    // Beavyr's trajectory format so the player and the energy plot read it.
    let mut converged = None;
    if job.produces_trajectory() {
        let output = xtb_optimize::run_optimize_cancellable(
            program,
            binary,
            &workdir.join("opt"),
            &input_xyz,
            charge,
            uhf,
            multiplicity,
            config,
            cancel,
            child_slot,
        )?;
        let status = match program {
            QcProgram::Xtb => xtb_optimize::parse_geometry_convergence(&output.log),
            QcProgram::Behemoth => {
                crate::qchem_interfaces::behemoth::parse_geometry_convergence(&output.log)
            }
            _ => None,
        }
        .ok_or_else(|| {
            format!(
                "{} optimization ended without an explicit, valid convergence status; no follow-up calculation was started.",
                program.label()
            )
        })?;
        converged = Some(status);
        final_energy = output.final_energy_hartree;
        log = output.log;
        trajectory_text = Some(beavyr_trajectory(
            &output.trajectory_text,
            &output
                .energy_history
                .iter()
                .map(|point| point.energy_hartree)
                .collect::<Vec<_>>(),
        ));
        if job == JobType::OptimizeThenFrequencies && !status {
            log.push_str("\nFrequencies were skipped because optimization did not converge.");
        }
    }

    // The Hessian, at whichever geometry we ended up with, written as a bare
    // `$hessian` matrix like every other backend's.
    let hessian_allowed = job != JobType::OptimizeThenFrequencies || converged == Some(true);
    let hessian_path = if (job.produces_frequencies() || job == JobType::Hessian) && hessian_allowed {
        let geometry = trajectory_text
            .as_deref()
            .and_then(last_frame_xyz)
            .unwrap_or_else(|| input_xyz.clone());
        let (symbols, _coords) = crate::calculation_geometry::real_xyz_input(&geometry)?;
        let raw = xtb_freq::run_hess_cancellable(
            program,
            binary,
            &workdir.join("hess"),
            &geometry,
            &symbols,
            charge,
            uhf,
            multiplicity,
            false,
            config,
            cancel,
            child_slot,
        )?;
        if log.is_empty() {
            log = fs::read_to_string(workdir.join("hess").join("xtb.stdout")).unwrap_or_default();
        }
        let mut text = String::from("$hessian\n");
        for row in raw.hessian.rows() {
            for value in row {
                text.push_str(&format!(" {value:22.14e}"));
            }
            text.push('\n');
        }
        text.push_str("$end\n");
        let path = workdir.join("hessian.txt");
        fs::write(&path, text).map_err(|e| format!("Failed to write the Hessian: {e}"))?;
        saveable.push(("Hessian ($hessian)", path.clone()));
        Some(path)
    } else {
        None
    };

    let molden_path=if wavefunction {
        let path=if matches!(job,JobType::SinglePoint|JobType::Gradient){wavefunction_output::produced(program,&workdir.join("energy"))?}
        else{let geometry=trajectory_text.as_deref().and_then(last_frame_xyz).unwrap_or_else(||input_xyz.clone());wavefunction_output::final_xtb_family(program,binary,workdir,&geometry,charge,multiplicity,config,cancel,child_slot)?};
        saveable.push(("Orbitals (Molden)",path.clone()));Some(path)
    }else{None};
    Ok(QcRunOutput {
        scan: None,
        molden_path,
        job,
        program,
        log,
        energetics: Energetics {
            final_energy_hartree: final_energy,
            ..Default::default()
        },
        scf: Vec::new(),
        converged,
        trajectory_text,
        kept_dir: (hessian_path.is_some() || !saveable.is_empty())
            .then(|| workdir.to_path_buf()),
        hessian_path: job.produces_frequencies().then(|| hessian_path.clone()).flatten(),
        saveable,
    })
}

/// A multi-frame XYZ with each frame's comment rewritten as
/// `cycle <n> E = <value> Eh`, the one format the trajectory player and the
/// energy plot both read.
///
/// xTB writes its own comments (` energy: -5.07 gnorm: ...`), which nothing in
/// the panel's reader understands, so an optimisation's energy plot came out
/// empty. The energies are taken from the optimiser's own history where it
/// has one for the frame, and from the comment's `energy:` otherwise. A frame
/// already in Beavyr's format is left alone.
fn beavyr_trajectory(text: &str, energies: &[f64]) -> String {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = String::new();
    let mut index = 0;
    let mut frame = 0;
    while index < lines.len() {
        let Ok(natoms) = lines[index].trim().parse::<usize>() else {
            index += 1;
            continue;
        };
        // A frame is the count line, a comment, then one line per atom; a
        // truncated last frame is dropped rather than written short.
        if index + natoms + 2 > lines.len() {
            break;
        }
        let comment = lines.get(index + 1).copied().unwrap_or("");
        let energy = energies.get(frame).copied().or_else(|| {
            let after = comment.split("energy:").nth(1)?;
            after.split_whitespace().next()?.parse::<f64>().ok()
        });
        out.push_str(&format!("{natoms}\n"));
        match energy {
            _ if comment.trim_start().starts_with("cycle") => {
                out.push_str(comment);
            }
            Some(value) => out.push_str(&format!("cycle {} E = {value:.12} Eh", frame + 1)),
            None => out.push_str(comment),
        }
        out.push('\n');
        for line in lines.iter().skip(index + 2).take(natoms) {
            out.push_str(line);
            out.push('\n');
        }
        index += natoms + 2;
        frame += 1;
    }
    out
}

pub(super) fn last_frame_xyz(trajectory: &str) -> Option<String> {
    let lines: Vec<&str> = trajectory.lines().collect();
    let natoms: usize = lines.first()?.trim().parse().ok()?;
    // Frames are the count line, a comment, then one line per atom.
    let per_frame = natoms + 2;
    let frames = lines.len() / per_frame;
    if frames == 0 {
        return None;
    }
    let start = (frames - 1) * per_frame;
    Some(format!("{}\n", lines[start..start + per_frame].join("\n")))
}

/// Runs a Psi4 job, by whichever of its two routes was chosen.
///
/// The two differ only in what file is written and what is launched; everything
/// read back afterwards is the same, because the generated body is the same.
#[allow(clippy::too_many_arguments)]
fn run_psi4(
    program: QcProgram,
    method: QcMethod,
    job: JobType,
    binary: &Path,
    workdir: &Path,
    atoms: &[String],
    positions_angstrom: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    excited: ExcitedStateOptions,
    wavefunction: bool,
    hand_written: Option<&str>,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<QcRunOutput, String> {
    use crate::qchem_interfaces::psi4_run::{self, Route};

    let files = psi4_run::job_files(workdir);
    let route = crate::qchem_interfaces::xtb_optimize::psi4_route(program);
    // Sent exactly as written when the user wrote it.
    let (path, text) = match route {
        Route::Executable => (
            files.input.clone(),
            hand_written.map(str::to_string).unwrap_or_else(|| {
                psi4_run::input_text(
                    job, method, charge, multiplicity, config, excited, wavefunction, atoms,
                    positions_angstrom,
                )
            }),
        ),
        Route::Python => (
            files.script.clone(),
            hand_written.map(str::to_string).unwrap_or_else(|| {
                psi4_run::script_text(
                    job, method, charge, multiplicity, config, excited, wavefunction, atoms,
                    positions_angstrom,
                )
            }),
        ),
    };
    // A reused workdir must not donate a previous run's trajectory, Hessian,
    // or termination output to this submission.
    psi4_run::clear_previous_outputs(workdir)?;
    fs::write(&path, text).map_err(|e| format!("Failed to write the Psi4 job: {e}"))?;

    let stderr = fs::File::create(workdir.join("psi4.err"))
        .map_err(|e| format!("Failed to create the error file: {e}"))?;
    let mut command = psi4_run::run_command(route, binary, workdir, config.nproc);
    command.stderr(Stdio::from(stderr));
    // The executable writes Psi4's native output file but OptKing and Python
    // print status to stdout. Capture both routes so no convergence evidence is
    // lost merely because of the selected launcher.
    let stdout = fs::File::create(workdir.join("psi4.stdout"))
        .map_err(|e| format!("Failed to create the output file: {e}"))?;
    command.stdout(Stdio::from(stdout));

    let child = command
        .spawn()
        .map_err(|e| format!("Could not start Psi4: {e}"))?;
    *child_slot
        .lock()
        .map_err(|_| "Internal error: the run state was poisoned".to_string())? = Some(child);

    let status = loop {
        if cancel.load(Ordering::SeqCst) {
            if let Ok(mut guard) = child_slot.lock() {
                if let Some(mut child) = guard.take() {
                    let _ = child.kill();
                    let _ = child.wait();
                }
            }
            return Err("Cancelled.".to_string());
        }
        let finished = {
            let mut guard = child_slot
                .lock()
                .map_err(|_| "Internal error: the run state was poisoned".to_string())?;
            match guard.as_mut() {
                Some(child) => child
                    .try_wait()
                    .map_err(|e| format!("Failed while waiting for Psi4: {e}"))?,
                None => return Err("Cancelled.".to_string()),
            }
        };
        match finished {
            Some(status) => {
                if let Ok(mut guard) = child_slot.lock() {
                    *guard = None;
                }
                break status;
            }
            None => std::thread::sleep(POLL_INTERVAL),
        }
    };

    let log = psi4_run::captured_output(
        workdir,
        &workdir.join("psi4.stdout"),
        &workdir.join("psi4.err"),
    );
    if let Err(error) = psi4_run::check_output(route, &log, status.success()) {
        let stderr_text = fs::read_to_string(workdir.join("psi4.err")).unwrap_or_default();
        let detail = psi4_run::failure_detail(&stderr_text, &log);
        return Err(format!("Psi4 stopped: {error}; {detail}"));
    }

    let converged = if job.produces_trajectory() {
        Some(psi4_run::parse_geometry_convergence(&log).ok_or_else(|| {
            "Psi4 returned without a valid geometry-optimization convergence status. The structure cannot be reported as converged.".to_string()
        })?)
    } else {
        None
    };
    if job.produces_trajectory() && job.produces_frequencies() && converged != Some(true) {
        return Err(
            "Psi4 geometry optimization did not converge; its Hessian and frequencies will not be returned or loaded."
                .into(),
        );
    }
    let hessian_ready = !job.produces_trajectory() || converged == Some(true);

    let trajectory_text = job
        .produces_trajectory()
        .then(|| {
            fs::read_to_string(&files.trajectory)
                .or_else(|_| fs::read_to_string(&files.geometry))
                .unwrap_or_default()
        })
        .filter(|text| !text.trim().is_empty());
    if job.produces_trajectory() && trajectory_text.is_none() {
        return Err("Psi4 returned no optimization trajectory or final geometry.".into());
    }
    let hessian_path = (job.produces_frequencies() && hessian_ready)
        .then(|| files.hessian.clone())
        .filter(|path| path.is_file());
    if job.produces_frequencies() && hessian_ready && hessian_path.is_none() {
        return Err(format!(
            "Psi4 returned no Hessian (expected {}).",
            files.hessian.display()
        ));
    }

    let mut saveable: Vec<(&'static str, PathBuf)> = Vec::new();
    if files.gradient.is_file() {
        saveable.push(("Gradient (Turbomole $grad)", files.gradient.clone()));
    }
    if job.produces_frequencies() && hessian_ready && files.hessian.is_file() {
        saveable.push(("Hessian ($hessian)", files.hessian.clone()));
    }
    if files.geometry.is_file() {
        saveable.push(("Final geometry (.xyz)", files.geometry.clone()));
    }
    if files.spectrum.is_file() {
        saveable.push(("Excited states", files.spectrum.clone()));
    }
    if files.output.is_file() {
        saveable.push(("Psi4 output", files.output.clone()));
    }
    let molden_path = files.molden.is_file().then(|| files.molden.clone());
    if let Some(path) = &molden_path {
        saveable.push(("Orbitals (Molden)", path.clone()));
    }

    Ok(QcRunOutput {
        scan: None,
        molden_path,
        job,
        program,
        energetics: Energetics {
            final_energy_hartree: psi4_run::parse_energy(&log),
            ..Default::default()
        },
        // Psi4's iteration table has a layout of its own; the energy and the
        // files are what this panel shows for it rather than a half-read table.
        scf: Vec::new(),
        converged,
        trajectory_text,
        kept_dir: (hessian_path.is_some() || !saveable.is_empty())
            .then(|| workdir.to_path_buf()),
        hessian_path,
        saveable,
        log,
    })
}

#[cfg(test)]
mod tests {

    #[test]
    fn xtb_family_input_preserves_f64_precision() {
        use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;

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
        assert!((positions[0] - positions[0] as f32 as f64).abs() > 1.0e-8);

        let (kept_atoms, coords_bohr, input_xyz) =
            xtb_family_input_geometry(&atoms, &positions).unwrap();
        assert_eq!(kept_atoms, ["H", "H"]);
        let expected = [positions[0..3].to_vec(), positions[6..9].to_vec()].concat();
        let (count, parsed_atoms, parsed) = crate::molecule::parse_xyz_angstrom(&input_xyz);
        assert_eq!(count, 2);
        assert_eq!(parsed_atoms, kept_atoms);
        for (actual, expected) in parsed.iter().flatten().zip(expected.iter()) {
            assert!((actual - expected).abs() < 6.0e-13);
        }
        for (actual, expected) in coords_bohr.iter().zip(expected.iter()) {
            assert!((actual * BOHR_TO_ANGSTROM - expected).abs() < 6.0e-13);
        }
    }

    /// Reported: xTB could not be run from this panel at all. It was sent to
    /// "not wired into this panel yet -- use the Geometry Optimization panel",
    /// and that panel no longer exists. A run now reaches xTB itself: with an
    /// executable that is not there, the failure is starting xTB, not being
    /// turned away.
    #[test]
    fn xtb_is_dispatched_rather_than_turned_away() {
        let dir = std::env::temp_dir().join("beavyr_xtb_dispatch_test");
        let _ = fs::remove_dir_all(&dir);
        let cancel = AtomicBool::new(false);
        let child = Mutex::new(None);
        for job in [JobType::SinglePoint, JobType::Optimize, JobType::Frequencies] {
            let result = run_cancellable(
                QcProgram::Xtb,
                None,
                job,
                Path::new("/nonexistent/beavyr-test/xtb"),
                &dir,
                &["O".to_string(), "H".to_string(), "H".to_string()],
                &[0.0, 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0],
                0,
                1,
                &MethodConfig::default(),
                ExcitedStateOptions::default(),
                false,
                None,
                &cancel,
                &child,
            );
            let error = result.err().unwrap_or_default();
            assert!(
                !error.contains("not wired") && !error.contains("no runner"),
                "{job:?}: {error}"
            );
            assert!(!error.is_empty(), "{job:?}: a missing executable must be an error");
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn invalid_generated_methods_are_rejected_before_process_start() {
        let dir = std::env::temp_dir().join(format!("beavyr-invalid-method-{}", std::process::id()));
        let atoms = vec!["H".to_string(), "H".to_string()];
        let positions = [0.0, 0.0, 0.0, 0.0, 0.0, 0.74];
        for (program, method, functional, expected) in [
            (QcProgram::Orca, QcMethod::Gfn1, "b3lyp", "supported"),
            (QcProgram::Xtb, QcMethod::Hf, "b3lyp", "supported"),
            (QcProgram::PySCF, QcMethod::Dft, "hf", "density functional"),
        ] {
            let config = MethodConfig {
                functional: functional.into(),
                ..Default::default()
            };
            let error = run_cancellable(
                program,
                Some(method),
                JobType::SinglePoint,
                Path::new("/nonexistent/beavyr-invalid-method"),
                &dir,
                &atoms,
                &positions,
                0,
                1,
                &config,
                ExcitedStateOptions::default(),
                false,
                None,
                &AtomicBool::new(false),
                &Mutex::new(None),
            )
            .err()
            .expect("invalid generated dispatch must fail");
            assert!(error.contains(expected), "{program:?}/{method:?}: {error}");
        }

        let error = run_cancellable(
            QcProgram::Orca,
            Some(QcMethod::Dft),
            JobType::Scan,
            Path::new("/nonexistent/beavyr-invalid-method"),
            &dir,
            &atoms,
            &positions,
            0,
            1,
            &MethodConfig::default(),
            ExcitedStateOptions::default(),
            false,
            Some("hand-written input that must not be discarded"),
            &AtomicBool::new(false),
            &Mutex::new(None),
        )
        .err()
        .expect("multi-input custom dispatch must fail");
        assert!(error.contains("multi-geometry"), "{error}");
        let _ = fs::remove_dir_all(&dir);
    }

    /// xTB's own trajectory comments (` energy: ... gnorm: ...`) mean nothing
    /// to the energy plot, which reads `cycle <n> E = <v> Eh`. Rewritten, the
    /// energies come through -- from the optimiser's history where it has
    /// one, from the comment where it does not.
    #[test]
    fn xtb_trajectory_comments_are_rewritten_for_the_energy_plot() {
        let xtbopt = "\
3
 energy: -5.070000000000 gnorm: 0.020000000000 xtb: 6.5.1
O 0.0 0.0 0.0
H 0.96 0.0 0.0
H -0.24 0.93 0.0
3
 energy: -5.080000000000 gnorm: 0.001000000000 xtb: 6.5.1
O 0.0 0.0 0.0
H 0.95 0.0 0.0
H -0.24 0.92 0.0
";
        let from_history = beavyr_trajectory(xtbopt, &[-5.07, -5.08]);
        let energies = crate::qchem_interfaces::behemoth::parse_trajectory_energies(&from_history);
        assert_eq!(energies, vec![-5.07, -5.08]);

        let from_comments = beavyr_trajectory(xtbopt, &[]);
        let energies = crate::qchem_interfaces::behemoth::parse_trajectory_energies(&from_comments);
        assert_eq!(energies, vec![-5.07, -5.08]);

        // Geometry untouched, frame count unchanged.
        assert_eq!(from_history.lines().count(), xtbopt.lines().count());
        assert!(from_history.contains("H 0.95 0.0 0.0"));
    }

    use super::*;

    /// A force field has no level of theory to choose, so its method is rightly
    /// `None`. Demanding one refused the single backend that needs nothing
    /// chosen, with a message about xTB that had nothing to do with it.
    #[test]
    fn dreiding_runs_without_a_method() {
        let dir = std::env::temp_dir().join(format!("beavyr_dreiding_panel_{}", std::process::id()));
        let _ = fs::create_dir_all(&dir);

        let atoms: Vec<String> = ["O", "H", "H"].iter().map(|s| s.to_string()).collect();
        let water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692];

        let result = run_cancellable(
            QcProgram::Dreiding,
            // The panel passes `None` here, because `methods_for(Dreiding)` is
            // empty. That must not be an error.
            None,
            JobType::Optimize,
            Path::new(""),
            &dir,
            &atoms,
            &water,
            0,
            1,
            &MethodConfig::default(),
            ExcitedStateOptions::default(),
            // A force field has no orbitals to write.
            false,
            // Built from the controls, not written by hand.
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        );

        match result {
            Ok(output) => {
                assert_eq!(output.program, QcProgram::Dreiding);
                assert!(
                    output.trajectory_text.is_some(),
                    "an optimisation should produce a path"
                );
            }
            Err(err) => {
                assert!(
                    !err.contains("Choose a method"),
                    "a force field needs no method: {err}"
                );
                // Perceiving water's atom types can legitimately fail on a
                // structure the force field does not understand; what must not
                // happen is being refused for want of a method.
            }
        }

        let _ = fs::remove_dir_all(&dir);
    }

    /// The jobs a force field genuinely cannot do are refused by name, not by
    /// being quietly run as something else.
    #[test]
    fn dreiding_refuses_what_a_force_field_cannot_do() {
        let dir = std::env::temp_dir().join(format!("beavyr_dreiding_no_{}", std::process::id()));
        let atoms: Vec<String> = vec!["O".to_string()];
        for job in [JobType::TransitionState, JobType::Irc, JobType::TdDft] {
            let err = match run_dreiding(
                job,
                &dir,
                &atoms,
                &[0.0, 0.0, 0.0],
                &AtomicBool::new(false),
            ) {
                Err(err) => err,
                Ok(_) => panic!("a force field cannot do {}", job.label()),
            };
            assert!(err.contains("force field"), "{err}");
            assert!(err.contains(job.label()), "{err}");
        }
    }

    /// The last frame of a trajectory is what a follow-on Hessian is taken at.
    #[test]
    fn the_last_frame_is_taken_from_a_trajectory() {
        let trajectory = concat!(
            "3\ncycle 1 E = -1.0 Eh\nO 0 0 0\nH 0 0 1\nH 0 1 0\n",
            "3\ncycle 2 E = -2.0 Eh\nO 0 0 9\nH 0 0 8\nH 0 8 0\n"
        );
        let last = last_frame_xyz(trajectory).expect("two frames are here");
        assert!(last.contains("cycle 2"), "{last}");
        assert!(last.contains("O 0 0 9"), "{last}");
        assert!(!last.contains("cycle 1"), "{last}");
        assert_eq!(last.lines().count(), 5, "count, comment, three atoms");
        assert!(last_frame_xyz("").is_none());
    }

    #[cfg(unix)]
    fn fake_backend(directory: &Path) -> PathBuf {
        use std::os::unix::fs::PermissionsExt;
        fs::create_dir_all(directory).unwrap();
        let binary = directory.join("fake backend");
        fs::write(
            &binary,
            "#!/bin/sh\nprintf '%s\\n' \"$@\" > argv.txt\nexit 1\n",
        )
        .unwrap();
        fs::set_permissions(&binary, fs::Permissions::from_mode(0o700)).unwrap();
        binary
    }

    #[cfg(unix)]
    fn fake_nonconverged_optimizer(directory: &Path, program: QcProgram) -> PathBuf {
        use std::os::unix::fs::PermissionsExt;
        fs::create_dir_all(directory).unwrap();
        let binary = directory.join("fake optimizer");
        let (trajectory_file, trajectory, status) = match program {
            QcProgram::Behemoth => (
                "optimization_trajectory.xyz",
                "1\ncycle 1 E = -1.0 Eh\nH 0 0 0\n",
                "converged : false\nE(final) : -1.0 Eh",
            ),
            QcProgram::Xtb => (
                "xtbopt.log",
                "1\nenergy: -1.0\nH 0 0 0\n",
                "*** FAILED TO CONVERGE GEOMETRY OPTIMIZATION IN 1 ITERATIONS ***",
            ),
            _ => panic!("this fake is only for xTB and Behemoth"),
        };
        let script = format!(
            "#!/bin/sh\ncase \" $* \" in\n *\" --opt \"*)\ncat > {trajectory_file} <<'EOF'\n{trajectory}EOF\nprintf '%s\\n' '{status}'\n;;\n *\" --hessian \"*|*\" --hess \"*)\ntouch hessian_called\nexit 97\n;;\nesac\n"
        );
        fs::write(&binary, script).unwrap();
        fs::set_permissions(&binary, fs::Permissions::from_mode(0o700)).unwrap();
        binary
    }

    #[cfg(unix)]
    #[test]
    fn unconverged_direct_optimization_never_launches_a_hessian() {
        for program in [QcProgram::Xtb, QcProgram::Behemoth] {
            let root = std::env::temp_dir().join(format!(
                "beavyr-nonconverged-{program:?}-{}",
                std::process::id()
            ));
            let _ = fs::remove_dir_all(&root);
            let binary = fake_nonconverged_optimizer(&root, program);
            let method = if program == QcProgram::Xtb {
                QcMethod::Gfn2
            } else {
                QcMethod::Tasi
            };
            let output = run_cancellable(
                program,
                Some(method),
                JobType::OptimizeThenFrequencies,
                &binary,
                &root,
                &["H".to_string()],
                &[0.0, 0.0, 0.0],
                0,
                1,
                &MethodConfig::default(),
                ExcitedStateOptions::default(),
                false,
                None,
                &AtomicBool::new(false),
                &Mutex::new(None),
            )
            .unwrap_or_else(|error| panic!("{program:?}: {error}"));
            assert_eq!(output.converged, Some(false), "{program:?}");
            assert!(output.hessian_path.is_none(), "{program:?}");
            assert!(!output.saveable.iter().any(|(name, _)| name.contains("Hessian")));
            assert!(output.log.contains("Frequencies were skipped"));
            assert!(!root.join("opt/hessian_called").exists(), "{program:?}");
            assert!(!root.join("hess/hessian_called").exists(), "{program:?}");
            let _ = fs::remove_dir_all(&root);
        }
    }

    #[cfg(unix)]
    fn captured_method_args(
        program: QcProgram,
        method: QcMethod,
        config: &MethodConfig,
        multiplicity: i32,
        workdir: &Path,
        binary: &Path,
    ) -> Vec<String> {
        fs::create_dir_all(workdir).unwrap();
        let atoms: Vec<String> = ["O", "H", "H"].iter().map(|s| s.to_string()).collect();
        let positions = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692];
        let result = run_cancellable(
            program,
            Some(method),
            JobType::SinglePoint,
            binary,
            workdir,
            &atoms,
            &positions,
            0,
            multiplicity,
            config,
            ExcitedStateOptions::default(),
            false,
            None,
            &AtomicBool::new(false),
            &Mutex::new(None),
        );
        assert!(result.is_err(), "the fake backend must exit unsuccessfully");
        fs::read_to_string(workdir.join("energy").join("argv.txt"))
            .unwrap_or_else(|error| panic!("no argv captured for {program:?}/{method:?}: {error}"))
            .lines()
            .map(str::to_string)
            .collect()
    }

    #[cfg(unix)]
    #[test]
    fn direct_xtb_uses_the_selected_method_not_the_stale_config() {
        let root = std::env::temp_dir().join(format!("beavyr-xtb-method-args-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let binary = fake_backend(&root);
        for (method, expected, forbidden) in [
            (QcMethod::Gfn1, "1", "2"),
            (QcMethod::Gfn2, "2", "1"),
        ] {
            let config = MethodConfig {
                xtb: crate::qchem_interfaces::method::XtbMethod::GfnFf,
                ..Default::default()
            };
            let args = captured_method_args(
                QcProgram::Xtb,
                method,
                &config,
                1,
                &root.join(format!("{method:?}")),
                &binary,
            );
            assert!(args.windows(2).any(|pair| pair == ["--gfn", expected]), "{args:?}");
            assert!(!args.windows(2).any(|pair| pair == ["--gfn", forbidden]), "{args:?}");
        }
        let config = MethodConfig {
            xtb: crate::qchem_interfaces::method::XtbMethod::Gfn2,
            ..Default::default()
        };
        let args = captured_method_args(
            QcProgram::Xtb,
            QcMethod::GfnFf,
            &config,
            1,
            &root.join("gfnff"),
            &binary,
        );
        assert!(args.iter().any(|arg| arg == "--gfnff"), "{args:?}");
        assert!(!args.iter().any(|arg| arg == "--gfn"), "{args:?}");
        let _ = fs::remove_dir_all(&root);
    }

    #[cfg(unix)]
    #[test]
    fn direct_behemoth_uses_the_selected_method_not_the_stale_config() {
        let root = std::env::temp_dir().join(format!("beavyr-behemoth-method-args-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let binary = fake_backend(&root);
        for (method, multiplicity, expected) in [
            (QcMethod::Hf, 1, "hf"),
            (QcMethod::Hf, 2, "uhf"),
            (QcMethod::Dft, 1, "rks"),
            (QcMethod::Dft, 2, "uks"),
            (QcMethod::Mp2, 1, "mp2"),
            (QcMethod::RiMp2, 1, "ri-mp2"),
            (QcMethod::Tasi, 1, "tasi"),
            (QcMethod::Gfn1, 1, "xtb"),
        ] {
            let config = MethodConfig {
                behemoth: if method == QcMethod::Dft {
                    crate::qchem_interfaces::method::BehemothMethod::Hf
                } else {
                    crate::qchem_interfaces::method::BehemothMethod::Dft
                },
                functional: "b3lyp".into(),
                ..Default::default()
            };
            let args = captured_method_args(
                QcProgram::Behemoth,
                method,
                &config,
                multiplicity,
                &root.join(format!("{method:?}-{multiplicity}")),
                &binary,
            );
            assert!(args.windows(2).any(|pair| pair == ["--method", expected]), "{method:?}: {args:?}");
            if method == QcMethod::Dft {
                assert!(args.windows(2).any(|pair| pair == ["--functional", "b3lyp"]), "{args:?}");
            } else {
                assert!(!args.iter().any(|arg| arg == "--functional"), "{method:?}: {args:?}");
            }
        }
        let _ = fs::remove_dir_all(&root);
    }
}

/// Analyze a calculation Hessian without touching the live vibration state.
/// The caller commits the returned panel/task only together with the viewer
/// geometry; an error leaves the previous result and displayed structure alone.
fn stage_calculation_hessian(
    path: &Path,
    atoms: &[String],
    coords_angstrom: &[f64],
    multiplicity: i32,
    panel: &crate::qchem_interfaces::xtb_freq::XtbFreqPanelState,
) -> Result<
    (
        crate::qchem_interfaces::xtb_freq::XtbFreqPanelState,
        crate::qchem_interfaces::xtb_freq::XtbFrequencyTask,
    ),
    String,
> {
    let mut staged_panel = panel.clone();
    let mut staged_task = crate::qchem_interfaces::xtb_freq::XtbFrequencyTask::default();
    if crate::qchem_interfaces::xtb_freq::load_calculation_hessian(
        path,
        atoms,
        coords_angstrom,
        multiplicity,
        &mut staged_panel,
        &mut staged_task,
    ) {
        Ok((staged_panel, staged_task))
    } else {
        Err(staged_task.last_message.clone().unwrap_or_else(|| {
            "The calculation Hessian could not be analyzed.".to_string()
        }))
    }
}

/// Moves a finished run's results into the panels that show them.
///
/// The routing is the job's own, from `JobType::result_targets`, so the panel
/// and the job description cannot disagree about where a result belongs.
#[allow(clippy::too_many_arguments)]
pub fn poll_qc_run(
    mut task: ResMut<QcRunTask>,
    mut panel: ResMut<super::QcPanelState>,
    mut layout: ResMut<crate::ui_layout::UiLayout>,
    mut traj: ResMut<crate::trajectory::TrajectoryState>,
    mut mol: ResMut<crate::molecule::Molecule>,
    mut settings: ResMut<crate::settings::MolSettings>,
    mut cam: Query<&mut crate::camera::OrbitCamera>,
    mut ev_changed: MessageWriter<crate::events::MoleculeChanged>,
    mut opt_task: ResMut<crate::qchem_interfaces::xtb_optimize::XtbOptimizationTask>,
    mut opt_panel: ResMut<crate::qchem_interfaces::xtb_optimize::XtbPanelState>,
    mut freq_panel: ResMut<crate::qchem_interfaces::xtb_freq::XtbFreqPanelState>,
    mut freq_task: ResMut<crate::qchem_interfaces::xtb_freq::XtbFrequencyTask>,
    mut uvvis: ResMut<crate::uvvis::UvVisState>,
    mut orbitals: ResMut<crate::orbitals::OrbitalState>,
    mut wavefunctions: Option<ResMut<crate::trajectory_wavefunctions::State>>,
) {
    let Some(running) = task.task.as_mut() else {
        return;
    };
    let Some(result) = block_on(future::poll_once(running)) else {
        return;
    };
    // Cancel can arrive after the worker finishes but before this UI update.
    // A completed, cancelled result must never replace the displayed structure.
    let result = if task
        .cancel
        .as_ref()
        .is_some_and(|flag| flag.load(Ordering::SeqCst))
    {
        if let Some(dir) = &task.run_dir { super::calculation_record::mark_cancelled(dir); }
        Err("Cancelled.".to_string())
    } else {
        result
    };
    let wavefunction_requested=std::mem::take(&mut task.wavefunction_requested);
    task.task = None;
    task.cancel = None;
    task.child = None;
    task.last_duration = task.started_at.map(|t| t.elapsed());
    task.started_at = None;
    let run_dir = task.run_dir.take();

    match result {
        Ok(output) => {
            let job = output.job;
            if job == JobType::Scan {
                panel.summary_open = false;
                task.last_is_error = output.scan.as_ref().is_some_and(|s| !s.complete);
                task.last_message = output.scan.as_ref().map(|s| s.message.clone());
                task.last = Some(output);
                return;
            }
            'completed: {
            let hessian_path = output
                .hessian_path
                .as_deref()
                .filter(|_| output.converged != Some(false));
            let parsed_frames = match (&output.trajectory_text, job.produces_trajectory()) {
                (Some(text), _) => match crate::trajectory::parse_multi_xyz(text) {
                    Ok(frames) if !frames.is_empty() => Ok(Some(frames)),
                    Ok(_) => Err("The calculation returned an empty optimization trajectory.".to_string()),
                    Err(error) => Err(error),
                },
                (None, true) => Err(
                    "The calculation returned no optimization trajectory or final geometry.".to_string(),
                ),
                (None, false) => Ok(None),
            };
            let parsed_frames = match parsed_frames {
                Ok(frames) => frames,
                Err(error) => {
                    task.last_is_error = true;
                    task.last_message = Some(format!(
                        "The calculation trajectory could not be read; the previous structure and vibration result were preserved: {error}"
                    ));
                    break 'completed;
                }
            };

            // Stage the Hessian against the prospective final trajectory frame,
            // not against a molecule that has already been replaced. Nothing
            // live is mutated until this and the trajectory parse both succeed.
            let mut staged_hessian = None;
            let mut staged_hessian_geometry = None;
            if let Some(path) = hessian_path {
                let geometry = parsed_frames
                    .as_ref()
                    .and_then(|frames| frames.last())
                    .map_or_else(
                        || crate::molecule::without_dummies(&mol.atoms, &mol.pos),
                        |frame| crate::molecule::without_dummies(&frame.atoms, &frame.pos),
                    );
                match geometry {
                    Ok((atoms, positions)) => {
                        let coords: Vec<f64> = positions
                            .iter()
                            .flat_map(|position| position.to_array().map(f64::from))
                            .collect();
                        match stage_calculation_hessian(
                            path,
                            &atoms,
                            &coords,
                            task.multiplicity_used,
                            &freq_panel,
                        ) {
                            Ok(staged) => {
                                staged_hessian = Some(staged);
                                staged_hessian_geometry = Some((atoms, positions));
                            }
                            Err(error) => {
                                task.last_is_error = true;
                                task.last_message = Some(format!(
                                    "The calculation Hessian failed analysis; the previous structure and vibration result were preserved: {error}"
                                ));
                                break 'completed;
                            }
                        }
                    }
                    Err(error) => {
                        task.last_is_error = true;
                        task.last_message = Some(error);
                        break 'completed;
                    }
                }
            }

            let elapsed = task
                .last_duration
                .map(|d| {
                    format!(
                        " in {}",
                        crate::qchem_interfaces::xtb_optimize::format_elapsed(d)
                    )
                })
                .unwrap_or_default();
            task.last_message = Some(format!("{}{elapsed}.", job.label()));
            task.last_is_error = matches!(job, JobType::Mecp | JobType::TransitionState | JobType::Optimize | JobType::OptimizeThenFrequencies) && output.converged == Some(false);
            if task.last_is_error { task.last_message = Some(output.log.clone()); }

            // Everything the optimizer panel's summary and energy plot read,
            // so a run started here gets the same two windows as one started
            // there. They are the same calculation; a second pair of windows
            // built to look almost the same would drift.
            opt_task.last_log = Some(output.log.clone());
            opt_task.last_duration = task.last_duration;
            opt_task.last_program = Some(output.program);
            opt_task.last_is_error = task.last_is_error;
            opt_task.last_energy_history = output
                .trajectory_text
                .as_deref()
                .map(crate::qchem_interfaces::xtb_optimize::history_from_beavyr_trajectory)
                .unwrap_or_default();
            // An optimisation that has just finished opens its energy plot:
            // the curve is the first thing worth looking at, and it should
            // not wait behind a button. Closing it is the user's call; it can
            // be reopened from the summary.
            if opt_task.last_energy_history.len() > 1 {
                opt_panel.energy_plot_open = true;
            }

            let wavefunction=output.molden_path.as_deref().map(|p|wavefunction_output::read(p,output.program));
            let wavefunction_data=wavefunction.as_ref().and_then(|r|r.as_ref().ok()).map(|(d,_)|d);

            // Stop an obsolete mode before either restoring its suspended path
            // or applying the new optimization frames below.
            if let Some((_, staged_task)) = &mut staged_hessian {
                if let Some(result) = staged_task.result.clone() {
                    let had_mode = freq_task.has_active_mode(&freq_panel);
                    crate::qchem_interfaces::xtb_freq::stop_task_mode_for_replacement(
                        &mut freq_panel,
                        &mut freq_task,
                        &result,
                        &mut traj,
                    );
                    if had_mode {
                        // Stop buttons update TrajectoryState only. Apply the
                        // restored/equilibrium frame to the visible Molecule now;
                        // clearing selected_mode must not strand displaced coordinates.
                        let mut camera = cam.iter_mut().next();
                        crate::trajectory::apply_current_frame(
                            &mut traj,
                            &mut mol,
                            &mut settings,
                            &mut ev_changed,
                            true,
                            camera.as_deref_mut(),
                        );
                        staged_task.pending_geometry = None;
                    }
                }
            }

            // The trajectory, into the player, which the energy plot reads too.
            // Forced to play once rather than loop: watching an optimisation
            // ping-pong back and forth makes no physical sense, which is the
            // same choice the optimizer panel already makes.
            if let Some(frames) = parsed_frames {
                if staged_hessian.is_none() {
                    crate::qchem_interfaces::xtb_freq::invalidate_frequency_for_new_geometry(
                        &mut freq_panel,
                        &mut freq_task,
                        &mut traj,
                    );
                }
                // A Hessian describes the final geometry, so keep that frame
                // visible while the user inspects its modes.
                let matching = if hessian_path.is_some() {
                    Some(frames.len() - 1)
                } else {
                    wavefunction_data.and_then(|data| {
                        frames.iter().rposition(|frame| {
                            wavefunction_output::matches(data, &frame.atoms, &frame.pos)
                        })
                    })
                };
                freq_panel.selected_mode = None;
                traj.clear_for_structure();
                traj.frames = frames;
                traj.current_frame = matching.unwrap_or(0);
                let mut camera = cam.iter_mut().next();
                crate::trajectory::apply_current_frame(
                    &mut traj,
                    &mut mol,
                    &mut settings,
                    &mut ev_changed,
                    true,
                    camera.as_deref_mut(),
                );
                ev_changed.write(crate::events::MoleculeChanged::parse_xyz(false));
                traj.mode = crate::trajectory::PlaybackMode::Once;
                traj.direction = 1;
                traj.playing = matching.is_none();
                layout.open[crate::ui_layout::Tab::Trajectory.index()] = true;
            }

            // Commit the already analyzed Hessian together with the viewer
            // changes above. A different Hessian geometry remains pending so
            // the normal importer replaces the structure as one operation.
            if let (Some((staged_panel, mut staged_task)), Some((atoms, positions))) =
                (staged_hessian, staged_hessian_geometry)
            {
                if staged_task.result.as_ref().is_some_and(|result| {
                    result.matches_geometry(&atoms, &positions)
                }) {
                    staged_task.pending_geometry = None;
                }
                *freq_panel = staged_panel;
                *freq_task = staged_task;
                layout.open[crate::ui_layout::Tab::Vibrations.index()] = true;
            }

            let mut loaded_matching_orbitals = false;
            let load_result=match wavefunction {
                Some(Ok((data,text))) if wavefunction_output::matches(&data,&mol.atoms,&mol.pos)=>{
                    // Keep the result on its matching geometry instead of immediately
                    // playing away from (and clearing) this single wavefunction.
                    traj.playing=false;
                    if let Some(wave)=wavefunctions.as_deref_mut(){wave.follow=false;wave.ready=None;wave.tracking.enabled=false;}
                    settings.representation=crate::settings::RepresentationMode::SticksRounded;
                    settings.geometry_dirty=true;
                    orbitals.adopt(data,output.molden_path.as_ref().and_then(|p|p.file_name()).map(|s|s.to_string_lossy().into_owned()),Some(format!("From this {} run",output.program.label())),Some(text));
                    orbitals.show_surface=true;
                    loaded_matching_orbitals=true;
                    layout.open[crate::ui_layout::Tab::Surface.index()]=true;
                    Ok(())
                },
                Some(Ok(_))=>Err("The wavefunction was written, but its geometry differs from the displayed structure. Load its Molden file from the calculation results to display it.".to_string()),
                Some(Err(e))=>Err(e),
                None if wavefunction_requested=>Err("The calculation returned no Molden wavefunction despite Write Orbitals being enabled. Check the retained calculation output for export support or errors.".to_string()),
                None=>Ok(()),
            };
            if let Err(error)=load_result {orbitals.warning=Some(error.clone());task.last_message=Some(error);task.last_is_error=true;}

            // The excited states, into the UV-Vis panel. ORCA's TD-DFT output
            // is exactly what that reader already takes, so nothing is parsed
            // twice.
            if job.is_excited_state() {
                // Whichever program ran: the dispatcher identifies it from the
                // output itself, so this one branch serves all of them.
                let label = std::path::PathBuf::from(format!("{} run", output.program.label()));
                match if output.program == QcProgram::StdaXtb {
                    spectrum_job::parse_stda(&output.log, &label)
                } else if output.program == QcProgram::Mrcc { crate::qchem_interfaces::mrcc::parse_spectrum(&output.log, &label) } else { crate::uvvis::detect_and_parse(&output.log, &label) } {
                    Ok(result) => {
                        uvvis.expanded_root = None;
                        uvvis.load_error = None;
                        uvvis.orbital_link = Default::default();
                        if loaded_matching_orbitals { uvvis.orbital_link.bind(&orbitals); }
                        uvvis.result = Some(result);
                        layout.open[crate::ui_layout::Tab::UvVis.index()] = true;
                    }
                    Err(err) => {
                        task.last_message =
                            Some(format!("{} ran, but its spectrum could not be read: {err}", job.label()));
                        task.last_is_error = true;
                    }
                }
            }

            // Retain native inputs and outputs for live inspection and complete export.
            } // 'completed

            panel.summary_open = true;
            task.last = Some(output);
        }
        Err(err) => {
            // Kept: its output is what explains a failure, and a cancelled job
            // may still be worth reading.
            if err.starts_with(crate::forcefield::dreiding::diagnostics::UNSUPPORTED_SYSTEM) {
                task.dreiding_warning = Some(err.clone());
            }
            let where_to_look = run_dir
                .as_ref()
                .map(|dir| format!(" Output kept in {}.", dir.display()))
                .unwrap_or_default();
            task.last_message = Some(if err == "Cancelled." {
                err
            } else {
                format!("{err}{where_to_look}")
            });
            task.last_is_error = true;
        }
    }
}
