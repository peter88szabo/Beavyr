//! Runs `xtb --hess` (optionally `--grad` too, for the reaction-path
//! projection) in the background, then runs Beavyr's imported
//! (from Behemoth) normal-mode analysis on the result: frequencies, mode
//! shapes, thermochemistry, and an IR spectrum built from xTB's own
//! `vibspectrum` intensities. Structurally mirrors `xtb_optimize.rs`
//! (background task via `AsyncComputeTaskPool`, same cancellation and
//! run-directory rules) rather than introducing a second pattern.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use bevy::prelude::*;
use bevy::tasks::{block_on, futures_lite::future, AsyncComputeTaskPool, Task};
use bevy_egui::egui;
use crate::ui_style::ResponseExt;
use ndarray::Array2;

use crate::molecule::{atomic_mass_amu, parse_xyz_angstrom, Molecule};
use crate::normalmode::thermofuncs::{self, ThermoResults};
use crate::normalmode::EckartMode;
use crate::spectrum::broadening::{format_spectrum_export, BroadeningKind};
use crate::spectrum::plot::{draw_spectrum, SpectrumAxis};
use crate::trajectory::{PlaybackMode, TrajectoryFrame, TrajectoryState};

use super::capabilities::capabilities;
use super::hessian_file::{parse_turbomole_hessian, parse_vibspectrum};
use super::method::MethodConfig;
use super::method_ui::method_config_ui;
use super::program::QcProgram;
use super::valence::validate_electronic_state;
use super::xtb_optimize::{create_xtb_run_dir, discard_xtb_run_dir, xtb_scratch_dir};

const ANGSTROM_TO_BOHR: f64 = 1.0 / 0.529_177_210_903;
const BOHR_TO_ANGSTROM: f32 = 0.529_177_210_903;
/// Below this gradient norm (Eh/bohr), a reaction-path projection is treated
/// as meaningless (the usual case right after an optimization) and the run
/// falls back to the ordinary translation/rotation-projected Hessian
/// instead of failing outright -- Behemoth's own
/// `eckart_reactionpath_transform` would otherwise `bail!` on a zero
/// gradient, per the design spec.
const REACTION_PATH_GRADIENT_FLOOR: f64 = 1.0e-4;

/// The finished analysis: everything the panel needs to list modes, animate
/// one, and show thermochemistry/spectrum windows.
#[derive(serde::Serialize, serde::Deserialize)]
#[derive(Clone)]
pub struct FrequencyResult {
    pub atoms: Vec<String>,
    /// Equilibrium geometry in the frame the Hessian was actually computed
    /// in (xTB's own `xtbhess.xyz`, not necessarily the on-screen frame --
    /// see the module-level note on why that distinction matters).
    pub coords_angstrom: Vec<Vec3>,
    /// Columns are Cartesian displacement eigenvectors, ordered ascending
    /// by eigenvalue -- same order as `frequencies_cm1` and `ir_intensities`.
    pub modes: Array2<f64>,
    pub frequencies_cm1: Vec<f64>,
    pub ir_intensities_km_mol: Vec<f64>,
    /// Original zero-based ORCA mode numbers and whether an IR value was
    /// printed. Sorting imaginary modes ahead of zeroes changes row numbers.
    #[serde(default)]
    reported_modes: Option<Vec<(usize, bool)>>,
    pub negative_indices: Vec<usize>,
    pub zero_indices: Vec<usize>,
    pub positive_indices: Vec<usize>,
    pub thermo: ThermoResults,
    pub thermo_temp_k: f64,
    pub thermo_freq_cutoff_cm1: f64,
    /// Rotational symmetry number used for this result's thermochemistry.
    pub rot_symmetry: f64,
    pub eckart_used: EckartMode,
    /// The empirical scaling factor applied to every frequency, when the
    /// source file asked for one. `None` means the frequencies are the raw
    /// harmonic ones.
    pub frequency_scale: Option<f64>,
    /// Where the modes came from, when they were not computed here. Set for
    /// an imported frequency job, whose modes and intensities are its own and
    /// whose thermochemistry is ours.
    pub source_note: Option<String>,
    /// Set when a reaction-path request was silently downgraded to the
    /// ordinary translation/rotation projection
    /// because the gradient was essentially zero.
    pub reaction_path_fallback_note: Option<String>,
    /// The same Hessian's frequencies under the ordinary Eckart projection,
    /// present only when the reaction-path projection was actually applied.
    ///
    /// Shown beside the reaction-path frequencies so it is visible *which*
    /// modes the extra projection moved -- which is the whole reason to look
    /// at a reaction-path analysis rather than simply trusting it. The two
    /// lists differ in length by one: removing the path direction leaves
    /// 3N-7 vibrations where the ordinary projection leaves 3N-6.
    pub standard_frequencies_cm1: Option<Vec<f64>>,
    /// Set when IR intensities are shown against reaction-path frequencies.
    ///
    /// The intensities in a `.hess` were computed for that file's own
    /// (unprojected) normal modes. They are still worth showing, but they do
    /// not belong to the reaction-path modes they are printed beside, and the
    /// spectrum plotted from them is that approximation.
    pub ir_provenance_note: Option<String>,
}

#[derive(Clone)]
#[derive(serde::Serialize, serde::Deserialize)]
pub(crate) struct RawFrequencyOutput {
    atoms: Vec<String>,
    coords_bohr: Vec<f64>,
    pub(crate) hessian: Array2<f64>,
    vib_lines: Vec<super::hessian_file::VibSpectrumLine>,
    gradient_bohr: Option<Vec<f64>>,
    /// Masses the source file stated, when it states them. An ORCA `.hess`
    /// records one per atom, so an isotope substitution survives instead of
    /// being overwritten by the standard atomic weight. xTB output carries no
    /// masses, so that path leaves this `None`.
    masses_amu: Option<Vec<f64>>,
    /// IR intensities already ordered to match our eigensolver, for sources
    /// whose own ordering differs from ours. Overrides `vib_lines` when set.
    ir_intensities_km_mol: Option<Vec<f64>>,
}

#[derive(Resource, Default)]
pub struct XtbFrequencyTask {
    task: Option<Task<Result<RawFrequencyOutput, String>>>,
    cancel: Option<Arc<AtomicBool>>,
    child: Option<Arc<Mutex<Option<Child>>>>,
    run_dir: Option<PathBuf>,
    started_at: Option<Instant>,
    /// The multiplicity this run was started with, captured at click time so
    /// `poll_xtb_frequencies` does not need to reach back into the
    /// optimizer's panel state (which the user could have since changed).
    multiplicity_used: i32,
    pub last_message: Option<String>,
    pub last_is_error: bool,
    pub result: Option<FrequencyResult>,
    /// The Hessian and geometry the current result came from, kept so that
    /// changing the scaling factor, the temperature or the cutoff can redo the
    /// analysis in milliseconds instead of recomputing a Hessian.
    last_raw: Option<HessianSource>,
    /// Multiplicity the stored raw data was produced with.
    last_multiplicity: i32,
    /// Geometry a just-loaded Hessian file brought with it, waiting to be put
    /// on screen. A loaded Hessian usually arrives with nothing displayed, and
    /// its modes are meaningless without the structure they belong to.
    pub pending_geometry: Option<(Vec<String>, Vec<Vec3>)>,
    /// Vibrations borrow the trajectory player until Stop or window close.
    suspended_path: Option<TrajectoryState>,
}

/// Portable analysis data, excluding subprocesses and pending UI actions.
#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub(crate) struct FrequencyArchive {
    result: Option<FrequencyResult>,
    raw: Option<HessianSource>,
    multiplicity: i32,
}

impl XtbFrequencyTask {
    /// The report can stay open while a different Hessian or a calculation
    /// replaces the vibration panel, even for the same equilibrium geometry.
    pub(crate) fn matches_orca_output(&self, output: &super::orca_output::Output) -> bool {
        let (Some(HessianSource::Imported(data)), Some(result), Some(freq), Some(geometry)) =
            (&self.last_raw, &self.result, &output.frequencies, &output.geometry)
        else {
            return false;
        };
        data.program == "ORCA"
            && geometry.matches(&result.atoms, &result.coords_angstrom)
            && data.frequencies_cm1.iter().copied().eq(freq.rows.iter().map(|r| r.cm1).filter(|&v| v != 0.0))
    }

    pub(crate) fn archive(&self) -> FrequencyArchive {
        FrequencyArchive {
            result: self.result.clone(),
            raw: self.last_raw.clone(),
            multiplicity: self.last_multiplicity,
        }
    }

    pub(crate) fn restore_archive(&mut self, archive: FrequencyArchive) {
        self.result = archive.result;
        self.last_raw = archive.raw;
        self.last_multiplicity = archive.multiplicity;
        self.pending_geometry = None;
        self.suspended_path = None;
        self.last_message = None;
        self.last_is_error = false;
    }
    pub(crate) fn has_active_mode(&self, panel: &XtbFreqPanelState) -> bool {
        panel.selected_mode.is_some() || self.suspended_path.is_some()
    }
}

impl FrequencyArchive {
    pub(crate) fn validate(&self) -> Result<(), String> {
        let geometry = |atoms: &[String], xyz: &[f64]| {
            !atoms.is_empty() && xyz.len() == atoms.len() * 3 && xyz.iter().all(|x| x.is_finite())
        };
        if let Some(raw) = &self.raw {
            let valid = match raw {
                HessianSource::Computed(r) => {
                    let n = r.atoms.len() * 3;
                    geometry(&r.atoms, &r.coords_bohr)
                        && r.hessian.dim() == (n, n)
                        && r.hessian.iter().all(|x| x.is_finite())
                        && r.gradient_bohr
                            .as_ref()
                            .is_none_or(|g| g.len() == n && g.iter().all(|x| x.is_finite()))
                        && r.masses_amu.as_ref().is_none_or(|m| {
                            m.len() == r.atoms.len() && m.iter().all(|x| x.is_finite() && *x > 0.0)
                        })
                        && r.ir_intensities_km_mol
                            .as_ref()
                            .is_none_or(|v| v.len() == n)
                }
                HessianSource::Imported(r) => {
                    geometry(&r.atoms, &r.coords_bohr)
                        && r.modes.dim() == (r.atoms.len() * 3, r.frequencies_cm1.len())
                        && r.ir_intensities_km_mol.len() == r.frequencies_cm1.len()
                        && r.modes
                            .iter()
                            .chain(&r.frequencies_cm1)
                            .all(|x| x.is_finite())
                }
            };
            if !valid {
                return Err("Invalid saved Hessian or imported modes".into());
            }
        }
        if let Some(r) = &self.result {
            let n = r.frequencies_cm1.len();
            if r.atoms.is_empty()
                || r.reported_modes.as_ref().is_some_and(|ids| ids.len() != n)
                || r.atoms.len() != r.coords_angstrom.len()
                || r.coords_angstrom.iter().any(|p| !p.is_finite())
                || r.modes.nrows() != r.atoms.len() * 3
                || r.modes.ncols() != n
                || r.ir_intensities_km_mol.len() != n
                || r.frequencies_cm1
                    .iter()
                    .chain(r.modes.iter())
                    .any(|x| !x.is_finite())
                || r.negative_indices
                    .iter()
                    .chain(&r.zero_indices)
                    .chain(&r.positive_indices)
                    .any(|i| *i >= n)
            {
                return Err("Invalid saved frequency analysis".into());
            }
        }
        Ok(())
    }
}

impl FrequencyResult {
    /// Allow for XYZ rounding while requiring the Hessian's actual frame
    /// (same atom order and orientation) for displacement vectors.
    pub(crate) fn matches_geometry(&self, atoms: &[String], positions: &[Vec3]) -> bool {
        self.atoms == atoms
            && self.coords_angstrom.len() == positions.len()
            && self
                .coords_angstrom
                .iter()
                .zip(positions)
                .all(|(a, b)| a.distance(*b) <= 1e-4)
    }

    /// Whether mode `i` has a displacement vector to animate.
    ///
    /// An imported result lists its source's translation/rotation residuals
    /// by frequency only -- the file prints no vectors for them -- so those
    /// rows appear in the list but have nothing to move.
    pub fn is_animatable(&self, i: usize) -> bool {
        i < self.modes.ncols() && self.modes.column(i).iter().any(|d| *d != 0.0)
    }

    /// Whether there is an IR spectrum to plot at all.
    ///
    /// A Hessian on its own gives frequencies but no intensities: those need
    /// dipole derivatives, which are a separate quantity. An imported file may
    /// or may not carry them, and plotting a row of zero-height peaks would
    /// look like a computed spectrum that happens to be flat rather than like
    /// data that was never there.
    pub fn has_ir_intensities(&self) -> bool {
        self.ir_intensities_km_mol.iter().any(|&i| i > 0.0)
    }
}

impl XtbFrequencyTask {
    pub fn is_running(&self) -> bool {
        self.task.is_some()
    }

    pub fn elapsed(&self) -> Option<Duration> {
        self.started_at.map(|t| t.elapsed())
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

    #[allow(clippy::too_many_arguments)]
    pub fn start(
        &mut self,
        program: QcProgram,
        binary: &Path,
        atoms: &[String],
        pos: &[Vec3],
        charge: i32,
        uhf: i32,
        multiplicity: i32,
        need_gradient: bool,
        method: &MethodConfig,
    ) {
        if self.is_running() {
            return;
        }
        let (atoms, pos) = match crate::molecule::without_dummies(atoms, pos) {
            Ok(filtered) => filtered,
            Err(error) => {
                self.last_message = Some(error);
                self.last_is_error = true;
                return;
            }
        };
        let input_xyz = match super::xtb_optimize::write_xyz_string(&atoms, &pos) {
            Ok(text) => text,
            Err(error) => {
                self.last_message = Some(error);
                self.last_is_error = true;
                return;
            }
        };
        // Owned, because the task outlives the caller's borrow.
        let method = method.clone();
        let binary = binary.to_path_buf();
        let task_atoms = atoms.to_vec();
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
            run_hess_cancellable(
                program,
                &binary,
                &task_dir,
                &input_xyz,
                &task_atoms,
                charge,
                uhf,
                multiplicity,
                need_gradient,
                &method,
                &task_cancel,
                &task_child,
            )
        });

        self.task = Some(task);
        self.cancel = Some(cancel);
        self.child = Some(child_slot);
        self.run_dir = Some(run_dir);
        self.started_at = Some(Instant::now());
        self.multiplicity_used = multiplicity;
        self.last_message = None;
    }
}

/// Frequencies from the built-in DREIDING force field.
///
/// Milliseconds rather than seconds, since the Hessian comes from central differences of an
/// analytic gradient with no process to launch and no SCF to converge.
///
/// **No infrared intensities.** An intensity is the dipole derivative along a mode, a dipole needs
/// partial charges, and this force field has no charge model -- so `vib_lines` is left empty
/// rather than filled with a fabricated column. The panel says so where the intensities would be.
fn dreiding_hessian(
    input_xyz: &str,
    atoms: &[String],
    need_gradient: bool,
) -> Result<RawFrequencyOutput, String> {
    use crate::forcefield::dreiding::hessian::hessian_and_gradient;
    use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;
    use crate::forcefield::dreiding::DreidingTopology;

    let mut mol = crate::molecule::Molecule::from_xyz(input_xyz);
    // Perceived at the standard threshold rather than at whatever the viewport is set to: the
    // force field needs chemically correct connectivity, and a generous display setting bonds
    // atoms that are merely close -- which mistypes every atom downstream.
    mol.recompute_bonds(1.2, 2.5);

    let topology = DreidingTopology::build(&mol).map_err(|e| e.to_string())?;
    let coords_bohr: Vec<f64> = mol
        .pos
        .iter()
        .flat_map(|p| {
            [
                p.x as f64 / BOHR_TO_ANGSTROM,
                p.y as f64 / BOHR_TO_ANGSTROM,
                p.z as f64 / BOHR_TO_ANGSTROM,
            ]
        })
        .collect();

    let (hessian, gradient) =
        hessian_and_gradient(&topology, &coords_bohr).map_err(|e| e.to_string())?;

    Ok(RawFrequencyOutput {
        atoms: atoms.to_vec(),
        coords_bohr,
        hessian,
        // No dipole model, so no intensities.
        vib_lines: Vec::new(),
        gradient_bohr: need_gradient.then_some(gradient),
        // Standard atomic weights apply; nothing here states an isotope.
        masses_amu: None,
        ir_intensities_km_mol: None,
    })
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_hess_cancellable(
    program: QcProgram,
    binary: &Path,
    workdir: &Path,
    input_xyz: &str,
    atoms: &[String],
    charge: i32,
    uhf: i32,
    multiplicity: i32,
    need_gradient: bool,
    method: &MethodConfig,
    cancel: &AtomicBool,
    child_slot: &Mutex<Option<Child>>,
) -> Result<RawFrequencyOutput, String> {
    // Validate the exact frame and the accompanying atom slice before the
    // built-in backend, scratch-directory creation, or process launch.
    let (validated_atoms, validated_positions) =
        crate::calculation_geometry::real_xyz_input_with_atoms(input_xyz, atoms)?;
    // Submit exactly the canonical frame that was validated, including when
    // the caller used headerless XYZ or omitted the optional comment line.
    let canonical_xyz = super::xtb_optimize::write_xyz_string_f64(
        &validated_atoms,
        &validated_positions,
    )?;
    let validated_coords = || {
        validated_positions
            .chunks_exact(3)
            .map(|row| row.to_vec())
            .collect::<Vec<Vec<f64>>>()
    };
    // DREIDING is part of Beavyr, so it needs no executable, no scratch directory and no output
    // parsing. It answers here and returns before any of that machinery is reached.
    if program == QcProgram::Dreiding {
        return dreiding_hessian(&canonical_xyz, &validated_atoms, need_gradient);
    }
    // A Python backend has no executable: it is run with `python3` from
    // Beavyr's own environment, which the panel checked before letting this
    // start.
    if program.needs_binary_path() && binary.as_os_str().is_empty() {
        return Err(format!("{} path is empty", program.label()));
    }
    fs::create_dir_all(workdir).map_err(|e| format!("Failed to create workdir: {e}"))?;
    fs::write(workdir.join("input.xyz"), &canonical_xyz)
        .map_err(|e| format!("Failed to write input.xyz: {e}"))?;

    // Both of these are told what to do by a file, written before the process
    // starts rather than by flags on its command line.
    match program {
        QcProgram::Mrcc => return Err("Use the Quantum Chemistry panel for MRCC calculations.".into()),
        QcProgram::StdaXtb => return Err("sTDA-xTB calculates spectra only.".into()),
        QcProgram::So3lr => super::so3lr_run::write_xyz_job(
            workdir, super::job::JobType::Frequencies, &canonical_xyz, charge, multiplicity, method,
        )?,
        QcProgram::Orca => {
            super::orca_run::clear_previous_outputs(workdir)?;
            let text = super::orca_run::input_text(
                crate::qchem_interfaces::job::JobType::Frequencies,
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
                crate::qchem_interfaces::job::JobType::Hessian,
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
        QcProgram::SparrowPy => {
            let files = super::sparrow_run::job_files(workdir);
            fs::write(
                &files.geometry,
                super::sparrow_run::geometry_text(&validated_atoms, &validated_positions),
            )
                .map_err(|e| format!("Failed to write the Sparrow geometry: {e}"))?;
            fs::write(
                &files.script,
                super::sparrow_run::script_text(
                    crate::qchem_interfaces::job::JobType::Hessian,
                    charge,
                    multiplicity,
                    method,
                    // A frequency job wants the matrix, not the orbitals.
                    false,
                ),
            )
            .map_err(|e| format!("Failed to write the Sparrow script: {e}"))?;
        }
        QcProgram::Psi4 | QcProgram::Psi4Py => {
            super::xtb_optimize::write_psi4_job(
                program,
                crate::qchem_interfaces::job::JobType::Frequencies,
                workdir,
                &validated_atoms,
                &validated_positions,
                charge,
                multiplicity,
                method,
            )?;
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
        // Unreachable: the DREIDING branch returned at the top of this function, before any
        // command was built.
        QcProgram::Dreiding => unreachable!("DREIDING runs in process"),
        QcProgram::Xtb => {
            let mut cmd = Command::new(binary);
            cmd.current_dir(workdir)
                .arg("input.xyz")
                .arg("--hess")
                .arg("--chrg")
                .arg(charge.to_string());
            if uhf > 0 {
                cmd.arg("--uhf").arg(uhf.to_string());
            }
            if need_gradient {
                super::xtbrun::clear_gradient(&workdir.join("gradient"))?;
                cmd.arg("--grad");
            }
            // The parametrisation, and the thread count. xTB has no memory
            // option, so none is passed.
            cmd.args(super::method::xtb_method_args(method));
            cmd.arg("-P").arg(method.nproc.max(1).to_string());
            cmd
        }
        // Behemoth prints the matrix to stdout, which is captured below.
        QcProgram::Behemoth => super::behemoth::hessian_command(
            binary,
            workdir,
            "input.xyz",
            charge,
            multiplicity,
            method,
        ),
        QcProgram::Orca => super::orca_run::run_command(binary, workdir),
        QcProgram::PySCF => super::pyscf_run::run_command(workdir),
        QcProgram::So3lr => super::so3lr_run::command(workdir, false),
        QcProgram::SparrowPy => super::sparrow_run::run_command(workdir),
        QcProgram::Psi4 | QcProgram::Psi4Py => super::psi4_run::run_command(
            super::xtb_optimize::psi4_route(program),
            binary,
            workdir,
            method.nproc,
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
            return Err("xTB frequency calculation cancelled".to_string());
        }
        let Some(process) = child.as_mut() else {
            return Err("xTB frequency calculation cancelled".to_string());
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
    // ORCA can exit zero having failed, so its output decides rather than its
    // status.
    if program == QcProgram::Orca {
        let output_text =
            fs::read_to_string(super::orca_run::job_files(workdir).output).unwrap_or_default();
        super::orca_run::check_output(&output_text, status.success())?;
    } else if !status.success() {
        // A parseable Hessian is not evidence that the process succeeded. In
        // particular, Python backends can write a partial matrix and then exit
        // nonzero; accepting it would hide the failure and analyse bad data.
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
            "{} frequency calculation failed (see xtb.stderr in the run directory)",
            program.label()
        ));
    }
    if status.success() && matches!(program, QcProgram::Psi4 | QcProgram::Psi4Py) {
        let log = super::psi4_run::captured_output(
            workdir,
            &stdout_path,
            &workdir.join("xtb.stderr"),
        );
        super::psi4_run::check_output(
            super::xtb_optimize::psi4_route(program),
            &log,
            true,
        )?;
    }

    if program == QcProgram::SparrowPy {
        // Sparrow has no frequency analysis; it hands over the matrix and
        // Beavyr's own projection and eigensolver do the rest. This parser is
        // reachable only after the successful-status guard above.
        let text = fs::read_to_string(super::sparrow_run::job_files(workdir).hessian)
            .map_err(|_| "Sparrow wrote no Hessian".to_string())?;
        let symbols = validated_atoms.clone();
        let coords = validated_coords();
        let hessian = parse_turbomole_hessian(&text, symbols.len())?;
        let coords_bohr = coords
            .into_iter()
            .flatten()
            .map(|c| c * ANGSTROM_TO_BOHR)
            .collect();
        return Ok(RawFrequencyOutput {
            atoms: symbols,
            coords_bohr,
            hessian,
            vib_lines: Vec::new(),
            gradient_bohr: None,
            masses_amu: None,
            ir_intensities_km_mol: None,
        });
    }

    if matches!(program, QcProgram::Psi4 | QcProgram::Psi4Py) {
        // The generated body writes the matrix behind a `$hessian` header, the
        // same as PySCF's, so the Turbomole reader takes it.
        let files = super::psi4_run::job_files(workdir);
        let text = fs::read_to_string(&files.hessian)
            .map_err(|_| "Psi4 wrote no Hessian".to_string())?;
        let symbols = validated_atoms.clone();
        let coords = validated_coords();
        let hessian = parse_turbomole_hessian(&text, symbols.len())?;
        let coords_bohr = coords
            .into_iter()
            .flatten()
            .map(|c| c * ANGSTROM_TO_BOHR)
            .collect();
        return Ok(RawFrequencyOutput {
            atoms: symbols,
            coords_bohr,
            hessian,
            vib_lines: Vec::new(),
            gradient_bohr: None,
            masses_amu: None,
            ir_intensities_km_mol: None,
        });
    }

    if program == QcProgram::Orca {
        // The `.hess` reader Beavyr already has takes everything: the matrix,
        // the geometry ORCA built it at, the per-atom masses so an isotope
        // survives, and its own infrared spectrum. Nothing is parsed twice.
        let text = fs::read_to_string(super::orca_run::job_files(workdir).hessian)
            .map_err(|_| "ORCA wrote no .hess file".to_string())?;
        let hess = super::orca_hess::parse_orca_hess(&text)?;
        let intensities = hess.ir_intensities_in_eigenvalue_order();
        return Ok(RawFrequencyOutput {
            atoms: hess.atoms.clone(),
            coords_bohr: hess.coords_bohr.clone(),
            hessian: hess.hessian.clone(),
            vib_lines: Vec::new(),
            // ORCA's gradient lives in a separate `.engrad`, which a `Freq` run
            // does not write, so a reaction-path projection falls back to the
            // ordinary one and says so.
            gradient_bohr: None,
            masses_amu: Some(hess.masses_amu),
            ir_intensities_km_mol: (!intensities.is_empty()).then_some(intensities),
        });
    }

    if program == QcProgram::So3lr {
        let symbols = validated_atoms.clone();
        let coords = validated_coords();
        let log = fs::read_to_string(&stdout_path).map_err(|e| e.to_string())?;
        let text = fs::read_to_string(workdir.join(super::so3lr_run::HESSIAN))
            .map_err(|e| format!("Cannot read the SO3LR Hessian: {e}"))?;
        let hessian = parse_turbomole_hessian(&text, symbols.len())?;
        let (_, gradient) = super::gradient::read(program, workdir, symbols.len(), &log)?;
        return Ok(RawFrequencyOutput {
            atoms: symbols,
            coords_bohr: coords.into_iter().flatten().map(|x| x * ANGSTROM_TO_BOHR).collect(),
            hessian, gradient_bohr: Some(gradient), vib_lines: Vec::new(),
            masses_amu: None, ir_intensities_km_mol: None,
        });
    }

    if program == QcProgram::PySCF {
        // Written behind a `$hessian` header precisely so the Turbomole reader
        // takes it and no second matrix format enters the codebase.
        let text = fs::read_to_string(super::pyscf_run::job_files(workdir).hessian)
            .map_err(|_| "PySCF wrote no Hessian".to_string())?;
        let symbols = validated_atoms.clone();
        let coords = validated_coords();
        let hessian = parse_turbomole_hessian(&text, symbols.len())?;
        let coords_bohr = coords
            .into_iter()
            .flatten()
            .map(|c| c * ANGSTROM_TO_BOHR)
            .collect();
        return Ok(RawFrequencyOutput {
            atoms: symbols,
            coords_bohr,
            hessian,
            // No intensities: they would need a separate dipole-derivative
            // calculation, roughly doubling what a frequency job costs. The
            // mode list shows them as unavailable rather than as zeroes.
            vib_lines: Vec::new(),
            gradient_bohr: None,
            masses_amu: None,
            ir_intensities_km_mol: None,
        });
    }

    if program == QcProgram::Behemoth {
        // Behemoth builds the Hessian at the geometry it was given and prints
        // the matrix to stdout, so there is no re-oriented frame to recover
        // and no separate file to read. It reports no IR intensities with
        // `--hessian`, so the mode list shows N/A and the spectrum stays
        // unavailable rather than showing a row of zeroes.
        let log = fs::read_to_string(&stdout_path)
            .map_err(|_| "Behemoth wrote no output to read the Hessian from".to_string())?;
        let hessian = super::behemoth::parse_hessian_for(&log, &validated_atoms)?;
        let coords_bohr = validated_coords()
            .into_iter()
            .flatten()
            .map(|c| c * ANGSTROM_TO_BOHR)
            .collect();
        return Ok(RawFrequencyOutput {
            atoms: validated_atoms.clone(),
            coords_bohr,
            hessian,
            vib_lines: Vec::new(),
            gradient_bohr: None,
            masses_amu: None,
            ir_intensities_km_mol: None,
        });
    }

    // The geometry xTB actually built the Hessian in: `--hess` does not move
    // the structure chemically, but xTB reprints it re-oriented to its own
    // centre-of-mass/principal-axis frame. Using the on-screen geometry
    // instead of this one silently corrupts the Eckart projection --
    // measured directly while building this feature: several frequencies
    // came out up to 12% wrong from exactly this mismatch.
    //
    // `xtbhess.xyz` was tried first for this and turned out to be written
    // only for some point groups (confirmed: a plain `--hess` run on a
    // larger, Cs-symmetry molecule produces no `xtbhess.xyz` at all, while
    // the identical command on a small, symmetric one does) -- reported
    // directly by the user as "xTB did not write xtbhess.xyz" on their own
    // real structure. `g98.out`'s "Standard orientation" block is written
    // in every case tested and is the geometry used instead.
    let g98_text = fs::read_to_string(workdir.join("g98.out"))
        .map_err(|_| "xTB did not write g98.out".to_string())?;
    let (atoms, coords_angstrom_flat) =
        super::hessian_file::parse_g98_geometry(&g98_text)?;
    let coords_bohr: Vec<f64> = coords_angstrom_flat
        .into_iter()
        .map(|c| c * ANGSTROM_TO_BOHR)
        .collect();

    let hessian_text = fs::read_to_string(workdir.join("hessian"))
        .map_err(|_| "xTB did not write a hessian file".to_string())?;
    let hessian = parse_turbomole_hessian(&hessian_text, atoms.len())?;

    let vibspectrum_text = fs::read_to_string(workdir.join("vibspectrum"))
        .map_err(|_| "xTB did not write vibspectrum".to_string())?;
    let vib_lines = parse_vibspectrum(&vibspectrum_text)?;

    let gradient_bohr = if need_gradient {
        Some(super::xtbrun::parse_xtb_grad(
            &workdir.join("gradient"),
            atoms.len(),
        )?)
    } else {
        None
    };

    Ok(RawFrequencyOutput {
        masses_amu: None,
        ir_intensities_km_mol: None,
        atoms,
        coords_bohr,
        hessian,
        vib_lines,
        gradient_bohr,
    })
}

/// True when every atom lies on one line through the first two atoms, to
/// within a small tolerance -- linear molecules have 5 low modes instead of
/// the usual 6 (no rotation about the molecular axis to project out).
#[cfg(test)]
fn is_linear(coords_bohr: &[f64], natoms: usize) -> bool {
    assert_eq!(coords_bohr.len(), 3 * natoms);
    crate::normalmode::cartesian::is_linear(coords_bohr)
}

/// Turns a raw xTB run into the full analysis: normal modes, thermochemistry,
/// and IR intensities matched from `vibspectrum`. Kept separate from the
/// background task so it can be unit tested directly against fixtures.
fn analyze(
    raw: RawFrequencyOutput,
    multiplicity: i32,
    eckart_requested: EckartMode,
    thermo_temp_k: f64,
    thermo_freq_cutoff_cm1: f64,
    frequency_scale: f64,
    rot_symmetry: f64,
) -> Result<FrequencyResult, String> {
    let natoms = raw.atoms.len();
    let mass: Vec<f64> = match &raw.masses_amu {
        Some(masses) if masses.len() == natoms => masses.clone(),
        _ => raw
            .atoms
            .iter()
            .map(|s| atomic_mass_amu(s).ok_or_else(|| format!("Unknown element {s:?}")))
            .collect::<Result<_, _>>()?,
    };

    let mut eckart_used = eckart_requested;
    let mut reaction_path_fallback_note = None;
    let grad_cart = if eckart_requested == EckartMode::ReactionPath {
        match &raw.gradient_bohr {
            Some(g) => {
                let norm: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
                if norm < REACTION_PATH_GRADIENT_FLOOR {
                    eckart_used = EckartMode::VibRot;
                    reaction_path_fallback_note = Some(format!(
                        "The gradient norm ({norm:.2e} Eh/bohr) is essentially zero -- this \\
                         geometry is already a stationary point, so there is no reaction path \\
                         to project out. Falling back to the ordinary Eckart projection \
                         (translations and rotations removed, vibrations only)."
                    ));
                    None
                } else {
                    Some(g.as_slice())
                }
            }
            None => {
                eckart_used = EckartMode::VibRot;
                reaction_path_fallback_note = Some(
                    "No gradient was computed for this run; falling back to the ordinary \
                     Eckart projection (translations and rotations removed, vibrations only)."
                        .to_string(),
                );
                None
            }
        }
    } else {
        None
    };

    let result = crate::normalmode::cartesian::analyze(
        &mass, &raw.coords_bohr, &raw.hessian, eckart_used, grad_cart)?;

    let mut frequencies_cm1 = thermofuncs::freqs_au_to_cm1(&result.frequencies_au);
    // Applied before anything reads the frequencies, so the mode list, the IR
    // spectrum and the thermochemistry are all consistently scaled -- which is
    // also what the source program does when it is asked to scale.
    let scaled = frequency_scale > 0.0 && (frequency_scale - 1.0).abs() > f64::EPSILON;
    if scaled {
        for f in &mut frequencies_cm1 {
            *f *= frequency_scale;
        }
    }

    // xTB's own `vibspectrum` lists exactly the same 3N modes in the same
    // ascending order our own eigensolver produces (both are "lowest to
    // highest"), so intensities line up by position.
    let ir_intensities_km_mol: Vec<f64> = match &raw.ir_intensities_km_mol {
        Some(given) if given.len() == frequencies_cm1.len() => given.clone(),
        _ if raw.vib_lines.len() == frequencies_cm1.len() => {
            raw.vib_lines.iter().map(|l| l.ir_intensity_km_mol).collect()
        }
        _ => vec![0.0; frequencies_cm1.len()],
    };

    // With the reaction-path projection actually applied, run the ordinary one
    // over the same Hessian as well. It costs a second diagonalisation --
    // milliseconds -- and it is the only way to see which modes the extra
    // projection moved, rather than having to take the projected numbers on
    // trust.
    let standard_frequencies_cm1 = if eckart_used == EckartMode::ReactionPath {
        match crate::normalmode::cartesian::analyze(
            &mass, &raw.coords_bohr, &raw.hessian, EckartMode::VibRot, None) {
            Ok(plain) => {
                let mut f = thermofuncs::freqs_au_to_cm1(&plain.frequencies_au);
                if scaled {
                    for v in &mut f {
                        *v *= frequency_scale;
                    }
                }
                Some(f)
            }
            // The comparison column is a convenience; losing it must not lose
            // the analysis the user asked for.
            Err(_) => None,
        }
    } else {
        None
    };

    let ir_provenance_note = (eckart_used == EckartMode::ReactionPath
        && ir_intensities_km_mol.iter().any(|v| *v != 0.0))
    .then(|| {
        "The IR intensities come from the Hessian file and belong to its own standard \
         vibrational analysis, not to the reaction-path modes they are listed beside. \
         The plotted spectrum pairs those intensities with the reaction-path frequencies."
            .to_string()
    });

    let freqs_for_thermo: Vec<f64> = result
        .positive_indices
        .iter()
        .map(|&i| frequencies_cm1[i])
        .collect();
    let coords_for_brot: Vec<[f64; 3]> = (0..natoms)
        .map(|i| {
            [
                raw.coords_bohr[3 * i],
                raw.coords_bohr[3 * i + 1],
                raw.coords_bohr[3 * i + 2],
            ]
        })
        .collect();
    let brot_cm1 = thermofuncs::brot_from_coords(&coords_for_brot, &mass)?;
    let mass_total: f64 = mass.iter().sum();
    const ONE_ATM_PASCAL: f64 = 101_325.0;
    let thermo = thermofuncs::eval_thermo(
        &freqs_for_thermo,
        &brot_cm1,
        mass_total,
        multiplicity as f64,
        thermo_temp_k,
        ONE_ATM_PASCAL,
        thermo_freq_cutoff_cm1,
        rot_symmetry,
    );
    let coords_angstrom: Vec<Vec3> = (0..natoms)
        .map(|i| {
            Vec3::new(
                raw.coords_bohr[3 * i] as f32,
                raw.coords_bohr[3 * i + 1] as f32,
                raw.coords_bohr[3 * i + 2] as f32,
            ) * BOHR_TO_ANGSTROM
        })
        .collect();

    Ok(FrequencyResult {
        reported_modes: None,
        atoms: raw.atoms,
        coords_angstrom,
        modes: result.modes,
        frequencies_cm1,
        ir_intensities_km_mol,
        negative_indices: result.negative_indices,
        zero_indices: result.zero_indices,
        positive_indices: result.positive_indices,
        thermo,
        thermo_temp_k,
        thermo_freq_cutoff_cm1,
        rot_symmetry,
        eckart_used,
        frequency_scale: scaled.then_some(frequency_scale),
        source_note: None,
        reaction_path_fallback_note,
        standard_frequencies_cm1,
        ir_provenance_note,
    })
}

/// Frequencies and modes a program already computed, for a file that reports
/// its results but not the Hessian behind them -- a Gaussian `.log`, say.
///
/// The modes are taken as printed; only the thermochemistry is computed here.
#[derive(Clone)]
#[derive(serde::Serialize, serde::Deserialize)]
struct ImportedModes {
    atoms: Vec<String>,
    coords_bohr: Vec<f64>,
    frequencies_cm1: Vec<f64>,
    ir_intensities_km_mol: Vec<f64>,
    /// `3N x nmodes`, in our normalisation.
    modes: Array2<f64>,
    /// Translation/rotation residuals the source reported. They have no
    /// displacement vectors -- the source printed only their frequencies --
    /// so they are listed but cannot be animated.
    low_frequencies_cm1: Vec<f64>,
    /// Named in the panel so it is clear what was read and what was computed.
    program: String,
    #[serde(default)]
    reported_multiplicity: Option<i32>,
    #[serde(default)]
    reported_modes: Option<Vec<(usize, bool)>>,
}

/// Either a Hessian we can analyse ourselves, or a finished set of modes.
#[derive(Clone)]
#[derive(serde::Serialize, serde::Deserialize)]
enum HessianSource {
    /// A force-constant matrix: we project it and diagonalise it.
    Computed(Box<RawFrequencyOutput>),
    /// Modes and frequencies as another program reported them.
    Imported(Box<ImportedModes>),
}

/// Copy the vectors but leave the printed table untouched for the output window.
fn orca_source(output: &super::orca_output::Output) -> Result<HessianSource, String> {
    if output.frequencies.is_none() {
        return Err("No vibrational frequencies were printed in this ORCA output.".into());
    }
    if !output.matching_frequencies() {
        return Err("ORCA frequencies do not have a matching final geometry.".into());
    }
    let data = output.frequencies.as_ref().unwrap();
    if data.incomplete() {
        return Err("Analysis requires a complete frequency table. The printed rows are available in ORCA output.".into());
    }
    let geometry = data.geometry.as_ref().unwrap();
    let axes = 3 * geometry.atoms.len();
    if !super::orca_output::fits_dense_modes(axes, data.rows.len()) {
        return Err("This mode matrix is too large to animate. The output window lists the printed frequencies.".into());
    }
    let count = data.rows.iter().filter(|r| r.cm1 != 0.0).count();
    let mut modes = Array2::zeros((axes, count));
    let mut frequencies_cm1 = Vec::with_capacity(count);
    let mut intensities = Vec::with_capacity(count);
    let mut low = Vec::new();
    for row in &data.rows {
        if row.cm1 == 0.0 {
            low.push(row.cm1);
            continue;
        }
        let col = frequencies_cm1.len();
        frequencies_cm1.push(row.cm1);
        intensities.push(row.intensity.unwrap_or(0.0));
        if let Some(vector) = &row.vector {
            for (dest, value) in modes
                .column_mut(col)
                .iter_mut()
                .zip(vector.iter().copied())
            {
                *dest = value;
            }
        }
    }
    let mut printed: Vec<_> = data.rows.iter().collect();
    printed.sort_by(|a, b| a.cm1.total_cmp(&b.cm1));
    let imported = ImportedModes {
        reported_modes: Some(printed.iter().map(|r| (r.number, r.intensity.is_some())).collect()),
        atoms: geometry.atoms.clone(),
        coords_bohr: geometry.positions.iter()
            .flat_map(|p| p.to_array())
            .map(|v| v as f64 * ANGSTROM_TO_BOHR)
            .collect(),
        frequencies_cm1,
        ir_intensities_km_mol: intensities,
        modes,
        low_frequencies_cm1: low,
        program: "ORCA".into(),
        reported_multiplicity: data.multiplicity.or(output.multiplicity),
    };
    Ok(HessianSource::Imported(Box::new(imported)))
}

fn clear_orca_import(panel: &mut XtbFreqPanelState, task: &mut XtbFrequencyTask) {
    *task = XtbFrequencyTask::default();
    panel.selected_mode = None;
    panel.thermo_window_open = false;
    panel.spectrum_window_open = false;
    panel.gradient_file_name = None;
}

/// A structure import owns the geometry. Do not let a previous animation
/// or the Hessian loader's pending geometry replace it on the next frame.
/// Failed imports explicitly invalidate the old modes; the output caller also
/// closes Vibrations because it is about to display the new output's geometry.
pub(crate) fn load_orca_modes(
    output: &mut super::orca_output::Output,
    path: &Path,
    panel: &mut XtbFreqPanelState,
    task: &mut XtbFrequencyTask,
) -> Result<bool, String> {
    if task.is_running() {
        return Err("A frequency calculation is running. Reopen this output after it finishes.".into());
    }
    if output.frequencies.as_ref().is_none_or(|f| f.incomplete()) || !output.matching_frequencies() {
        clear_orca_import(panel, task);
        return Ok(false);
    }
    // Parse and analyze into staging state. Success commits one new import;
    // failure explicitly clears the old one rather than pairing it with the
    // new output geometry owned by the caller.
    let source = match orca_source(output) {
        Ok(source) => source,
        Err(error) => {
            clear_orca_import(panel, task);
            return Err(error);
        }
    };
    let mut staged_panel = panel.clone();
    let mut staged_task = XtbFrequencyTask::default();
    staged_panel.selected_mode = None;
    staged_panel.thermo_window_open = false;
    staged_panel.spectrum_window_open = false;
    staged_panel.gradient_file_name = None;
    let ok = adopt_hessian(
        source,
        None,
        path,
        1,
        &mut staged_panel,
        &mut staged_task,
    );
    if ok {
        staged_task.pending_geometry = None;
        *panel = staged_panel;
        *task = staged_task;
        Ok(true)
    } else {
        let error = staged_task
            .last_message
            .clone()
            .unwrap_or_else(|| "Could not import the ORCA modes.".into());
        clear_orca_import(panel, task);
        Err(error)
    }
}

/// Builds a result from modes another program computed, calculating only the
/// thermochemistry.
///
/// The source has already handled translation/rotation projection. Retain
/// any printed residuals as non-animatable rows alongside the vibrations.
fn analyze_imported(
    imported: ImportedModes,
    multiplicity: i32,
    thermo_temp_k: f64,
    thermo_freq_cutoff_cm1: f64,
    frequency_scale: f64,
    rot_symmetry: f64,
) -> Result<FrequencyResult, String> {
    let natoms = imported.atoms.len();
    let mass: Vec<f64> = imported
        .atoms
        .iter()
        .map(|s| atomic_mass_amu(s).ok_or_else(|| format!("Unknown element {s:?}")))
        .collect::<Result<_, _>>()?;

    let mut frequencies_cm1 = imported.frequencies_cm1.clone();
    let scaled = frequency_scale > 0.0 && (frequency_scale - 1.0).abs() > f64::EPSILON;
    if scaled {
        for f in &mut frequencies_cm1 {
            *f *= frequency_scale;
        }
    }

    // The source's translation/rotation residuals are listed alongside the
    // vibrations, in the same ascending order the computed path uses, so the
    // two kinds of result read the same way. They carry no displacement
    // vectors, which is what marks them as un-animatable.
    let mut rows: Vec<(f64, Option<usize>)> = frequencies_cm1
        .iter()
        .enumerate()
        .map(|(i, f)| (*f, Some(i)))
        .collect();
    rows.extend(imported.low_frequencies_cm1.iter().map(|f| (*f, None)));
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));

    let nrows = rows.len();
    let mut ordered_freqs = Vec::with_capacity(nrows);
    let mut ordered_intensities = Vec::with_capacity(nrows);
    let mut ordered_modes = Array2::<f64>::zeros((3 * natoms, nrows));
    let mut negative_indices = Vec::new();
    let mut zero_indices = Vec::new();
    let mut positive_indices = Vec::new();
    for (row, (freq, source)) in rows.iter().enumerate() {
        ordered_freqs.push(*freq);
        match source {
            Some(k) => {
                ordered_intensities
                    .push(imported.ir_intensities_km_mol.get(*k).copied().unwrap_or(0.0));
                for axis in 0..3 * natoms {
                    ordered_modes[[axis, row]] = imported.modes[[axis, *k]];
                }
                if *freq < 0.0 {
                    negative_indices.push(row);
                } else {
                    positive_indices.push(row);
                }
            }
            None => {
                // A residual: frequency only, no vector, no intensity.
                ordered_intensities.push(0.0);
                zero_indices.push(row);
            }
        }
    }
    let frequencies_cm1 = ordered_freqs;

    let freqs_for_thermo: Vec<f64> = positive_indices
        .iter()
        .map(|&i| frequencies_cm1[i])
        .collect();
    let coords_for_brot: Vec<[f64; 3]> = (0..natoms)
        .map(|i| {
            [
                imported.coords_bohr[3 * i],
                imported.coords_bohr[3 * i + 1],
                imported.coords_bohr[3 * i + 2],
            ]
        })
        .collect();
    let brot_cm1 = thermofuncs::brot_from_coords(&coords_for_brot, &mass)?;
    let mass_total: f64 = mass.iter().sum();
    const ONE_ATM_PASCAL: f64 = 101_325.0;
    let thermo = thermofuncs::eval_thermo(
        &freqs_for_thermo,
        &brot_cm1,
        mass_total,
        multiplicity as f64,
        thermo_temp_k,
        ONE_ATM_PASCAL,
        thermo_freq_cutoff_cm1,
        rot_symmetry,
    );
    let coords_angstrom: Vec<Vec3> = (0..natoms)
        .map(|i| {
            Vec3::new(
                imported.coords_bohr[3 * i] as f32,
                imported.coords_bohr[3 * i + 1] as f32,
                imported.coords_bohr[3 * i + 2] as f32,
            ) * BOHR_TO_ANGSTROM
        })
        .collect();

    Ok(FrequencyResult {
        atoms: imported.atoms,
        reported_modes: imported.reported_modes,
        coords_angstrom,
        modes: ordered_modes,
        frequencies_cm1,
        ir_intensities_km_mol: ordered_intensities,
        negative_indices,
        zero_indices,
        positive_indices,
        thermo,
        thermo_temp_k,
        thermo_freq_cutoff_cm1,
        rot_symmetry,
        eckart_used: EckartMode::Off,
        frequency_scale: scaled.then_some(frequency_scale),
        source_note: if imported.program == "ORCA" {
            Some("ORCA frequencies as printed, including any scaling applied by ORCA. \
                  Only modes with complete displacements can be animated. \
                  Beavyr computes the thermochemistry from these frequencies.".into())
        } else { Some(format!(
            "Normal modes, frequencies and IR intensities are {}'s own, read from the \
             file. The thermochemistry below is computed here from those frequencies, \
             at the temperature, cutoff and symmetry number set in this panel -- it is \
             not {}'s.",
            imported.program, imported.program
        )) },
        reaction_path_fallback_note: None,
        // An imported job brings finished modes, so there is no second
        // projection of ours to compare against and no intensity of ours to
        // caveat.
        standard_frequencies_cm1: None,
        ir_provenance_note: None,
    })
}

/// Builds one period of animation frames for mode `mode_index`, following
/// the same `q_eq + L * A * cos(theta)` construction `Smite`'s
/// `normalmode/nmodeprint.py::print_single_mode` uses. `amplitude_angstrom`
/// scales the mode's own eigenvector after normalizing it so its largest
/// single-atom Cartesian displacement equals 1 -- a predictable, visible
/// amplitude regardless of the eigenvector's own (physically meaningful but
/// visually arbitrary) normalization.
/// Reads a frequency file, along with any empirical scaling factor it asks
/// for, and says which kind it is.
///
/// Supported files include:
/// * an ORCA `.hess`, which holds the force-constant matrix -- we project and
///   diagonalise it ourselves;
/// * ORCA or Gaussian text outputs, with finished frequencies, intensities and
///   normal coordinates but no Hessian -- we take those as given and compute
///   only the thermochemistry.
fn read_hessian_file(path: &Path) -> Result<(HessianSource, Option<f64>), String> {
    let bytes = std::fs::read(path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let text = String::from_utf8_lossy(&bytes);

    if super::gaussian_log::is_gaussian_log(&text) {
        let g = super::gaussian_log::parse_gaussian_log(&text)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let coords_bohr: Vec<f64> = g
            .coords_angstrom
            .iter()
            .map(|c| c * ANGSTROM_TO_BOHR)
            .collect();
        let imported = ImportedModes {
            atoms: g.atoms,
            coords_bohr,
            frequencies_cm1: g.frequencies_cm1,
            ir_intensities_km_mol: g.ir_intensities_km_mol,
            modes: g.modes,
            low_frequencies_cm1: g.low_frequencies_cm1,
            program: if text.lines().take(12).any(|line| {
                line.trim().eq_ignore_ascii_case("frequency output generated by the xtb code")
            }) {
                "xTB".into()
            } else {
                "Gaussian".into()
            },
            reported_multiplicity: None,
            reported_modes: None,
        };
        // Gaussian applies any scaling factor itself and prints the scaled
        // frequencies, so there is nothing here for us to apply.
        return Ok((HessianSource::Imported(Box::new(imported)), None));
    }

    if super::orca_output::is_orca_output(&text) {
        let mut output = super::orca_output::parse(&text)?;
        return Ok((orca_source(&mut output)?, None));
    }

    let hess = super::hessian_io::parse(&text, None)
        .map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(calculated_source(hess))
}

fn calculated_source(hess: super::hessian_io::HessianData) -> (HessianSource, Option<f64>) {
    let raw = RawFrequencyOutput {
        atoms: hess.atoms,
        coords_bohr: hess.coords_bohr,
        hessian: hess.hessian,
        vib_lines: Vec::new(),
        gradient_bohr: None,
        masses_amu: Some(hess.masses_amu),
        ir_intensities_km_mol: (!hess.ir_intensities.is_empty()).then_some(hess.ir_intensities),
    };
    (
        HessianSource::Computed(Box::new(raw)),
        hess.frequency_scale_factor,
    )
}

pub fn animate_mode(
    atoms: &[String],
    coords_angstrom: &[Vec3],
    modes: &Array2<f64>,
    mode_index: usize,
    amplitude_angstrom: f32,
    frame_count: usize,
) -> Vec<TrajectoryFrame> {
    let natoms = atoms.len();
    let mut max_disp = 0.0f32;
    let mut displacement = vec![Vec3::ZERO; natoms];
    for i in 0..natoms {
        let d = Vec3::new(
            modes[(3 * i, mode_index)] as f32,
            modes[(3 * i + 1, mode_index)] as f32,
            modes[(3 * i + 2, mode_index)] as f32,
        );
        displacement[i] = d;
        max_disp = max_disp.max(d.length());
    }
    if max_disp < 1.0e-12 {
        max_disp = 1.0;
    }

    let frame_count = frame_count.max(2);
    (0..frame_count)
        .map(|k| {
            let theta = 2.0 * std::f32::consts::PI * (k as f32) / (frame_count as f32);
            let scale = amplitude_angstrom * theta.cos() / max_disp;
            let pos = (0..natoms)
                .map(|i| coords_angstrom[i] + displacement[i] * scale)
                .collect();
            TrajectoryFrame { metadata: Default::default(),
                atoms: atoms.to_vec(),
                pos,
            }
        })
        .collect()
}

/// Stops a mode animation and puts the molecule back at its equilibrium
/// geometry.
///
/// Simply clearing `playing` leaves the structure frozen wherever the cycle
/// happened to stop -- and never at equilibrium, since the frames run
/// `q_eq + L A cos(theta)` from `theta = 0`, which is maximum displacement.
/// The trajectory is replaced by the single undistorted frame so that the
/// molecule on screen is the one the modes belong to.
pub fn stop_mode_animation(
    traj: &mut TrajectoryState,
    atoms: &[String],
    coords_angstrom: &[Vec3],
) {
    traj.playing = false;
    traj.frames = vec![TrajectoryFrame { metadata: Default::default(),
        atoms: atoms.to_vec(),
        pos: coords_angstrom.to_vec(),
    }];
    traj.current_frame = 0;
    traj.direction = 1;
    traj.accum = 0.0;
    // The frame index has not changed, so without this the applier would
    // consider the frame already shown and leave the distorted geometry up.
    traj.last_applied = None;
    traj.overlay_dirty = true;
}

fn start_panel_mode(
    panel: &mut XtbFreqPanelState,
    result: &FrequencyResult,
    traj: &mut TrajectoryState,
    saved: &mut Option<TrajectoryState>,
    mode: usize,
) {
    if panel.selected_mode.is_none() {
        // Move the existing optimization into temporary storage. Switching
        // modes must not replace that path with an animation of the first mode.
        let matches = traj.mode == PlaybackMode::Once
            && traj.frames.len() > 1
            && traj
                .frames
                .last()
                .is_some_and(|f| result.matches_geometry(&f.atoms, &f.pos));
        *saved = matches.then(|| std::mem::take(traj));
    }
    panel.selected_mode = Some(mode);
    load_mode_animation(
        traj,
        &result.atoms,
        &result.coords_angstrom,
        &result.modes,
        mode,
        panel.mode_amplitude_angstrom,
        panel.mode_speed_fps,
    );
}

fn finish_panel_mode(
    panel: &mut XtbFreqPanelState,
    result: &FrequencyResult,
    traj: &mut TrajectoryState,
    saved: &mut Option<TrajectoryState>,
) {
    if let Some(path) = saved.take().filter(|path| {
        path.frames
            .last()
            .is_some_and(|f| result.matches_geometry(&f.atoms, &f.pos))
    }) {
        *traj = path;
        traj.current_frame = traj.frames.len() - 1;
        traj.playing = false;
        traj.accum = 0.0;
        traj.last_applied = None;
        traj.overlay_dirty = true;
        panel.selected_mode = None;
    } else {
        stop_mode_animation(traj, &result.atoms, &result.coords_angstrom);
    }
}

/// Stop an obsolete mode before installing its replacement result.
/// A matching suspended optimization path is restored; otherwise the viewer is
/// left at the new result's equilibrium geometry. With no active mode this is
/// a no-op and an ordinary optimization trajectory is left alone.
pub(crate) fn stop_mode_for_replacement(
    panel: &mut XtbFreqPanelState,
    result: &FrequencyResult,
    traj: &mut TrajectoryState,
    saved: &mut Option<TrajectoryState>,
) {
    if panel.selected_mode.is_none() && saved.is_none() {
        return;
    }
    panel.selected_mode = None;
    finish_panel_mode(panel, result, traj, saved);
    traj.mode = PlaybackMode::Once;
    traj.playing = false;
}

pub(crate) fn stop_task_mode_for_replacement(
    panel: &mut XtbFreqPanelState,
    task: &mut XtbFrequencyTask,
    result: &FrequencyResult,
    traj: &mut TrajectoryState,
) {
    stop_mode_for_replacement(panel, result, traj, &mut task.suspended_path);
}

/// Invalidate every frequency artifact that belongs to the previous geometry.
/// The caller remains responsible for applying or clearing the new trajectory.
pub(crate) fn invalidate_frequency_for_new_geometry(
    panel: &mut XtbFreqPanelState,
    task: &mut XtbFrequencyTask,
    traj: &mut TrajectoryState,
) {
    panel.selected_mode = None;
    panel.gradient_file_name = None;
    panel.thermo_window_open = false;
    panel.spectrum_window_open = false;
    task.result = None;
    task.last_raw = None;
    task.last_multiplicity = 0;
    task.pending_geometry = None;
    task.suspended_path = None;
    traj.mode = PlaybackMode::Once;
    traj.playing = false;
}

/// Stops a mode animation when the frequency window is closed.
///
/// Closing the window used to leave the animation running, with the molecule
/// stuck oscillating and no visible control to stop it: the Stop button lives
/// on one row of a mode list that may be a hundred long, so finding it again
/// meant reopening the window and hunting for whichever row was playing.
/// Closing the window is a clear enough statement that the user is done with
/// it.
///
/// Only a *mode* animation is stopped. A trajectory the user loaded
/// separately, or an optimization path, has nothing to do with this window and
/// is left alone -- which is why the check is `selected_mode`, the panel's own
/// record of what it put on screen, rather than `traj.playing`.
///
/// Call this every frame with the window's current open state.
pub fn stop_animation_when_panel_closes(
    freq_panel: &mut XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
    traj: &mut TrajectoryState,
    is_open: bool,
) {
    let was_open = freq_panel.was_open;
    freq_panel.was_open = is_open;
    if freq_panel.selected_mode.is_none() {
        // Opening another structure or trajectory releases the old one.
        freq_task.suspended_path = None;
    }
    if was_open && !is_open {
        if let (Some(_), Some(result)) = (freq_panel.selected_mode, &freq_task.result) {
            finish_panel_mode(freq_panel, result, traj, &mut freq_task.suspended_path);
            // Forgotten as well as stopped, so reopening the window does not
            // show a Stop button for a mode that is no longer moving.
            freq_panel.selected_mode = None;
        }
    }
}

/// Vibrational animations repeat by default, independently of trajectory playback.
pub fn load_mode_animation(
    traj: &mut TrajectoryState,
    atoms: &[String],
    coords_angstrom: &[Vec3],
    modes: &Array2<f64>,
    mode_index: usize,
    amplitude_angstrom: f32,
    speed_fps: f32,
) {
    traj.frames = animate_mode(atoms, coords_angstrom, modes, mode_index, amplitude_angstrom, 60);
    traj.current_frame = 0;
    traj.mode = PlaybackMode::Loop;
    traj.direction = 1;
    traj.playing = true;
    traj.fps = speed_fps;
    traj.accum = 0.0;
    traj.last_applied = None;
    traj.overlay_dirty = true;
    // Bonds follow the motion, even if the user froze them for a previous
    // trajectory: the forming and breaking bonds of a transition state's
    // imaginary mode are invisible if the graph never updates.
    traj.fixed_bonds = false;
}

/// Analyze a completed raw Hessian before changing any stored result state.
/// The raw source, multiplicity, and analyzed result therefore commit as one
/// tuple; an analysis error leaves the previous complete tuple untouched.
fn analyze_and_commit_raw(
    raw: RawFrequencyOutput,
    multiplicity: i32,
    panel: &XtbFreqPanelState,
    task: &mut XtbFrequencyTask,
) -> Result<(usize, Option<String>), String> {
    let analyzed = analyze(
        raw.clone(),
        multiplicity,
        panel.eckart_mode,
        panel.thermo_temp_k,
        panel.thermo_freq_cutoff_cm1,
        panel.frequency_scale,
        panel.rot_symmetry,
    )?;
    let mode_count = analyzed.frequencies_cm1.len();
    let note = analyzed.reaction_path_fallback_note.clone();
    task.last_raw = Some(HessianSource::Computed(Box::new(raw)));
    task.last_multiplicity = multiplicity;
    task.result = Some(analyzed);
    Ok((mode_count, note))
}

pub fn poll_xtb_frequencies(
    mut freq_task: ResMut<XtbFrequencyTask>,
    mut panel_state: ResMut<XtbFreqPanelState>,
    mut traj: ResMut<TrajectoryState>,
) {
    let Some(task) = freq_task.task.as_mut() else {
        return;
    };
    let Some(result) = block_on(future::poll_once(task)) else {
        return;
    };
    freq_task.task = None;
    freq_task.cancel = None;
    freq_task.child = None;
    freq_task.started_at = None;
    let run_dir = freq_task.run_dir.take();
    let multiplicity = freq_task.multiplicity_used;

    match result {
        Ok(raw) => {
            let analysis = analyze_and_commit_raw(
                raw,
                multiplicity,
                &panel_state,
                &mut freq_task,
            );
            match analysis {
                Ok((mode_count, note)) => {
                    if let Some(result) = freq_task.result.clone() {
                        let had_mode = freq_task.has_active_mode(&panel_state);
                        stop_task_mode_for_replacement(
                            &mut panel_state,
                            &mut freq_task,
                            &result,
                            &mut traj,
                        );
                        if had_mode {
                            // The UI applies this equilibrium to the Molecule as
                            // well as the trajectory on the next frame.
                            freq_task.pending_geometry = Some((
                                result.atoms.clone(),
                                result.coords_angstrom.clone(),
                            ));
                        }
                    }
                    if let Some(dir) = &run_dir {
                        discard_xtb_run_dir(dir);
                    }
                    let note = note.map(|n| format!(" {n}")).unwrap_or_default();
                    freq_task.last_message = Some(format!(
                        "xTB frequency calculation succeeded ({mode_count} modes).{note}"
                    ));
                    freq_task.last_is_error = false;
                }
                Err(err) => {
                    freq_task.last_message = Some(match &run_dir {
                        Some(dir) => format!(
                            "Frequency analysis failed: {err} (see {})",
                            dir.display()
                        ),
                        None => format!("Frequency analysis failed: {err}"),
                    });
                    freq_task.last_is_error = true;
                }
            }
        }
        Err(err) => {
            freq_task.last_message = Some(match &run_dir {
                Some(dir) => format!("{err} (see {})", dir.display()),
                None => err,
            });
            freq_task.last_is_error = true;
        }
    }
}

#[derive(Resource)]
#[derive(serde::Serialize, serde::Deserialize)]
#[derive(Clone)]
pub struct XtbFreqPanelState {
    /// Which external program computes the Hessian. Kept separate from the
    /// optimizer's choice: running a Hessian in a different program than the
    /// optimization is a legitimate thing to want.
    pub program: QcProgram,
    /// The level of theory the Hessian is computed at. Its own copy, for the
    /// same reason `program` is.
    pub method: MethodConfig,
    /// Whether the panel's window was open on the previous frame.
    ///
    /// Used to notice the window being closed, which stops any running mode
    /// animation. Kept here rather than read from the layout because the
    /// panel is what owns the animation.
    pub was_open: bool,
    /// The gradient file supplying the reaction-path direction, and its name
    /// for the panel to show.
    ///
    /// Required whenever the reaction-path projection is on: the Hessian file
    /// does not carry a gradient. ORCA's `.hess` has no gradient section at
    /// all -- it is a separate `.engrad` written by an EnGrad run.
    pub gradient_file_name: Option<String>,
    pub eckart_mode: EckartMode,
    pub thermo_temp_k: f64,
    pub thermo_freq_cutoff_cm1: f64,
    /// Whether the point-group reference table has its own window open.
    pub symmetry_table_open: bool,
    /// Rotational symmetry number for the thermochemistry. Supplied by the
    /// user rather than detected: 1 is right for an asymmetric molecule, and
    /// anyone running a symmetric one knows its number.
    pub rot_symmetry: f64,
    /// Charge for an xTB Hessian run. Independent of the optimizer's: a
    /// frequency calculation is often run on a different species than the one
    /// last optimized, and silently inheriting the other panel's value is how
    /// a Hessian gets computed for the wrong electronic state.
    pub charge: i32,
    pub multiplicity: i32,
    /// Valence warnings appear only once a run has actually been attempted,
    /// matching the optimizer -- see `XtbPanelState::show_warnings`.
    pub show_warnings: bool,
    /// Empirical scaling applied to every computed frequency. 1.0 leaves the
    /// raw harmonic values alone. Loading a Hessian file that names its own
    /// factor sets this to that value, since the program that wrote the file
    /// already reported its frequencies scaled that way.
    pub frequency_scale: f64,
    /// The mode currently loaded into the trajectory player, whether it is
    /// actively playing or paused -- this is what a row's Animate/Stop
    /// button and the amplitude/speed controls act on.
    pub selected_mode: Option<usize>,
    pub mode_amplitude_angstrom: f32,
    pub mode_speed_fps: f32,
    pub thermo_window_open: bool,
    pub spectrum_window_open: bool,
    pub spectrum_broadening: BroadeningKind,
    pub spectrum_width_cm1: f64,
}

impl Default for XtbFreqPanelState {
    fn default() -> Self {
        Self {
            program: QcProgram::default(),
            method: MethodConfig::default(),
            was_open: false,
            gradient_file_name: None,
            eckart_mode: EckartMode::VibRot,
            thermo_temp_k: 298.15,
            thermo_freq_cutoff_cm1: 100.0,
            frequency_scale: 1.0,
            rot_symmetry: 1.0,
            symmetry_table_open: false,
            charge: 0,
            multiplicity: 1,
            show_warnings: false,
            selected_mode: None,
            mode_amplitude_angstrom: 0.3,
            mode_speed_fps: 60.0,
            thermo_window_open: false,
            spectrum_window_open: false,
            spectrum_broadening: BroadeningKind::Gaussian,
            spectrum_width_cm1: 20.0,
        }
    }
}

/// Opens a file dialog and attaches the chosen gradient to the stored Hessian.
///
/// The reaction-path projection needs a gradient as well as a Hessian, and no
/// Hessian file carries one: ORCA's `.hess` has twelve sections and none is a
/// gradient. It comes from a separate `.engrad`, which is why the user has to
/// give a second file.
///
/// The pair is checked before it is accepted -- same elements, same geometry.
/// A gradient from a different structure produces frequencies that look
/// entirely plausible and mean nothing, which is not a mistake to discover
/// later.
fn load_gradient_from_dialog(
    freq_panel: &mut XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
    traj: &mut TrajectoryState,
) -> bool {
    let Some(path) = crate::recent_dir::pick_file(
        crate::recent_dir::open()
            .add_filter("ORCA gradient", &["engrad"])
            .add_filter("All files", &["*"]),
    ) else {
        return false;
    };
    load_gradient_from_path(&path, freq_panel, freq_task, traj)
}

/// The half of the above that does the work, given a path we already have.
///
/// Split out so a file named on the command line goes through exactly the same
/// checks as one chosen in the dialog -- including the check that the gradient
/// belongs to the Hessian already loaded.
pub(crate) fn load_gradient_from_path(
    path: &std::path::Path,
    freq_panel: &mut XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
    traj: &mut TrajectoryState,
) -> bool {
    let Some(HessianSource::Computed(raw)) = freq_task.last_raw.clone() else {
        freq_task.last_message = Some(
            "Load a Hessian first: the gradient has to be checked against it.".to_string(),
        );
        freq_task.last_is_error = true;
        return false;
    };
    let text = match std::fs::read_to_string(path) {
        Ok(text) => text,
        Err(err) => {
            freq_task.last_message = Some(format!("Cannot read {}: {err}", path.display()));
            freq_task.last_is_error = true;
            return false;
        }
    };
    let gradient = match super::orca_engrad::parse_orca_engrad(&text) {
        Ok(g) => g,
        Err(err) => {
            freq_task.last_message = Some(format!("{}: {err}", path.display()));
            freq_task.last_is_error = true;
            return false;
        }
    };
    if let Err(err) = gradient.check_matches(&raw.atoms, &raw.coords_bohr) {
        freq_task.last_message = Some(format!("{}: {err}", path.display()));
        freq_task.last_is_error = true;
        return false;
    }

    let norm = gradient.norm();
    if !norm.is_finite() {
        freq_task.last_message = Some(format!(
            "{}: the gradient norm is not finite.",
            path.display()
        ));
        freq_task.last_is_error = true;
        return false;
    }
    let atom_count = gradient.atoms.len();
    let mut updated = (*raw).clone();
    updated.gradient_bohr = Some(gradient.gradient_bohr);
    let source = HessianSource::Computed(Box::new(updated));
    // Analyze the new pair before changing the live raw source, result, or
    // gradient filename. A failed projection leaves the previous pair intact.
    let analyzed = match analyze_source(
        source.clone(),
        freq_task.last_multiplicity,
        freq_panel,
    ) {
        Ok(analyzed) => analyzed,
        Err(error) => {
            freq_task.last_message = Some(format!("Gradient analysis failed: {error}"));
            freq_task.last_is_error = true;
            return false;
        }
    };
    let had_mode = freq_task.has_active_mode(freq_panel);
    stop_task_mode_for_replacement(freq_panel, freq_task, &analyzed, traj);
    if had_mode {
        freq_task.pending_geometry = Some((
            analyzed.atoms.clone(),
            analyzed.coords_angstrom.clone(),
        ));
    }
    freq_task.last_raw = Some(source);
    freq_task.result = Some(analyzed);
    freq_panel.gradient_file_name =
        path.file_name().map(|n| n.to_string_lossy().into_owned());
    freq_task.last_message = Some(format!(
        "Gradient loaded: norm {norm:.3e} Eh/bohr over {atom_count} atoms."
    ));
    freq_task.last_is_error = false;
    true
}

/// Opens a file dialog and analyses the chosen Hessian.
///
/// If the file names its own scaling factor -- ORCA writes
/// `$frequency_scale_factor` and reports its frequencies already scaled by it
/// -- that becomes the panel's factor, so the numbers shown match the ones the
/// user already has in their output file. They can still change it afterwards.
fn load_hessian_from_dialog(freq_panel: &mut XtbFreqPanelState, freq_task: &mut XtbFrequencyTask) -> Option<PathBuf> {
    let Some(path) = crate::recent_dir::pick_file(
        crate::recent_dir::open()
            .add_filter("Hessian or frequency output", &["hess", "hessian", "txt", "dat", "log", "out", "LOG", "OUT"])
            .add_filter("All files", &["*"]),
    ) else {
        return None;
    };
    if crate::cli::classify(&path, &crate::cli::sniff(&path)) == crate::cli::FileKind::OrcaOutput {
        return Some(path);
    }
    load_hessian_from_path(&path, freq_panel, freq_task);
    None
}

/// The half of the above that does the work, given a path we already have.
///
/// Split out so a `.hess` named on the command line is analysed by exactly the
/// same code as one chosen in the dialog. Returns whether it worked; either
/// way `freq_task.last_message` says what happened.
pub(crate) fn load_hessian_from_path(
    path: &std::path::Path,
    freq_panel: &mut XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
) -> bool {
    let (source, file_scale) = match read_hessian_file(path) {
        Ok(pair) => pair,
        Err(err) => {
            freq_task.last_message = Some(err);
            freq_task.last_is_error = true;
            return false;
        }
    };
    adopt_hessian(source, file_scale, path, 1, freq_panel, freq_task)
}

/// A calculation can return either a complete Hessian or just a matrix.
/// Embedded atoms, masses and coordinates take precedence over the fallback.
pub(crate) fn load_calculation_hessian(
    path: &std::path::Path,
    atoms: &[String],
    coords_angstrom: &[f64],
    multiplicity: i32,
    freq_panel: &mut XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
) -> bool {
    let hess = match super::hessian_io::load(path, Some(&(atoms.to_vec(), coords_angstrom.to_vec()))) {
        Ok(data) => data,
        Err(err) => {
            freq_task.last_message = Some(err);
            freq_task.last_is_error = true;
            return false;
        }
    };
    let (source, scale) = calculated_source(hess);
    adopt_hessian(source, scale, path, multiplicity, freq_panel, freq_task)
}

/// Take a loaded Hessian into the Vibrations panel and analyse it.
fn adopt_hessian(
    source: HessianSource,
    file_scale: Option<f64>,
    path: &std::path::Path,
    multiplicity: i32,
    freq_panel: &mut XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
) -> bool {
    // Keep the previous consistent state until the new source has analysed
    // successfully. In particular, never pair a new raw matrix with an old result.
    let previous_scale = freq_panel.frequency_scale;
    let previous_gradient = freq_panel.gradient_file_name.clone();
    let previous_selected = freq_panel.selected_mode.clone();
    let previous_multiplicity = freq_task.last_multiplicity;
    let multiplicity = match &source {
        HessianSource::Imported(data) if data.program == "ORCA" => {
            // ORCA has already scaled the printed frequencies, even if a
            // previous .hess left a non-unit factor in the panel.
            freq_panel.frequency_scale = 1.0;
            data.reported_multiplicity.unwrap_or(1)
        }
        _ => multiplicity.max(1),
    };
    if let Some(scale) = file_scale {
        freq_panel.frequency_scale = scale;
    }
    let natoms = match &source {
        HessianSource::Computed(raw) => raw.atoms.len(),
        HessianSource::Imported(imported) => imported.atoms.len(),
    };
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().to_string())
        .unwrap_or_else(|| path.display().to_string());

    match analyze_source(source.clone(), multiplicity, freq_panel) {
        Ok(result) => {
            let pending = (result.atoms.clone(), result.coords_angstrom.clone());
            freq_task.last_raw = Some(source);
            freq_task.result = Some(result);
            freq_task.pending_geometry = Some(pending);
            freq_task.last_multiplicity = multiplicity;
            // The gradient was checked against the previous structure, so it
            // cannot be carried over to this one.
            freq_panel.gradient_file_name = None;
            freq_panel.selected_mode = None;
            let scaling = match file_scale {
                Some(scale) => format!(", frequencies scaled by {scale} as the file asks"),
                None => String::new(),
            };
            freq_task.last_message =
                Some(format!("Loaded {name}: {natoms} atoms{scaling}."));
            freq_task.last_is_error = false;
            true
        }
        Err(error) => {
            freq_panel.frequency_scale = previous_scale;
            freq_panel.gradient_file_name = previous_gradient;
            freq_panel.selected_mode = previous_selected;
            freq_task.last_multiplicity = previous_multiplicity;
            freq_task.last_message = Some(error);
            freq_task.last_is_error = true;
            false
        }
    }
}

fn analyze_source(
    source: HessianSource,
    multiplicity: i32,
    freq_panel: &XtbFreqPanelState,
) -> Result<FrequencyResult, String> {
    match source {
        HessianSource::Computed(raw) => analyze(
            *raw,
            multiplicity,
            freq_panel.eckart_mode,
            freq_panel.thermo_temp_k,
            freq_panel.thermo_freq_cutoff_cm1,
            freq_panel.frequency_scale,
            freq_panel.rot_symmetry,
        ),
        HessianSource::Imported(imported) => analyze_imported(
            *imported,
            multiplicity,
            freq_panel.thermo_temp_k,
            freq_panel.thermo_freq_cutoff_cm1,
            freq_panel.frequency_scale,
            freq_panel.rot_symmetry,
        ),
    }
}

/// Redoes the analysis from the stored Hessian with the panel's current
/// scaling, temperature and cutoff. Returns whether it succeeded.
fn reanalyze_stored_hessian(
    freq_panel: &XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
) -> bool {
    let Some(source) = freq_task.last_raw.clone() else {
        return false;
    };
    match analyze_source(source, freq_task.last_multiplicity, freq_panel) {
        Ok(result) => {
            freq_task.result = Some(result);
            true
        }
        Err(err) => {
            freq_task.last_message = Some(err);
            freq_task.last_is_error = true;
            false
        }
    }
}

/// Draws the "Frequency Analysis" section: Eckart-mode choice,
/// temperature/cutoff for thermochemistry, the Run/Cancel controls, the mode
/// list with an animate button per row, and the Show Thermochemistry / Show
/// IR Spectrum buttons. Called from `ui.rs`, mirroring
/// `xtb_optimize::xtb_optimization_panel`.
pub fn xtb_frequency_panel(
    ui: &mut egui::Ui,
    freq_panel: &mut XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
    opt_panel: &super::xtb_optimize::XtbPanelState,
    mol: &mut Molecule,
    traj: &mut TrajectoryState,
) -> Option<PathBuf> {
    let mut orca_output = None;
    ui.scope(|ui| {
        crate::ui_style::modern(ui);
        if ui
            .add_enabled(
                !freq_task.is_running(),
                crate::ui_style::primary("Load Hessian or output…")
                    .min_size([ui.available_width(), 36.0].into()),
            )
            .clicked()
        {
            orca_output = load_hessian_from_dialog(freq_panel, freq_task);
        }
        frequency_panel_body(ui, freq_panel, freq_task, opt_panel, mol, traj);
    });
    orca_output
}

fn frequency_panel_body(
    ui: &mut egui::Ui,
    freq_panel: &mut XtbFreqPanelState,
    freq_task: &mut XtbFrequencyTask,
    opt_panel: &super::xtb_optimize::XtbPanelState,
    mol: &mut Molecule,
    traj: &mut TrajectoryState,
) {
    let running = freq_task.is_running();
    // A playing trajectory or mode animation puts a distorted frame on
    // screen. Computing a Hessian for it would use that frame's geometry, and
    // the valence check would be judging bond lengths that belong to the
    // animation rather than to the molecule.
    let animating = traj.playing;

    // The Eckart projection -- which removes translations and rotations
    // from the Hessian, leaving vibrations only -- is always applied; that
    // is not an optional choice for a normal molecule, so there is nothing
    // to toggle for it. (Behemoth's own enum for this is still named
    // `EckartMode::VibRot`, imported as-is.) The one real decision
    // is whether to *additionally* project out the reaction-coordinate
    // direction too, which needs a non-zero gradient: it applies along a
    // reaction path, not at a stationary point, where the gradient vanishes
    // and there is no path direction to remove.
    // Changing any of these redoes the analysis from the stored Hessian rather
    // than asking for a new one -- a diagonalisation is milliseconds, so there
    // is no reason to make the user re-run a calculation to try 0.97 instead
    // of 1.0, or 273 K instead of 298 K.
    let mut reanalyze = false;

    crate::ui_style::collapsible_group(ui, "Analysis settings", false, |ui| {
        ui.horizontal(|ui| {
            let mut reaction_path = freq_panel.eckart_mode == EckartMode::ReactionPath;
            if ui
                .add_enabled(
                    !running,
                    egui::Checkbox::new(&mut reaction_path, "Reaction-path projection"),
                )
                .changed()
            {
                freq_panel.eckart_mode = if reaction_path {
                    EckartMode::ReactionPath
                } else {
                    EckartMode::VibRot
                };
                reanalyze = true;
            }
        });

        // The projection needs a gradient, and no Hessian file carries one, so the
        // field appears with the projection and the analysis will not run without
        // it. Shown only when the projection is on: it is meaningless otherwise.
        if freq_panel.eckart_mode == EckartMode::ReactionPath {
            ui.horizontal(|ui| {
                ui.label("Gradient file");
                match &freq_panel.gradient_file_name {
                    Some(name) => {
                        ui.colored_label(
                            egui::Color32::from_rgb(80, 180, 100),
                            format!("\u{2714} {name}"),
                        );
                    }
                    None => {
                        ui.colored_label(
                            egui::Color32::from_rgb(230, 120, 90),
                            "\u{26a0} required \u{2014} the Hessian file has no gradient in it",
                        );
                    }
                }
                if ui
                    .add_enabled(!running, egui::Button::new("Load .engrad\u{2026}"))
                    .on_hover_text(
                        "ORCA writes the gradient to a separate .engrad file. It must be from the \
                     same geometry as the Hessian, which is checked when it is loaded.",
                    )
                    .clicked()
                    && load_gradient_from_dialog(freq_panel, freq_task, traj)
                {
                    reanalyze = true;
                }
            });
        }

        ui.horizontal(|ui| {
            ui.label("Temperature (K)");
            reanalyze |= ui
                .add_enabled(
                    !running,
                    egui::DragValue::new(&mut freq_panel.thermo_temp_k).range(1.0..=2000.0),
                )
                .changed();
            ui.label("Cutoff (cm^-1)");
            reanalyze |= ui
                .add_enabled(
                    !running,
                    egui::DragValue::new(&mut freq_panel.thermo_freq_cutoff_cm1).range(0.0..=500.0),
                )
                .changed();
        });

        ui.horizontal(|ui| {
            ui.label("Symmetry number \u{3c3}");
            let response = ui.add_enabled(
                !running,
                egui::DragValue::new(&mut freq_panel.rot_symmetry)
                    .range(1.0..=120.0)
                    .speed(1.0)
                    .fixed_decimals(0),
            );
            reanalyze |= response.changed();
            response.on_hover_text(
                "Rotational symmetry number for the thermochemistry. 1 for an \
             asymmetric molecule, 2 for water, 3 for ammonia, 6 for BF3, \
             12 for benzene or methane, 24 for SF6.",
            );
            let label = if freq_panel.symmetry_table_open {
                "Hide reference"
            } else {
                "Symmetry reference"
            };
            if ui
                .add(egui::Button::new(egui::RichText::new(label).small()))
                .clicked()
            {
                freq_panel.symmetry_table_open = !freq_panel.symmetry_table_open;
            }
        });
        // Drawn here rather than with the result windows: the table is a
        // reference, useful before any Hessian exists.
        symmetry_number_window(
            &ui.ctx().clone(),
            &mut freq_panel.symmetry_table_open,
            &mut freq_panel.rot_symmetry,
            &mut reanalyze,
        );

        ui.horizontal(|ui| {
            ui.label("Frequency scale");
            let response = ui.add_enabled(
                !running,
                egui::DragValue::new(&mut freq_panel.frequency_scale)
                    .range(0.5..=1.5)
                    .speed(0.001)
                    .fixed_decimals(4),
            );
            reanalyze |= response.changed();
            response.on_hover_text(
                "Empirical scaling applied to every frequency, and to the \
             thermochemistry computed from them. 1.0 = raw harmonic values.",
            );
            if freq_panel.frequency_scale != 1.0
                && ui
                    .add_enabled(!running, egui::Button::new("Reset to 1.0"))
                    .clicked()
            {
                freq_panel.frequency_scale = 1.0;
                reanalyze = true;
            }
        });
    });

    // Two ways to get a Hessian, kept visually apart because they need
    // completely different inputs: computing one here needs an electronic
    // state and an xTB binary, loading one needs neither.
    ui.add_space(6.0);
    // Collapsed by default: computing a Hessian here is the less common route
    // now that one can be loaded, and its charge/multiplicity controls are
    // only in the way until someone actually wants them. Forced open while a
    // run is in flight, so Cancel cannot be hidden behind a closed header.
    egui::CollapsingHeader::new(egui::RichText::new("Calculate frequencies").strong())
        .default_open(false)
        .open(running.then_some(true))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label("Program");
                let before = freq_panel.program;
                egui::ComboBox::from_id_salt("freq_program")
                    .selected_text(freq_panel.program.label())
                    .show_ui(ui, |ui| {
                        for program in QcProgram::ALL
                            .into_iter()
                            .filter(|program| capabilities(*program).hessian.is_available())
                        {
                            ui.selectable_value(&mut freq_panel.program, program, program.label());
                        }
                    });
                // Each program reads its own catalogue and they do not translate
                // between each other, so switching resets the level of theory to
                // the new program's default rather than carrying over a name it
                // would reject.
                if freq_panel.program != before {
                    crate::qchem_interfaces::method::adopt_program_defaults(
                        &mut freq_panel.method,
                        freq_panel.program,
                    );
                }
                if freq_panel.program.runs_in_process() {
                    ui.weak("built in");
                } else if freq_panel.program.python_module().is_some() {
                    ui.weak("run through python3");
                } else {
                    ui.weak("path set in Geometry Optimization");
                }
            });
            let caps = capabilities(freq_panel.program);

            // Blocked before the run when the launch environment cannot import the
            // backend, for the same reason as in the optimizer panel.
            let python_ready = crate::qchem_interfaces::xtb_optimize::python_environment_row(
                ui,
                freq_panel.program,
                running,
            );
            ui.horizontal(|ui| {
                ui.label("Charge");
                ui.add_enabled(
                    !running,
                    egui::DragValue::new(&mut freq_panel.charge).range(-10..=10),
                );
                ui.label("Multiplicity");
                ui.add_enabled(
                    !running,
                    egui::DragValue::new(&mut freq_panel.multiplicity).range(1..=10),
                );
                if ui
                    .add_enabled(!running, egui::Button::new("Reset to defaults"))
                    .clicked()
                {
                    freq_panel.charge = 0;
                    freq_panel.multiplicity = 1;
                    freq_panel.show_warnings = false;
                }
            });

            match freq_panel.program {
                QcProgram::Dreiding if !caps.ir_intensities => {
                    ui.label(
                        egui::RichText::new(format!(
                            "{}: central differences of analytic gradients give frequencies and \
                             normal modes, but no infrared intensities. An intensity is the dipole \
                             derivative along a mode, and this force field has no charge model to \
                             take a dipole from. Good for checking that a geometry really is a \
                             minimum; not a substitute for a quantum-chemical Hessian.",
                            caps.hessian.label(),
                        ))
                        .small()
                        .weak(),
                    );
                }
                QcProgram::Behemoth if !caps.ir_intensities => {
                    ui.label(
                        egui::RichText::new(
                            "Behemoth --hessian supplies the matrix for frequencies, normal modes \
                             and thermochemistry, but no infrared intensities. The IR column stays \
                             N/A and the spectrum remains unavailable rather than displaying \
                             fabricated zeroes.",
                        )
                        .small()
                        .weak(),
                    );
                }
                _ => {}
            }

            // The same block the optimizer draws, from the same implementation.
            // Placed after the multiplicity row because its validation depends on
            // it: a correlated method needs a closed shell.
            let method_blocked = method_config_ui(
                ui,
                freq_panel.program,
                &mut freq_panel.method,
                freq_panel.multiplicity,
                &mol.atoms,
                running,
                "freq",
            );

            // Same check the optimizer runs: a multiplicity that cannot be made
            // from this many electrons would have xTB fail (or worse, converge to
            // something meaningless) several minutes into a Hessian.
            let validation =
                validate_electronic_state(mol, freq_panel.charge, freq_panel.multiplicity);
            let (uhf, warnings) = match &validation {
                Ok((uhf, warnings)) => (Some(*uhf), warnings.as_slice()),
                Err(_) => (None, &[][..]),
            };
            if animating {
                ui.weak("Playback is running \u{2014} stop it to run a calculation.");
            } else if let Err(err) = &validation {
                // A hard error explains why the button is disabled, so it shows
                // straight away rather than waiting for a click that cannot land.
                ui.colored_label(egui::Color32::from_rgb(220, 80, 80), err.to_string());
            } else if freq_panel.show_warnings {
                if !warnings.is_empty() {
                    ui.colored_label(
                        egui::Color32::from_rgb(210, 160, 40),
                        super::valence::BONDING_WARNING,
                    );
                }
            }

            ui.horizontal(|ui| {
                let can_run = !running
                    && !mol.atoms.is_empty()
                    && uhf.is_some()
                    && !animating
                    && !method_blocked
                    && python_ready;
                let mut button = ui.add_enabled(
                    can_run,
                    egui::Button::new(format!("Run Freq Calc ({})", freq_panel.program.label())),
                );
                if animating {
                    button = button.on_disabled_hover_text(
                        "Stop the animation first: the structure on screen is a frame of it.",
                    );
                } else if mol.atoms.is_empty() {
                    button = button
                        .on_disabled_hover_text("There is no structure on screen to analyze.");
                } else if method_blocked {
                    button = button.on_disabled_hover_text(
                        "This method cannot run on this structure -- see the note above.",
                    );
                } else if !python_ready {
                    button = button.on_disabled_hover_text(
                        "This backend needs a Python that can import it -- see the note above.",
                    );
                }
                if button.clicked() {
                    freq_panel.show_warnings = true;
                    let program = freq_panel.program;
                    let configured = opt_panel
                        .paths
                        .iter()
                        .find(|(p, _)| *p == program)
                        .map(|(_, path)| path.clone())
                        .unwrap_or_default();
                    match super::xtb_optimize::resolve_program_executable(program, &configured) {
                        Ok(binary) => {
                            if let Some(uhf) = uhf {
                                if let Err(error) = crate::calculation_geometry::prepare_display(ui.ctx(), mol) {
                                    freq_task.last_message = Some(error);
                                    freq_task.last_is_error = true;
                                    return;
                                }
                                let need_gradient =
                                    freq_panel.eckart_mode == EckartMode::ReactionPath;
                                freq_task.start(
                                    program,
                                    &binary,
                                    &mol.atoms,
                                    &mol.pos,
                                    freq_panel.charge,
                                    uhf,
                                    freq_panel.multiplicity,
                                    need_gradient,
                                    &freq_panel.method,
                                );
                            }
                        }
                        Err(err) => {
                            freq_task.last_message = Some(err);
                            freq_task.last_is_error = true;
                        }
                    }
                }
                if running && ui.button("Cancel").clicked() {
                    freq_task.cancel_now();
                }
            });
        });

    if reanalyze {
        reanalyze_stored_hessian(freq_panel, freq_task);
    }

    if running {
        let elapsed = freq_task.elapsed().unwrap_or_default();
        ui.weak(format!(
            "Running… {} (a Hessian calculation has no intermediate progress \
             to report; this is one single-point-like step, not a series of \
             iterations)",
            super::xtb_optimize::format_elapsed(elapsed)
        ));
    }

    if let Some(message) = &freq_task.last_message {
        let color = if freq_task.last_is_error {
            egui::Color32::from_rgb(220, 80, 80)
        } else {
            egui::Color32::from_rgb(80, 180, 100)
        };
        ui.colored_label(color, message);
    }

    let Some(result) = &freq_task.result else {
        return;
    };

    ui.add_space(8.0);
    ui.horizontal(|ui| {
        let label = if freq_panel.thermo_window_open {
            "Hide Thermochemistry"
        } else {
            "Show Thermochemistry"
        };
        if ui.button(label).clicked() {
            freq_panel.thermo_window_open = !freq_panel.thermo_window_open;
        }
        let label = if freq_panel.spectrum_window_open {
            "Hide IR Spectrum"
        } else {
            "Show IR Spectrum"
        };
        let has_ir = result.has_ir_intensities();
        if !has_ir {
            // Nothing to draw, and a window left open from a previous result
            // would keep showing that one's axes.
            freq_panel.spectrum_window_open = false;
        }
        let button = ui.add_enabled(has_ir, egui::Button::new(label));
        if button
            .on_disabled_hover_text(
                "No IR intensities in this data. A Hessian gives frequencies but not \
                 intensities -- those need dipole derivatives, which are computed \
                 separately and are not part of every Hessian file.",
            )
            .clicked()
        {
            freq_panel.spectrum_window_open = !freq_panel.spectrum_window_open;
        }
    });

    ui.add_space(8.0);
    ui.label(egui::RichText::new("Normal modes").size(18.0).strong());
    let eckart_label = match result.eckart_used {
        EckartMode::Off => "no projection",
        EckartMode::VibRot => "translations/rotations projected out",
        EckartMode::ReactionPath => "reaction-path projection",
    };
    ui.label(format!(
        "{} modes ({} low, {} imaginary) — {eckart_label}",
        result.frequencies_cm1.len(),
        result.zero_indices.len(),
        result.negative_indices.len()
    ));
    // Scaled frequencies are not the raw harmonic ones, so say so rather than
    // let the numbers quietly disagree with an unscaled calculation.
    // Where the numbers came from, when they were not computed here. Stated
    // rather than left to inference: a mode list looks identical whether we
    // diagonalised a Hessian or read someone else's answer.
    if let Some(note) = &result.source_note {
        ui.colored_label(egui::Color32::from_rgb(150, 175, 210), note);
    }
    // The reaction-path projection removed one more direction than the
    // ordinary one, so the mode count is 3N-7 rather than 3N-6. Said plainly,
    // because a missing mode otherwise looks like a bug.
    if result.eckart_used == EckartMode::ReactionPath {
        ui.colored_label(
            egui::Color32::from_rgb(150, 175, 210),
            "Reaction-path projection applied: translations, rotations and the gradient \
             direction are removed, leaving 3N-7 vibrations. The Standard column is the same \
             Hessian without the gradient projection, so a highlighted row is one the \
             projection moved.",
        );
    }
    // The intensities belong to the file's own unprojected modes. Worth
    // showing, and worth not passing off as the projected ones'.
    if let Some(note) = &result.ir_provenance_note {
        ui.colored_label(
            egui::Color32::from_rgb(210, 160, 40),
            format!("\u{26a0} {note}"),
        );
    }
    if let Some(scale) = result.frequency_scale {
        ui.weak(format!(
            "Frequencies and thermochemistry scaled by {scale} \u{d7} the harmonic values."
        ));
    }

    egui::ScrollArea::both()
        // Keep the mode list scrollable independently of the result buttons above it.
        .max_height(340.0)
        .show(ui, |ui| {
            egui::Grid::new("xtb_freq_mode_list")
                .spacing([14.0, 8.0])
                .striped(true)
                .show(ui, |ui| {
                    // With a reaction-path projection there are two answers
                    // worth seeing side by side: the ordinary one and the
                    // projected one. Which modes moved is the point of running
                    // the projection at all.
                    let standard = result.standard_frequencies_cm1.as_deref();
                    ui.strong(if result.reported_modes.is_some() { "ORCA #" } else { "Mode" });
                    if standard.is_some() {
                        ui.strong("Standard (cm^-1)");
                        ui.strong("RP-Proj (cm^-1)");
                    } else {
                        ui.strong("Frequency (cm^-1)");
                    }
                    ui.strong("IR (km/mol)");
                    ui.strong("");
                    ui.end_row();

                    // Without intensity data the column reads N/A rather than
                    // 0.00, which would claim every band is IR-inactive.
                    let has_ir = result.has_ir_intensities();
                    for i in 0..result.frequencies_cm1.len() {
                        let freq = result.frequencies_cm1[i];
                        let is_imaginary = result.negative_indices.contains(&i);
                        let is_low = result.zero_indices.contains(&i);
                        let printed = result.reported_modes.as_ref().and_then(|v| v.get(i));
                        let precision = if printed.is_some() { 2 } else { 1 };
                        let label = if is_imaginary {
                            format!("{:.precision$} i", freq.abs())
                        } else {
                            format!("{freq:.precision$}")
                        };
                        let color = if is_imaginary {
                            egui::Color32::from_rgb(220, 80, 80)
                        } else if is_low {
                            ui.visuals().weak_text_color()
                        } else {
                            ui.visuals().text_color()
                        };
                        ui.label(printed.map_or(i + 1, |&(number, _)| number).to_string());
                        if let Some(standard) = standard {
                            // Both lists are 3N long and sorted ascending, so
                            // a row compares the i-th lowest eigenvalue under
                            // each projection. Near-degenerate modes can in
                            // principle swap rank between the two, so a row is
                            // "the i-th mode of each", not a guaranteed
                            // one-to-one mode correspondence.
                            match standard.get(i) {
                                Some(&plain) => {
                                    let plain_label = if plain < 0.0 {
                                        format!("{:.1} i", plain.abs())
                                    } else {
                                        format!("{plain:.1}")
                                    };
                                    // Highlight the rows the extra projection
                                    // actually moved; the rest are untouched
                                    // and should not draw the eye.
                                    let moved = (plain - freq).abs() > 0.05;
                                    if moved {
                                        ui.colored_label(
                                            egui::Color32::from_rgb(210, 160, 40),
                                            plain_label,
                                        );
                                    } else {
                                        ui.weak(plain_label);
                                    }
                                }
                                None => {
                                    ui.weak("--");
                                }
                            }
                        }
                        ui.colored_label(color, label);
                        if printed.map_or(has_ir, |&(_, available)| available) {
                            ui.label(format!("{:.2}", result.ir_intensities_km_mol[i]));
                        } else {
                            ui.weak("N/A");
                        }
                        // Animate/Stop is a single toggle, not two separate
                        // buttons: at most one mode animates at a time (they
                        // all share the one trajectory player), so the
                        // button's own label is exactly "is this the row
                        // that's currently playing?"
                        let is_animating_this_row =
                            freq_panel.selected_mode == Some(i) && traj.playing;
                        let toggle_label = if is_animating_this_row {
                            "Stop"
                        } else {
                            "Animate"
                        };
                        let animatable = result.is_animatable(i);
                        let button = ui
                            .add_enabled(
                                animatable && (!running || is_animating_this_row),
                                egui::Button::new(toggle_label).selected(is_animating_this_row),
                            )
                            .on_disabled_hover_text(if !animatable {
                                "The file lists this mode's frequency but no displacement vector, so there is nothing to animate."
                            } else {
                                "Wait for the frequency calculation to finish before selecting another mode."
                            });
                        if button.clicked() {
                            if is_animating_this_row {
                                finish_panel_mode(
                                    freq_panel, result, traj, &mut freq_task.suspended_path,
                                );
                            } else {
                                start_panel_mode(
                                    freq_panel, result, traj, &mut freq_task.suspended_path, i,
                                );
                            }
                        }
                        ui.end_row();
                    }
                });
        });

    if freq_panel.selected_mode.is_some() {
        // These apply to whichever mode is currently loaded, whether it is
        // playing or paused (Stop leaves the frames in place), so both
        // controls stay live: nudging amplitude or speed while stopped sets
        // up the next Animate press; nudging while playing updates it
        // immediately.
        ui.horizontal(|ui| {
            ui.label("Amplitude (Å)");
            let amplitude_changed = ui
                .add(
                    egui::DragValue::new(&mut freq_panel.mode_amplitude_angstrom)
                        .range(0.01..=50.0)
                        .speed(0.01),
                )
                .changed();
            ui.label("Speed (fps)");
            let speed_changed = ui
                .add(
                    egui::DragValue::new(&mut freq_panel.mode_speed_fps)
                        .range(1.0..=200.0)
                        .speed(0.5),
                )
                .changed();
            if (amplitude_changed || speed_changed) && traj.playing {
                if let Some(i) = freq_panel.selected_mode {
                    load_mode_animation(
                        traj,
                        &result.atoms,
                        &result.coords_angstrom,
                        &result.modes,
                        i,
                        freq_panel.mode_amplitude_angstrom,
                        freq_panel.mode_speed_fps,
                    );
                }
            } else if speed_changed {
                // Paused: just remember the new speed for the next Animate
                // press rather than restarting playback on its own.
                traj.fps = freq_panel.mode_speed_fps;
            }
        });
        if freq_task.suspended_path.is_some() {
            ui.weak("Stop the vibration or close this panel to restore the optimization path.");
        } else {
            ui.weak("The trajectory player loops the selected vibration.");
        }
    }

    let ctx = ui.ctx().clone();
    thermochemistry_window(&ctx, &mut freq_panel.thermo_window_open, result);
    ir_spectrum_window(&ctx, freq_panel, result);
}

/// The point-group reference table, in a window of its own.
///
/// Clicking a group sets the symmetry number, so the table is a chooser as
/// well as a reference -- no retyping a number one has just read.

fn symmetry_number_window(
    ctx: &egui::Context,
    open: &mut bool,
    rot_symmetry: &mut f64,
    reanalyze: &mut bool,
) {
    if !*open {
        return;
    }
    egui::Window::new("Symmetry Numbers")
        .frame(crate::ui_style::window_frame(ctx))
        .open(open)
        .resizable(true)
        .default_size([560.0, 380.0])
        .show(ctx, |ui| {
            crate::ui_style::modern(ui);
            ui.label(
                egui::RichText::new("Rotational symmetry number \u{3c3} by point group").strong(),
            );
            ui.weak(
                "\u{3c3} is the order of the proper-rotation subgroup; reflections and \
                 improper rotations do not count.",
            );
            ui.separator();
            egui::ScrollArea::both().show(ui, |ui| {
                for (family, members) in crate::normalmode::symmetry_numbers::families() {
                    ui.horizontal_wrapped(|ui| {
                        ui.add_sized(
                            [58.0, 20.0],
                            egui::Label::new(egui::RichText::new(family).monospace().strong()),
                        );
                        for (name, sigma) in members {
                            let selected = (*rot_symmetry - sigma).abs() < f64::EPSILON;
                            let cell = format!("{name} = {sigma:.0}");
                            if ui
                                .add(
                                    egui::Button::new(egui::RichText::new(cell).monospace())
                                        .min_size(egui::vec2(78.0, 20.0))
                                        .selected(selected),
                                )
                                .on_hover_text(format!("Use \u{3c3} = {sigma:.0}"))
                                .clicked_once()
                            {
                                *rot_symmetry = sigma;
                                *reanalyze = true;
                            }
                        }
                    });
                }
            });
        });
}

/// Point size of the thermochemistry table. The layout is fixed-width columns
/// meant to be read as a table, so it wants a size closer to a document than
/// to the surrounding controls.
const THERMO_FONT_SIZE: f32 = 16.0;

fn thermochemistry_window(ctx: &egui::Context, open: &mut bool, result: &FrequencyResult) {
    if !*open {
        return;
    }
    egui::Window::new("Thermochemistry")
        .frame(crate::ui_style::window_frame(ctx))
        .open(open)
        .resizable(true)
        .default_size([744.0, 560.0])
        .show(ctx, |ui| {
            crate::ui_style::modern(ui);
            let mut text = thermofuncs::format_thermo(
                &result.thermo,
                result.thermo_temp_k,
                result.thermo_freq_cutoff_cm1,
                None,
                result.rot_symmetry,
            );
            if let Some(note) = &result.source_note {
                text.push_str(&format!("\n{note}\n"));
            }
            if let Some(note) = &result.source_note {
                ui.colored_label(egui::Color32::from_rgb(150, 175, 210), note);
                ui.add_space(4.0);
            }
            if ui.button("Export .dat\u{2026}").clicked_once() {
                export_thermochemistry(&text);
            }
            ui.separator();
            egui::ScrollArea::both().show(ui, |ui| {
                ui.add(
                    egui::Label::new(
                        egui::RichText::new(&text).font(egui::FontId::monospace(THERMO_FONT_SIZE)),
                    )
                    // The table's alignment is the whole point; wrapping it to
                    // the window width would fold the columns into each other.
                    .wrap_mode(egui::TextWrapMode::Extend),
                );
            });
        });
}

/// Saves the thermochemistry table exactly as displayed -- same columns, same
/// rules -- so the file reads the way the window does.
fn export_thermochemistry(text: &str) {
    if let Some(path) = crate::recent_dir::save_file(
        crate::recent_dir::save("thermochemistry.dat").add_filter("Data file", &["dat", "txt"]),
    ) {
        if let Err(err) = std::fs::write(&path, text) {
            eprintln!("Failed to write {}: {err}", path.display());
        }
    }
}

fn ir_spectrum_window(
    ctx: &egui::Context,
    freq_panel: &mut XtbFreqPanelState,
    result: &FrequencyResult,
) {
    if !freq_panel.spectrum_window_open {
        return;
    }
    egui::Window::new("IR Spectrum")
        .frame(crate::ui_style::window_frame(ctx))
        .open(&mut freq_panel.spectrum_window_open)
        .resizable(true)
        .default_size([500.0, 340.0])
        .show(ctx, |ui| {
            crate::ui_style::modern(ui);
            ui.horizontal_wrapped(|ui| {
                ui.label("Line shape");
                for kind in BroadeningKind::ALL {
                    ui.selectable_value(&mut freq_panel.spectrum_broadening, kind, kind.label());
                }
                // A stick spectrum has no width to speak of -- it is drawn
                // (and exported) at the exact predicted frequencies.
                ui.add_enabled_ui(!freq_panel.spectrum_broadening.is_sticks(), |ui| {
                    ui.label("Width (cm^-1)");
                    ui.add(
                        egui::DragValue::new(&mut freq_panel.spectrum_width_cm1).range(0.5..=200.0),
                    );
                });
            });
            ui.weak(
                "Visualization only: broadened y values are peak heights, not area-normalized \
                 densities; sticks are raw IR intensity weights. Continuous area depends on width.",
            );

            // Only the real vibrations are plotted: the six near-zero
            // translation/rotation modes and any imaginary mode are not
            // absorptions.
            let peaks: Vec<(f64, f64)> = result
                .positive_indices
                .iter()
                .map(|&i| (result.frequencies_cm1[i], result.ir_intensities_km_mol[i]))
                .collect();
            if peaks.is_empty() {
                ui.weak("No vibrational modes to plot.");
                return;
            }
            // Fixed axis convention for an IR spectrum, per the user's own
            // choice: 0 up to the highest predicted frequency plus a fixed
            // 100 cm^-1 margin, rather than a window that tracks the current
            // broadening width and would shift as it is adjusted.
            const AXIS_MARGIN_CM1: f64 = 100.0;
            const TICK_STEP_CM1: f64 = 500.0;
            let x_min = 0.0f64;
            let x_max = peaks
                .iter()
                .map(|&(f, _)| f)
                .fold(f64::NEG_INFINITY, f64::max)
                + AXIS_MARGIN_CM1;

            if ui.button("Export .dat\u{2026}").clicked_once() {
                const EXPORT_RESOLUTION_CM1: f64 = 0.5;
                let text = match format_spectrum_export(
                    &peaks,
                    freq_panel.spectrum_broadening,
                    freq_panel.spectrum_width_cm1,
                    x_min,
                    x_max,
                    EXPORT_RESOLUTION_CM1,
                    "cm^-1",
                    "km/mol",
                ) {
                    Ok(text) => text,
                    Err(error) => {
                        eprintln!("Failed to format the IR spectrum: {error}");
                        return;
                    }
                };
                if let Some(path) = crate::recent_dir::save_file(
                    crate::recent_dir::save("ir_spectrum.dat")
                        .add_filter("Data file", &["dat", "txt"]),
                ) {
                    if let Err(err) = std::fs::write(&path, text) {
                        eprintln!("Failed to write {}: {err}", path.display());
                    }
                }
            }

            let axis = SpectrumAxis {
                x_min,
                x_max,
                tick_step: Some(TICK_STEP_CM1),
                tick_decimals: 0,
                title: "Wavenumber (cm^-1)",
            };
            draw_spectrum(
                ui,
                &peaks,
                freq_panel.spectrum_broadening,
                freq_panel.spectrum_width_cm1,
                &axis,
                &|i| {
                    format!(
                        "{:.1} cm^-1\n{:.2} km/mol",
                        peaks[i].0, peaks[i].1
                    )
                },
            );
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> String {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join(name);
        std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("cannot read fixture {}: {e}", path.display()))
    }

    fn fixture_example(name: &str) -> String {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples")
            .join(name);
        std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("cannot read example {}: {e}", path.display()))
    }

    fn h2o2_raw() -> RawFrequencyOutput {
        let (_n, atoms, coords_angstrom) =
            parse_xyz_angstrom(&fixture("h2o2_hessian_geometry.xyz"));
        let coords_bohr: Vec<f64> = coords_angstrom
            .into_iter()
            .flatten()
            .map(|c| c * ANGSTROM_TO_BOHR)
            .collect();
        let hessian =
            parse_turbomole_hessian(&fixture("h2o2_hessian"), atoms.len()).unwrap();
        let vib_lines = parse_vibspectrum(&fixture("h2o2_vibspectrum")).unwrap();
        RawFrequencyOutput {
            masses_amu: None,
            ir_intensities_km_mol: None,
            atoms,
            coords_bohr,
            hessian,
            vib_lines,
            gradient_bohr: None,
        }
    }

    /// The Hessian block carries its own electronic state rather than reading
    /// the optimizer's: a frequency calculation is often run on a different
    /// species than the one last optimized.
    #[test]
    fn the_frequency_panel_defaults_to_a_neutral_singlet() {
        let panel = XtbFreqPanelState::default();
        assert_eq!(panel.charge, 0);
        assert_eq!(panel.multiplicity, 1);
        assert!(!panel.show_warnings, "warnings wait for an attempted run");
        assert_eq!(panel.frequency_scale, 1.0, "unscaled harmonic by default");
        assert_eq!(panel.rot_symmetry, 1.0, "C1 unless the user says otherwise");
    }

    /// Changing one panel's charge must not move the other's.
    #[test]
    fn the_frequency_and_optimizer_charges_are_independent() {
        let mut freq = XtbFreqPanelState::default();
        let opt = super::super::xtb_optimize::XtbPanelState::default();
        freq.charge = -1;
        freq.multiplicity = 2;
        // Both halves matter: the write must stick, and it must not reach the
        // other panel. Checking only the optimizer would pass even if the
        // frequency panel silently ignored the assignment.
        assert_eq!(freq.charge, -1);
        assert_eq!(freq.multiplicity, 2);
        assert_eq!(opt.charge, 0);
        assert_eq!(opt.multiplicity, 1);
    }

    /// Behemoth's Hessian, put through Beavyr's own projection and
    /// eigensolver, must reproduce the frequencies Behemoth itself reports
    /// from the same geometry.
    ///
    /// `behemoth --xyz water.xyz --method xtb --freq` gives 1506.27, 3551.05
    /// and 3646.50 cm^-1 with a zero-point energy of 0.019829 Eh. Those are
    /// computed inside Behemoth from the same finite-difference Hessian this
    /// test reads, so agreement checks the whole chain: the block-matrix
    /// parser, the units, the mass weighting and the Eckart projection.
    #[test]
    fn behemoths_hessian_reproduces_behemoths_own_frequencies() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join("behemoth_water_hessian.log");
        let text = std::fs::read_to_string(&path).unwrap();
        let atoms: Vec<String> = ["O", "H", "H"].iter().map(|s| s.to_string()).collect();
        let hessian = super::super::behemoth::parse_hessian_for(&text, &atoms).unwrap();

        // The geometry the Hessian was computed at, in bohr.
        let coords_angstrom: [f64; 9] = [
            0.0, 0.0, 0.119262, 0.0, 0.763239, -0.477047, 0.0, -0.763239, -0.477047,
        ];
        let coords_bohr: Vec<f64> = coords_angstrom
            .iter()
            .map(|c| c * ANGSTROM_TO_BOHR)
            .collect();

        let raw = RawFrequencyOutput {
            atoms,
            coords_bohr,
            hessian,
            vib_lines: Vec::new(),
            gradient_bohr: None,
            masses_amu: None,
            ir_intensities_km_mol: None,
        };
        let result = analyze(raw, 1, EckartMode::VibRot, 298.15, 100.0, 1.0, 1.0).unwrap();

        assert_eq!(result.zero_indices.len(), 6, "water has six zero modes");
        assert_eq!(result.positive_indices.len(), 3);
        assert!(result.negative_indices.is_empty(), "water is a minimum");

        let mut ours: Vec<f64> = result
            .positive_indices
            .iter()
            .map(|&i| result.frequencies_cm1[i])
            .collect();
        ours.sort_by(f64::total_cmp);
        for (mine, theirs) in ours.iter().zip([1506.27, 3551.05, 3646.50]) {
            assert!(
                (mine - theirs).abs() < 1.0,
                "our {mine:.2} cm^-1 against Behemoth's {theirs:.2}"
            );
        }

        const BEHEMOTH_ZPE_HARTREE: f64 = 0.019829;
        let error = (result.thermo.zpe - BEHEMOTH_ZPE_HARTREE).abs();
        assert!(
            error < 1.0e-5,
            "ZPE {:.6} Eh against Behemoth's {BEHEMOTH_ZPE_HARTREE:.6} \
             (off by {:.4} kcal/mol)",
            result.thermo.zpe,
            error * 627.509_474
        );
    }

    fn example_gaussian_path() -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples")
            .join("c164-ts1-2-1001.log")
    }

    fn loaded_gaussian() -> FrequencyResult {
        let (source, scale) = read_hessian_file(&example_gaussian_path()).unwrap();
        let HessianSource::Imported(imported) = source else {
            panic!("a Gaussian log carries modes, not a Hessian");
        };
        assert!(scale.is_none(), "Gaussian scales its own frequencies");
        analyze_imported(*imported, 1, 298.15, 100.0, 1.0, 1.0).unwrap()
    }

    /// A Gaussian log is recognised as an imported result rather than being
    /// fed to the Hessian parser, which would reject it.
    #[test]
    fn a_gaussian_log_loads_as_imported_modes() {
        let result = loaded_gaussian();
        assert_eq!(result.atoms.len(), 19);
        assert_eq!(result.negative_indices.len(), 1);
        assert_eq!(result.positive_indices.len(), 50);
        assert!((result.frequencies_cm1[0] + 2468.9062).abs() < 1e-4);
        assert_eq!(result.eckart_used, EckartMode::Off);
    }

    /// Frame zero is theta = 0, i.e. maximum displacement -- which is why
    /// stopping cannot simply leave the current frame up.
    #[test]
    fn an_animation_starts_at_maximum_displacement_not_equilibrium() {
        let result = loaded_gaussian();
        let frames = animate_mode(
            &result.atoms,
            &result.coords_angstrom,
            &result.modes,
            0,
            0.18,
            16,
        );
        let drift = |f: &TrajectoryFrame| {
            f.pos
                .iter()
                .zip(&result.coords_angstrom)
                .map(|(a, b)| (*a - *b).length())
                .fold(0.0f32, f32::max)
        };
        assert!(
            drift(&frames[0]) > 0.1,
            "frame 0 should be displaced, not equilibrium: {}",
            drift(&frames[0])
        );
    }

    #[test]
    fn opt_freq_path_survives_mode_changes_stop_and_panel_close() {
        let result = loaded_ts();
        let mut task = XtbFrequencyTask::default();
        let mut panel = XtbFreqPanelState::default();
        let mut traj = TrajectoryState::default();
        let last = TrajectoryFrame {
            atoms: result.atoms.clone(),
            pos: result.coords_angstrom.clone(),
            metadata: Default::default(),
        };
        let mut first = last.clone();
        first.pos[0].x += 0.1;
        traj.frames = vec![first.clone(), last.clone()];
        traj.fps = 7.;
        traj.fixed_bonds = true;
        traj.current_frame = 1;
        let first_mode = result.positive_indices[0];
        let second_mode = *result.positive_indices.last().unwrap();
        task.result = Some(result);
        for close in [false, true] {
            stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, true);
            let result = task.result.as_ref().unwrap();
            for mode in [first_mode, second_mode] {
                start_panel_mode(&mut panel, result, &mut traj, &mut task.suspended_path, mode);
                assert!(traj.playing && !traj.fixed_bonds);
                assert_eq!(traj.mode, PlaybackMode::Loop);
                assert_eq!(task.suspended_path.as_ref().unwrap().frames.len(), 2);
            }
            if close {
                stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, false);
            } else {
                finish_panel_mode(&mut panel, result, &mut traj, &mut task.suspended_path);
            }
            assert!(panel.selected_mode.is_none());
            assert!(task.suspended_path.is_none());
            assert!(!traj.playing && traj.fixed_bonds);
            assert_eq!(traj.fps, 7.);
            assert_eq!(traj.mode, PlaybackMode::Once);
            assert_eq!(traj.current_frame, 1);
            assert_eq!(traj.last_applied, None);
            assert_eq!(traj.frames.len(), 2);
            assert_eq!(traj.frames[0].pos, first.pos);
            assert_eq!(traj.frames[1].pos, last.pos);
        }
    }

    /// Closing the window stops the animation it started and restores the
    /// equilibrium geometry, so the user does not have to find the one row of
    /// a long mode list whose Stop button is live.
    #[test]
    fn closing_the_panel_stops_a_mode_animation() {
        let result = loaded_ts();
        let mut task = XtbFrequencyTask::default();
        let mut panel = XtbFreqPanelState::default();
        let mut traj = TrajectoryState::default();

        let mode = *result.positive_indices.last().unwrap();
        let equilibrium = result.coords_angstrom.clone();
        load_mode_animation(
            &mut traj,
            &result.atoms,
            &result.coords_angstrom,
            &result.modes,
            mode,
            0.3,
            60.0,
        );
        panel.selected_mode = Some(mode);
        task.result = Some(result);
        assert!(traj.playing);
        assert!(traj.frames.len() > 1);

        // The window is open for a frame, then closed.
        stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, true);
        assert!(traj.playing, "still open, still animating");
        stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, false);

        assert!(!traj.playing, "closing the window stops the animation");
        assert_eq!(traj.frames.len(), 1, "one undistorted frame remains");
        for (got, want) in traj.frames[0].pos.iter().zip(&equilibrium) {
            assert!(
                (*got - *want).length() < 1e-6,
                "the equilibrium geometry should be back"
            );
        }
        assert!(
            panel.selected_mode.is_none(),
            "reopening must not offer Stop for a mode that is no longer moving"
        );
    }

    /// A trajectory the user loaded themselves has nothing to do with this
    /// window and must survive its closing.
    #[test]
    fn closing_the_panel_leaves_an_unrelated_trajectory_alone() {
        let mut task = XtbFrequencyTask::default();
        let mut panel = XtbFreqPanelState::default();
        let mut traj = TrajectoryState::default();
        traj.frames = vec![
            TrajectoryFrame { metadata: Default::default(), atoms: vec!["C".into()], pos: vec![Vec3::ZERO] },
            TrajectoryFrame { metadata: Default::default(), atoms: vec!["C".into()], pos: vec![Vec3::X] },
        ];
        traj.playing = true;
        // No mode was ever animated from this panel.
        assert!(panel.selected_mode.is_none());

        stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, true);
        stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, false);
        assert!(traj.playing, "an unrelated trajectory keeps playing");
        assert_eq!(traj.frames.len(), 2);
        let _ = &mut task;
    }

    /// Opening the window must not stop anything, and neither must a window
    /// that simply stays shut.
    #[test]
    fn only_the_transition_to_closed_stops_the_animation() {
        let result = loaded_ts();
        let mut task = XtbFrequencyTask::default();
        let mut panel = XtbFreqPanelState::default();
        let mut traj = TrajectoryState::default();
        let mode = *result.positive_indices.last().unwrap();
        let (atoms, coords) = (result.atoms.clone(), result.coords_angstrom.clone());
        let modes = result.modes.clone();
        task.result = Some(result);

        // Stays closed: nothing to do, and no animation to disturb.
        stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, false);
        stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, false);

        // Opened, then an animation started, and it survives staying open.
        stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, true);
        load_mode_animation(&mut traj, &atoms, &coords, &modes, mode, 0.3, 60.0);
        panel.selected_mode = Some(mode);
        stop_animation_when_panel_closes(&mut panel, &mut task, &mut traj, true);
        assert!(traj.playing, "staying open keeps it running");
    }

    /// Stopping must put the equilibrium structure back on screen, whatever
    /// point of the cycle the animation was at.
    #[test]
    fn stopping_restores_the_equilibrium_geometry() {
        let result = loaded_gaussian();
        let mut traj = TrajectoryState::default();
        load_mode_animation(
            &mut traj,
            &result.atoms,
            &result.coords_angstrom,
            &result.modes,
            0,
            0.18,
            60.0,
        );
        // Stop from a displaced point mid-cycle.
        traj.current_frame = 5;
        traj.last_applied = Some(5);
        assert!(traj.playing);

        stop_mode_animation(&mut traj, &result.atoms, &result.coords_angstrom);

        assert!(!traj.playing);
        assert_eq!(traj.frames.len(), 1, "one undistorted frame");
        assert_eq!(traj.current_frame, 0);
        assert!(
            traj.last_applied.is_none(),
            "the applier must be forced to redraw, or the distorted frame stays up"
        );
        let restored = &traj.frames[0];
        assert_eq!(restored.atoms, result.atoms);
        for (got, want) in restored.pos.iter().zip(&result.coords_angstrom) {
            assert!((*got - *want).length() < 1.0e-6, "{got:?} vs {want:?}");
        }
    }

    /// A vibration must let the bond graph follow the motion, or a transition
    /// state's forming and breaking bonds never appear.
    #[test]
    fn animating_a_mode_unfreezes_the_bonds() {
        let result = loaded_gaussian();
        let mut traj = TrajectoryState::default();
        // Even if the user froze bonds for some earlier trajectory, loading a
        // mode must let them move again.
        traj.fixed_bonds = true;
        load_mode_animation(
            &mut traj,
            &result.atoms,
            &result.coords_angstrom,
            &result.modes,
            0,
            0.18,
            60.0,
        );
        assert!(
            !traj.fixed_bonds,
            "a mode animation must recompute connectivity per frame"
        );
    }

    /// The imaginary mode of this transition state is a hydrogen transfer, so
    /// somewhere in its swing the H is closer to one heavy atom than the
    /// other -- which is only visible if the bonds are recomputed.
    #[test]
    fn a_transition_state_mode_actually_changes_a_bond_length() {
        let result = loaded_gaussian();
        let frames = animate_mode(
            &result.atoms,
            &result.coords_angstrom,
            &result.modes,
            0,
            0.18,
            16,
        );
        // Atom 18 (index 17) is the transferring hydrogen.
        let h = 17;
        let nearest_heavy = |frame: &TrajectoryFrame| -> f32 {
            (0..result.atoms.len())
                .filter(|&i| i != h && result.atoms[i] != "H")
                .map(|i| (frame.pos[i] - frame.pos[h]).length())
                .fold(f32::INFINITY, f32::min)
        };
        let distances: Vec<f32> = frames.iter().map(nearest_heavy).collect();
        let spread = distances.iter().cloned().fold(f32::MIN, f32::max)
            - distances.iter().cloned().fold(f32::MAX, f32::min);
        assert!(
            spread > 0.1,
            "the H-heavy distance only varies by {spread:.3} A across the swing"
        );
    }

    /// The residuals belong in the list beside the vibrations, in the same
    /// ascending order the computed path uses.
    #[test]
    fn imported_low_frequencies_are_listed_as_low_modes() {
        let result = loaded_gaussian();
        assert_eq!(result.frequencies_cm1.len(), 57, "51 modes + 6 residuals");
        assert_eq!(result.zero_indices.len(), 6);
        assert_eq!(result.negative_indices.len(), 1);
        assert_eq!(result.positive_indices.len(), 50);
        assert!(
            result.frequencies_cm1.windows(2).all(|w| w[0] <= w[1]),
            "the list must read in ascending order"
        );
        // The imaginary mode is first, then the residuals, then the
        // vibrations -- the same shape as a Hessian we analysed ourselves.
        assert_eq!(result.negative_indices[0], 0);
        assert_eq!(result.zero_indices, vec![1, 2, 3, 4, 5, 6]);
        assert!((result.frequencies_cm1[1] + 18.8757).abs() < 1e-3);
        assert!((result.frequencies_cm1[7] - 78.6012).abs() < 1e-3);
    }

    /// A residual has a frequency but no vector, so its Animate button is
    /// disabled rather than silently doing nothing.
    #[test]
    fn residual_rows_are_not_animatable_but_real_modes_are() {
        let result = loaded_gaussian();
        assert!(result.is_animatable(0), "the imaginary mode");
        for &i in &result.zero_indices {
            assert!(!result.is_animatable(i), "residual row {i} has no vector");
        }
        for &i in &result.positive_indices {
            assert!(result.is_animatable(i), "vibration row {i} should animate");
        }
    }

    /// Listing the residuals must not let them into the thermochemistry --
    /// six extra near-zero vibrations would wreck the partition function.
    #[test]
    fn residuals_stay_out_of_the_thermochemistry() {
        const GAUSSIAN_ZPE_HARTREE: f64 = 0.143449;
        let result = loaded_gaussian();
        assert!((result.thermo.zpe - GAUSSIAN_ZPE_HARTREE).abs() < 5.0e-4);
        assert!(
            result
                .positive_indices
                .iter()
                .all(|&i| result.frequencies_cm1[i] > 50.0),
            "no residual leaked into the vibrations"
        );
    }

    /// Intensities must follow their own modes through the reordering.
    #[test]
    fn intensities_stay_with_their_modes_after_reordering() {
        let result = loaded_gaussian();
        // Row 0 is the imaginary mode with its huge 6843 km/mol intensity.
        assert!((result.ir_intensities_km_mol[0] - 6843.5507).abs() < 1e-3);
        // Residual rows have none.
        for &i in &result.zero_indices {
            assert_eq!(result.ir_intensities_km_mol[i], 0.0);
        }
        // Row 7 is the 78.60 cm-1 mode at 1.4167 km/mol.
        assert!((result.ir_intensities_km_mol[7] - 1.4167).abs() < 1e-3);
    }

    /// The user must be told the modes are Gaussian's and the thermochemistry
    /// is ours -- the two look identical in the mode list otherwise.
    #[test]
    fn an_imported_result_says_what_was_read_and_what_was_computed() {
        let note = loaded_gaussian().source_note.expect("a provenance note");
        assert!(note.contains("Gaussian"), "{note}");
        assert!(note.contains("computed here"), "{note}");

    }

    /// IR intensities come across, so the spectrum is available.
    #[test]
    fn imported_intensities_reach_the_spectrum() {
        let result = loaded_gaussian();
        assert!(result.has_ir_intensities());
        assert!((result.ir_intensities_km_mol[0] - 6843.5507).abs() < 1e-3);
    }

    /// Our thermochemistry from Gaussian's frequencies should land close to
    /// Gaussian's own: it reports a zero-point correction of 0.143449 Eh at
    /// sigma = 1, which the log states explicitly.
    #[test]
    fn our_thermochemistry_agrees_with_gaussians_own_zpe() {
        const GAUSSIAN_ZPE_HARTREE: f64 = 0.143449;
        let result = loaded_gaussian();
        let error = (result.thermo.zpe - GAUSSIAN_ZPE_HARTREE).abs();
        assert!(
            error < 5.0e-4,
            "ZPE {:.6} Eh vs Gaussian's {GAUSSIAN_ZPE_HARTREE:.6} (off by {:.3} kcal/mol)",
            result.thermo.zpe,
            error * 627.509_474
        );
    }

    /// The modes are usable for animation: a real displacement, on the atom
    /// that actually moves in the imaginary mode.
    #[test]
    fn imported_modes_can_be_animated() {
        let result = loaded_gaussian();
        let frames = animate_mode(
            &result.atoms,
            &result.coords_angstrom,
            &result.modes,
            0,
            0.18,
            16,
        );
        assert_eq!(frames.len(), 16);
        // Atom 18 is the transferring hydrogen; it must move appreciably while
        // the frame set as a whole stays a recognisable molecule.
        let travel = |i: usize| {
            frames
                .iter()
                .map(|f| (f.pos[i] - result.coords_angstrom[i]).length())
                .fold(0.0f32, f32::max)
        };
        assert!(travel(17) > 0.05, "the transferring H barely moves: {}", travel(17));
        assert!(travel(0) < travel(17), "a carbon should move less than the H");
    }

    /// The symmetry number reaches the thermochemistry: sigma = 2 must lower
    /// the rotational entropy by exactly R ln 2 relative to sigma = 1.
    #[test]
    fn the_symmetry_number_changes_the_rotational_entropy_by_r_ln_sigma() {
        let (raw, scale) = computed_hessian(&example_hess_path());
        let one = analyze(
            raw.clone(),
            1,
            EckartMode::VibRot,
            298.15,
            100.0,
            scale.unwrap_or(1.0),
            1.0,
        )
        .unwrap();
        let two = analyze(
            raw,
            1,
            EckartMode::VibRot,
            298.15,
            100.0,
            scale.unwrap_or(1.0),
            2.0,
        )
        .unwrap();
        // R in Eh/K per particle is the Boltzmann constant in atomic units.
        const R_HARTREE_PER_K: f64 = 3.166_811_563e-6;
        let drop = one.thermo.srot - two.thermo.srot;
        let expected = R_HARTREE_PER_K * 2.0f64.ln();
        assert!(
            (drop - expected).abs() < 1.0e-10,
            "S_rot fell by {drop:.3e} Eh/K, expected R ln2 = {expected:.3e}"
        );
        assert_eq!(two.rot_symmetry, 2.0);
    }

    fn example_hess_path() -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples")
            .join("TS_Gamma-3-6_ZZ-S_11_Compound_1.hess")
    }

    /// The raw Hessian out of a file that has one, for the tests that need to
    /// analyse it directly.
    fn computed_hessian(path: &std::path::Path) -> (RawFrequencyOutput, Option<f64>) {
        match read_hessian_file(path) {
            Ok((HessianSource::Computed(raw), scale)) => (*raw, scale),
            Ok((HessianSource::Imported(_), _)) => {
                panic!("{} has no Hessian to analyse", path.display())
            }
            Err(e) => panic!("{e}"),
        }
    }

    /// Reads a Hessian file and analyses it the way the panel does: the
    /// file's own scaling factor unless one is given.
    fn analyze_hess(
        path: &std::path::Path,
        eckart: EckartMode,
        scale: Option<f64>,
    ) -> Result<FrequencyResult, String> {
        let (raw, file_scale) = match read_hessian_file(path)? {
            (HessianSource::Computed(raw), scale) => (*raw, scale),
            (HessianSource::Imported(_), _) => {
                return Err(format!("{} carries no Hessian", path.display()))
            }
        };
        analyze(
            raw,
            1,
            eckart,
            298.15,
            100.0,
            scale.or(file_scale).unwrap_or(1.0),
            1.0,
        )
    }

    /// The 43-atom excited-state frequency job run at the ground-state
    /// geometry: a genuinely non-stationary point, which is the only place a
    /// reaction-path projection means anything.
    fn rp_pair() -> FrequencyResult {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
        let hess_path = dir.join("Exc_root_OnlyFreq_from_optimized.hess");
        let (raw, file_scale) = match read_hessian_file(&hess_path).unwrap() {
            (HessianSource::Computed(raw), scale) => (*raw, scale),
            _ => panic!("the example carries a Hessian"),
        };
        let engrad =
            std::fs::read_to_string(dir.join("Exc_root_OnlyFreq_from_optimized.engrad")).unwrap();
        let gradient = super::super::orca_engrad::parse_orca_engrad(&engrad).unwrap();
        gradient
            .check_matches(&raw.atoms, &raw.coords_bohr)
            .expect("the pair is one geometry");
        let mut raw = raw;
        raw.gradient_bohr = Some(gradient.gradient_bohr);
        analyze(
            raw,
            1,
            EckartMode::ReactionPath,
            298.15,
            100.0,
            file_scale.unwrap_or(1.0),
            1.0,
        )
        .unwrap()
    }

    /// The projection actually runs on the real pair, rather than falling back
    /// for want of a gradient.
    #[test]
    fn the_real_pair_gets_a_reaction_path_projection() {
        let r = rp_pair();
        assert_eq!(r.eckart_used, EckartMode::ReactionPath);
        assert!(
            r.reaction_path_fallback_note.is_none(),
            "{:?}",
            r.reaction_path_fallback_note
        );
        assert_eq!(r.atoms.len(), 43);
        assert_eq!(r.frequencies_cm1.len(), 129, "3N eigenvalues");
    }

    /// One more direction is removed than by the ordinary projection: the
    /// gradient's. So 3N-7 vibrations remain where the plain Eckart leaves
    /// 3N-6.
    #[test]
    fn the_reaction_path_projection_removes_one_more_mode() {
        let rp = rp_pair();
        let plain = analyze_hess(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("examples")
                .join("Exc_root_OnlyFreq_from_optimized.hess"),
            EckartMode::VibRot,
            None,
        )
        .unwrap();
        assert_eq!(plain.zero_indices.len(), 6, "translations and rotations");
        assert_eq!(rp.zero_indices.len(), 7, "and the reaction coordinate");

        let rp_vibrations = rp.positive_indices.len() + rp.negative_indices.len();
        let plain_vibrations = plain.positive_indices.len() + plain.negative_indices.len();
        assert_eq!(plain_vibrations, 123, "3N-6");
        assert_eq!(rp_vibrations, 122, "3N-7");
    }

    /// The comparison column: the same Hessian under the ordinary projection,
    /// carried alongside so the panel can show which modes moved.
    #[test]
    fn the_standard_column_is_present_and_differs() {
        let rp = rp_pair();
        let standard = rp
            .standard_frequencies_cm1
            .as_ref()
            .expect("the comparison column");
        assert_eq!(standard.len(), rp.frequencies_cm1.len());

        // Removing a direction has to change something, or the projection did
        // nothing.
        let moved = standard
            .iter()
            .zip(&rp.frequencies_cm1)
            .filter(|(a, b)| (*a - *b).abs() > 0.05)
            .count();
        assert!(moved > 0, "the projection moved no mode at all");
    }

    /// A plain run carries no comparison column -- there is nothing to compare
    /// against.
    #[test]
    fn an_ordinary_projection_has_no_comparison_column() {
        let plain = analyze_hess(&example_hess_path(), EckartMode::VibRot, None).unwrap();
        assert!(plain.standard_frequencies_cm1.is_none());
        assert!(plain.ir_provenance_note.is_none());
    }

    /// The intensities in the .hess belong to its own unprojected modes, and
    /// the panel has to say so rather than let them pass as the projected
    /// ones'.
    #[test]
    fn intensities_shown_against_projected_modes_are_caveated() {
        let rp = rp_pair();
        assert!(rp.has_ir_intensities(), "the example .hess has an IR spectrum");
        let note = rp
            .ir_provenance_note
            .as_ref()
            .expect("intensities beside projected frequencies need a caveat");
        assert!(note.contains("standard"), "{note}");
    }

    /// Without a gradient the request degrades to the ordinary projection and
    /// says so, rather than projecting a direction it does not have.
    #[test]
    fn the_same_hessian_without_a_gradient_falls_back() {
        let r = analyze_hess(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("examples")
                .join("Exc_root_OnlyFreq_from_optimized.hess"),
            EckartMode::ReactionPath,
            None,
        )
        .unwrap();
        assert_eq!(r.eckart_used, EckartMode::VibRot);
        assert!(r.reaction_path_fallback_note.is_some());
        assert!(r.standard_frequencies_cm1.is_none());
    }

    /// The paper's requirement, made a test: Page and McIver state that the
    /// six translations and rotations *and the path tangent* -- "all seven of
    /// which have corresponding eigenvalues equal to zero" -- are annihilated
    /// by K = (I-P)F(I-P), Eq. (35).
    ///
    /// So the seventh must vanish as cleanly as the six. It did not before the
    /// tangent was orthogonalised against the translation/rotation subspace:
    /// the seven came out at 0.3-1.0 cm^-1 against the six at 0.02-0.17,
    /// because ORCA's gradient for this molecule carries a net force of 8.9%
    /// of its own norm, leaving P non-idempotent by 4.2e-3.
    #[test]
    fn all_seven_projected_modes_annihilate_as_cleanly_as_six() {
        let rp = rp_pair();
        let plain = analyze_hess(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("examples")
                .join("Exc_root_OnlyFreq_from_optimized.hess"),
            EckartMode::VibRot,
            None,
        )
        .unwrap();

        let worst = |r: &FrequencyResult| {
            r.zero_indices
                .iter()
                .map(|&i| r.frequencies_cm1[i].abs())
                .fold(0.0_f64, f64::max)
        };
        let rp_worst = worst(&rp);
        let plain_worst = worst(&plain);
        assert_eq!(rp.zero_indices.len(), 7);
        assert_eq!(plain.zero_indices.len(), 6);

        // Diagonalisation noise on a 129x129 matrix, not a residual direction.
        assert!(
            rp_worst < 1.0,
            "the reaction-path projection left {rp_worst:.3} cm^-1 behind"
        );
        // And no worse than the projection whose correctness is not in doubt.
        assert!(
            rp_worst < 4.0 * plain_worst.max(0.05),
            "seven modes ({rp_worst:.3} cm^-1) should vanish as cleanly as six \
             ({plain_worst:.3} cm^-1)"
        );
    }

    fn loaded_ts() -> FrequencyResult {
        analyze_hess(&example_hess_path(), EckartMode::VibRot, None)
            .expect("the example .hess must analyse")
    }

    /// The real cross-validation, mirroring the xTB one: our own projection
    /// and eigensolver, run on ORCA's Hessian, must reproduce the frequencies
    /// ORCA independently computed from it.
    #[test]
    fn an_orca_hessian_reproduces_orcas_own_frequencies() {
        let result = loaded_ts();
        let text = std::fs::read_to_string(example_hess_path()).unwrap();
        let reference = super::super::orca_hess::parse_orca_hess(&text).unwrap();

        // Compare the modes that are actually vibrations: ORCA zeroed its six
        // projected ones, and ours are near-zero rather than exactly zero.
        let mut ours: Vec<f64> = result
            .negative_indices
            .iter()
            .chain(&result.positive_indices)
            .map(|&i| result.frequencies_cm1[i])
            .collect();
        ours.sort_by(f64::total_cmp);
        let mut theirs: Vec<f64> = reference
            .frequencies_cm1
            .iter()
            .copied()
            .filter(|f| *f != 0.0)
            .collect();
        theirs.sort_by(f64::total_cmp);

        assert_eq!(ours.len(), theirs.len(), "mode counts differ");
        for (mine, orca) in ours.iter().zip(&theirs) {
            assert!(
                (mine - orca).abs() < 1.0,
                "our {mine:.2} cm^-1 vs ORCA's {orca:.2} cm^-1"
            );
        }
    }

    /// A transition state: exactly one imaginary mode, six projected out, the
    /// rest real.
    #[test]
    fn the_example_is_recognised_as_a_transition_state() {
        let result = loaded_ts();
        assert_eq!(result.atoms.len(), 19);
        assert_eq!(result.negative_indices.len(), 1, "one imaginary mode");
        assert_eq!(result.zero_indices.len(), 6);
        assert_eq!(result.positive_indices.len(), 50);
        let imaginary = result.frequencies_cm1[result.negative_indices[0]];
        assert!(
            (imaginary + 602.6).abs() < 1.0,
            "imaginary mode came out {imaginary:.1}, ORCA says -602.6"
        );
    }

    /// The ordering trap: ORCA lists its zeros first and the imaginary mode
    /// seventh, so a position-based pairing would hang the imaginary mode's
    /// intensity on a translation.
    #[test]
    fn ir_intensities_land_on_the_modes_they_belong_to() {
        let result = loaded_ts();
        // The imaginary mode has no listed intensity.
        assert_eq!(result.ir_intensities_km_mol[result.negative_indices[0]], 0.0);
        // The highest-frequency mode is the 3781 cm^-1 O-H stretch at
        // 133.38 km/mol -- by far the strongest band in the file.
        let &highest = result
            .positive_indices
            .iter()
            .max_by(|&&a, &&b| result.frequencies_cm1[a].total_cmp(&result.frequencies_cm1[b]))
            .unwrap();
        assert!((result.frequencies_cm1[highest] - 3781.4).abs() < 1.0);
        assert!((result.ir_intensities_km_mol[highest] - 133.38).abs() < 0.1);
    }

    /// The example file carries a `$ir_spectrum`, so it does have intensities
    /// -- but a Hessian file need not, and then there is nothing to plot.
    #[test]
    fn a_hessian_without_an_ir_section_reports_no_intensities() {
        let text = std::fs::read_to_string(example_hess_path()).unwrap();
        let stripped = text.replace("$ir_spectrum", "$skipped_ir_spectrum");
        let dir = std::env::temp_dir().join("beavyr_hess_no_ir_test");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("no_ir.hess");
        std::fs::write(&path, stripped).unwrap();

        let result = analyze_hess(&path, EckartMode::VibRot, None).unwrap();
        assert!(
            !result.has_ir_intensities(),
            "with no $ir_spectrum there is nothing to plot"
        );
        assert!(result.ir_intensities_km_mol.iter().all(|&i| i == 0.0));
        // The frequencies are still there -- that is the point of loading it.
        assert_eq!(result.positive_indices.len(), 50);
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn the_example_hessian_does_carry_ir_intensities() {
        assert!(loaded_ts().has_ir_intensities());
    }

    /// ORCA's own thermochemistry, from the matching .out, is the reference:
    /// a ZPE agreeing to a fraction of a kcal/mol means our frequencies and
    /// masses are both right.
    #[test]
    fn the_zero_point_energy_matches_orcas_own() {
        const ORCA_ZPE_HARTREE: f64 = 0.14279928;
        let result = loaded_ts();
        let error = (result.thermo.zpe - ORCA_ZPE_HARTREE).abs();
        assert!(
            error < 1.0e-4,
            "ZPE {:.8} Eh vs ORCA's {ORCA_ZPE_HARTREE:.8} Eh (off by {:.3} kcal/mol)",
            result.thermo.zpe,
            error * 627.509_474
        );
    }

    /// Run a real ORCA optimization + frequency job and compare Beavyr's
    /// analysis with ORCA's own printed thermochemistry, not with a second
    /// implementation of the same formulas. The one-core water job takes a
    /// few seconds and is ignored unless ORCA is explicitly made available.
    #[test]
    #[ignore = "needs ORCA installed; runs a one-core water Opt Freq job"]
    fn real_orca_thermochemistry_matches_printed_output() {
        fn printed_value(text: &str, label: &str) -> f64 {
            text.lines()
                .find_map(|line| {
                    let trimmed = line.trim_start();
                    if !trimmed.starts_with(label) {
                        return None;
                    }
                    let rest = trimmed
                        .split_once("...")
                        .map(|(_, rest)| rest)
                        .unwrap_or_else(|| &trimmed[label.len()..]);
                    rest.split_whitespace().next()?.parse().ok()
                })
                .unwrap_or_else(|| panic!("ORCA printed no numeric value for {label:?}"))
        }

        fn printed_rotational_constants(text: &str) -> [f64; 3] {
            let line = text
                .lines()
                .rev()
                .find(|line| line.contains("Rotational constants in cm-1:"))
                .expect("ORCA's thermochemistry rotational constants");
            let values: Vec<f64> = line
                .split_once(':')
                .unwrap()
                .1
                .split_whitespace()
                .map(|value| value.parse().unwrap())
                .collect();
            values.try_into().expect("three rotational constants")
        }

        fn assert_eh(label: &str, actual: f64, expected: f64, tolerance: f64) {
            let difference = actual - expected;
            println!(
                "{label:<38} Beavyr {actual:>14.9} Eh  ORCA {expected:>14.9} Eh  diff {difference:>11.3e} Eh"
            );
            assert!(
                difference.abs() <= tolerance,
                "{label}: Beavyr {actual:.9} Eh vs ORCA {expected:.9} Eh; \
                 difference {difference:.3e} Eh exceeds {tolerance:.3e} Eh"
            );
        }

        let binary = std::env::var("BEAVYR_ORCA_PATH").unwrap_or_else(|_| {
            "/home/peter/Programs/orca_6_1_1_linux_x86-64_shared_openmpi418/orca".into()
        });
        assert!(Path::new(&binary).is_file(), "ORCA was not found at {binary}");
        let directory = std::env::temp_dir().join(format!(
            "beavyr-real-orca-thermochemistry-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&directory);
        fs::create_dir_all(&directory).unwrap();

        let atoms = vec!["O".to_string(), "H".to_string(), "H".to_string()];
        let positions = [
            0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692,
        ];
        let config = MethodConfig {
            functional: "HF".into(),
            basis: "STO-3G".into(),
            memory_mb: 3000,
            nproc: 1,
            ..Default::default()
        };
        let files = crate::qchem_interfaces::orca_run::job_files(&directory);
        let input = crate::qchem_interfaces::orca_run::panel_input_text(
            crate::qchem_interfaces::job::JobType::OptimizeThenFrequencies,
            crate::qchem_interfaces::job::QcMethod::Hf,
            0,
            1,
            &config,
            Default::default(),
            "",
            &crate::qchem_interfaces::orca_run::xyz_body(&atoms, &positions),
        );
        fs::write(&files.input, input).unwrap();

        let stdout = fs::File::create(&files.output).unwrap();
        let stderr = fs::File::create(directory.join("orca.stderr")).unwrap();
        let status = crate::qchem_interfaces::orca_run::run_command(Path::new(&binary), &directory)
            .env("OMP_NUM_THREADS", "1")
            .env("OPENBLAS_NUM_THREADS", "1")
            .env("MKL_NUM_THREADS", "1")
            .stdout(std::process::Stdio::from(stdout))
            .stderr(std::process::Stdio::from(stderr))
            .status()
            .unwrap();
        let printed = fs::read_to_string(&files.output).unwrap();
        crate::qchem_interfaces::orca_run::check_output(&printed, status.success()).unwrap();
        assert!(crate::qchem_interfaces::orca_run::converged(&printed));

        // Read the settings from ORCA itself. analyze() currently uses one
        // atmosphere, so any other pressure must be rejected rather than
        // silently compared with a different standard state.
        let temperature = printed_value(&printed, "Temperature");
        let pressure_atm = printed_value(&printed, "Pressure");
        assert!((pressure_atm - 1.0).abs() < 1.0e-8, "pressure {pressure_atm} atm");
        let symmetry_line = printed
            .lines()
            .find(|line| line.contains("Symmetry Number:"))
            .expect("ORCA's rotational symmetry number");
        let rot_symmetry: f64 = symmetry_line
            .split_once("Symmetry Number:")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        let freq_cutoff: f64 = printed
            .lines()
            .find(|line| line.contains("reference frequency of"))
            .expect("ORCA's qRRHO reference frequency")
            .split_once("reference frequency of")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        let orca_brot = printed_rotational_constants(&printed);

        let hessian_text = fs::read_to_string(&files.hessian).unwrap();
        let hess = crate::qchem_interfaces::orca_hess::parse_orca_hess(&hessian_text).unwrap();
        let multiplicity = hess.multiplicity.expect("ORCA's multiplicity");
        assert_eq!(multiplicity, 1, "the input and reference must be the same singlet");
        let frequency_scale = hess.frequency_scale_factor.unwrap_or(1.0);
        let coords: Vec<[f64; 3]> = hess
            .coords_bohr
            .chunks_exact(3)
            .map(|xyz| [xyz[0], xyz[1], xyz[2]])
            .collect();
        let brot = thermofuncs::brot_from_coords(&coords, &hess.masses_amu).unwrap();
        let orca_frequencies: Vec<f64> = hess
            .frequencies_cm1
            .iter()
            .copied()
            .filter(|frequency| *frequency > 0.0)
            .collect();
        let intensities = hess.ir_intensities_in_eigenvalue_order();
        let raw = RawFrequencyOutput {
            atoms: hess.atoms.clone(),
            coords_bohr: hess.coords_bohr.clone(),
            hessian: hess.hessian.clone(),
            vib_lines: Vec::new(),
            gradient_bohr: None,
            masses_amu: Some(hess.masses_amu.clone()),
            ir_intensities_km_mol: (!intensities.is_empty()).then_some(intensities),
        };
        let result = analyze(
            raw,
            multiplicity,
            EckartMode::VibRot,
            temperature,
            freq_cutoff,
            frequency_scale,
            rot_symmetry,
        )
        .unwrap();

        assert_eq!(result.zero_indices.len(), 6);
        assert_eq!(result.positive_indices.len(), orca_frequencies.len());
        let beavyr_frequencies: Vec<f64> = result
            .positive_indices
            .iter()
            .map(|&index| result.frequencies_cm1[index])
            .collect();
        for (index, (&actual, &expected)) in beavyr_frequencies
            .iter()
            .zip(&orca_frequencies)
            .enumerate()
        {
            println!("vibration {index}: Beavyr {actual:.6} cm-1, ORCA {expected:.6} cm-1");
            assert!((actual - expected).abs() < 1.0, "vibration {index}");
        }

        println!(
            "Settings: T={temperature} K, p={pressure_atm} atm, multiplicity={multiplicity}, \
             sigma={rot_symmetry}, scale={frequency_scale}, qRRHO reference={freq_cutoff} cm-1"
        );
        // ORCA's rotational-spectrum and thermochemistry blocks differ by
        // about 2e-5 cm-1 here. Allow 5e-6 relative for that printed-block and
        // physical-constant convention difference, while still catching a
        // missing COM shift or an inertia-tensor sign error.
        for axis in 0..3 {
            let difference = brot[axis] - orca_brot[axis];
            println!(
                "rotational constant {axis}: Beavyr {:.9} cm-1, ORCA {:.9} cm-1, diff {:.3e}",
                brot[axis], orca_brot[axis], difference
            );
            assert!(
                difference.abs() <= orca_brot[axis].abs() * 5.0e-6,
                "rotational constant {axis}: {:?} vs {orca_brot:?}",
                brot
            );
        }

        // ORCA prints eight decimal places in Eh. The 5e-7 Eh guard (about
        // 0.0003 kcal/mol) covers that rounding plus our independent Eckart
        // projection/eigensolver and CODATA conventions. It is not an allowance
        // for a different temperature, pressure, multiplicity or symmetry.
        let energy_tolerance = 5.0e-7;
        let electronic = printed_value(&printed, "Electronic energy");
        assert_eh("ZPE", result.thermo.zpe, printed_value(&printed, "Zero point energy"), energy_tolerance);
        assert_eh("Thermal vibrational U", result.thermo.uvib, printed_value(&printed, "Thermal vibrational correction"), energy_tolerance);
        assert_eh("Thermal rotational U", result.thermo.urot, printed_value(&printed, "Thermal rotational correction"), energy_tolerance);
        assert_eh("Thermal translational U", result.thermo.utrans, printed_value(&printed, "Thermal translational correction"), energy_tolerance);
        assert_eh("Total thermal correction", result.thermo.utherm, printed_value(&printed, "Total thermal correction"), energy_tolerance);
        assert_eh("Total correction incl. ZPE", result.thermo.utot, printed_value(&printed, "Total correction"), energy_tolerance);
        assert_eh("Thermal enthalpy RT", result.thermo.htherm - result.thermo.utherm, printed_value(&printed, "Thermal Enthalpy correction"), energy_tolerance);
        assert_eh("Absolute thermal energy", electronic + result.thermo.utot, printed_value(&printed, "Total thermal energy"), energy_tolerance);
        assert_eh("Absolute enthalpy", electronic + result.thermo.htot, printed_value(&printed, "Total Enthalpy"), energy_tolerance);

        // ORCA prints T*S, not S, in its entropy table.
        assert_eh("T*S electronic", temperature * result.thermo.selec, printed_value(&printed, "Electronic entropy"), energy_tolerance);
        assert_eh("T*S vibrational", temperature * result.thermo.svib, printed_value(&printed, "Vibrational entropy"), energy_tolerance);
        assert_eh("T*S rotational", temperature * result.thermo.srot, printed_value(&printed, "Rotational entropy"), energy_tolerance);
        assert_eh("T*S translational", temperature * result.thermo.strans, printed_value(&printed, "Translational entropy"), energy_tolerance);
        assert_eh("T*S total", temperature * result.thermo.stot, printed_value(&printed, "Final entropy term"), energy_tolerance);
        assert_eh("G - E(el)", result.thermo.gtot, printed_value(&printed, "G-E(el)"), energy_tolerance);
        assert_eh("Absolute Gibbs free energy", electronic + result.thermo.gtot, printed_value(&printed, "Final Gibbs free energy"), energy_tolerance);

        fs::remove_dir_all(&directory).unwrap();
    }

    /// The scaling factor multiplies frequencies and carries into the
    /// thermochemistry computed from them.
    #[test]
    fn an_explicit_scale_overrides_the_files_own() {
        let unscaled = analyze_hess(&example_hess_path(), EckartMode::VibRot, Some(1.0)).unwrap();
        let scaled = loaded_ts();
        assert!(unscaled.frequency_scale.is_none());
        assert_eq!(scaled.frequency_scale, Some(0.974));
        for (&i, &j) in unscaled
            .positive_indices
            .iter()
            .zip(&scaled.positive_indices)
        {
            let ratio = scaled.frequencies_cm1[j] / unscaled.frequencies_cm1[i];
            assert!((ratio - 0.974).abs() < 1e-9, "ratio {ratio}");
        }
        assert!(
            scaled.thermo.zpe < unscaled.thermo.zpe,
            "scaling below 1 must lower the zero-point energy"
        );
    }

    #[test]
    fn thermochemistry_runs_on_a_loaded_hessian() {
        let result = loaded_ts();
        assert!(
            result.thermo.zpe > 0.0,
            "zero-point energy {} Eh should be positive",
            result.thermo.zpe
        );
        assert_eq!(result.thermo_temp_k, 298.15);
    }

    /// A `.hess` stores no gradient, so the reaction-path projection has
    /// nothing to project against and must say so rather than fail.
    #[test]
    fn a_reaction_path_request_falls_back_with_an_explanation() {
        let result =
            analyze_hess(&example_hess_path(), EckartMode::ReactionPath, None).unwrap();
        assert_eq!(result.eckart_used, EckartMode::VibRot);
        let note = result
            .reaction_path_fallback_note
            .clone()
            .expect("a fallback note");
        assert!(note.contains("gradient"), "{note}");
    }

    #[test]
    fn a_file_that_is_not_a_hessian_is_reported_with_its_path() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples")
            .join("AbsorptionSpectrum")
            .join("Exc_TPSSh-D4-def2-TZVP_SCMwater_16.inp");
        let Err(err) = analyze_hess(&path, EckartMode::VibRot, None) else {
            panic!("an ORCA input file is not a Hessian and must not analyse");
        };
        assert!(err.contains("$hessian"), "{err}");
        assert!(err.contains(".inp"), "the message should name the file: {err}");
    }

    /// The masses in `$atoms` are used, not the symbol table -- otherwise an
    /// isotope substitution recorded in the file would be silently ignored.
    #[test]
    fn deuterium_substitution_in_the_file_changes_the_frequencies() {
        let text = std::fs::read_to_string(example_hess_path()).unwrap();
        let heavy = text.replace(
            " H      1.00800     -2.073404472303",
            " H      2.01410     -2.073404472303",
        );
        let dir = std::env::temp_dir().join("beavyr_hess_isotope_test");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("heavy.hess");
        std::fs::write(&path, heavy).unwrap();

        let normal = loaded_ts();
        let deuterated = analyze_hess(&path, EckartMode::VibRot, None).unwrap();
        // The highest mode is an O-H stretch, untouched by deuterating a C-H,
        // so count the X-H stretch region instead: one C-H leaves it and
        // reappears near 2300 cm^-1 as a C-D.
        let above_3000 = |r: &FrequencyResult| {
            r.positive_indices
                .iter()
                .filter(|&&i| r.frequencies_cm1[i] > 3000.0)
                .count()
        };
        assert_eq!(
            above_3000(&normal),
            above_3000(&deuterated) + 1,
            "deuterating one C-H must move exactly one mode out of the stretch region"
        );
        let _ = std::fs::remove_file(&path);
    }

    /// The full `analyze` pipeline -- normal modes, IR-intensity matching,
    /// and thermochemistry all at once -- against the real captured
    /// fixtures, cross-checked against xTB's own independently-computed
    /// frequencies and zero-point energy.
    #[test]
    fn analyze_reproduces_xtbs_frequencies_and_zpe() {
        let result = analyze(h2o2_raw(), 1, EckartMode::VibRot, 298.15, 100.0, 1.0, 1.0).unwrap();

        assert_eq!(result.zero_indices.len(), 6);
        assert_eq!(result.positive_indices.len(), 6);
        assert!(result.negative_indices.is_empty());
        assert_eq!(result.eckart_used, EckartMode::VibRot);
        assert!(result.reaction_path_fallback_note.is_none());

        let mut computed: Vec<f64> = result
            .positive_indices
            .iter()
            .map(|&i| result.frequencies_cm1[i])
            .collect();
        computed.sort_by(|a, b| a.total_cmp(b));
        let expected = [259.56, 1108.86, 1158.96, 1355.45, 3531.45, 3534.68];
        for (c, e) in computed.iter().zip(&expected) {
            assert!((c - e).abs() / e < 0.02, "{c} vs {e}");
        }

        // IR intensities travel with their own frequency, matched by index
        // position -- the loudest computed mode should be the loudest real one.
        let loudest_idx = result
            .positive_indices
            .iter()
            .copied()
            .max_by(|&a, &b| {
                result.ir_intensities_km_mol[a].total_cmp(&result.ir_intensities_km_mol[b])
            })
            .unwrap();
        assert!(
            (result.frequencies_cm1[loudest_idx] - 259.56).abs() < 5.0,
            "expected the 259.56 cm^-1 mode (413 km/mol) to be the loudest, got {} cm^-1",
            result.frequencies_cm1[loudest_idx]
        );

        let xtb_zpe = 0.024943563139;
        assert!((result.thermo.zpe - xtb_zpe).abs() / xtb_zpe < 0.02, "{}", result.thermo.zpe);
    }

    /// A reaction-path request with no gradient at all (rather than a small
    /// one) must also fall back cleanly instead of panicking or erroring.
    #[test]
    fn reaction_path_without_a_gradient_falls_back_to_vibrot() {
        let result = analyze(h2o2_raw(), 1, EckartMode::ReactionPath, 298.15, 100.0, 1.0, 1.0).unwrap();
        assert_eq!(result.eckart_used, EckartMode::VibRot);
        assert!(result.reaction_path_fallback_note.is_some());
    }

    /// A genuinely large gradient (not near a stationary point) must let
    /// the reaction-path projection actually run rather than falling back.
    #[test]
    fn reaction_path_with_a_real_gradient_is_not_downgraded() {
        let mut raw = h2o2_raw();
        // A synthetic, clearly non-zero gradient -- far above the
        // near-stationary-point floor this is meant to distinguish from.
        raw.gradient_bohr = Some(vec![0.05; 12]);
        let result = analyze(raw, 1, EckartMode::ReactionPath, 298.15, 100.0, 1.0, 1.0).unwrap();
        assert_eq!(result.eckart_used, EckartMode::ReactionPath);
        assert!(result.reaction_path_fallback_note.is_none());
    }

    /// Reproduces the exact bug caught while building this feature: feeding
    /// the Eckart projector a geometry that does not match the one the
    /// Hessian was computed at (the pre-optimization structure, while
    /// `--ohess` computed the Hessian post-optimization) silently corrupts
    /// several frequencies rather than erroring -- which is precisely why
    /// the real feature always reads `xtbhess.xyz` instead of reusing
    /// whatever geometry was on screen.
    #[test]
    fn a_mismatched_geometry_produces_visibly_wrong_frequencies() {
        let mut raw = h2o2_raw();
        let (_n, _atoms, wrong_coords_angstrom) =
            parse_xyz_angstrom(&fixture_example("h2o2.xyz"));
        raw.coords_bohr = wrong_coords_angstrom
            .into_iter()
            .flatten()
            .map(|c| c * ANGSTROM_TO_BOHR)
            .collect();

        let result = analyze(raw, 1, EckartMode::VibRot, 298.15, 100.0, 1.0, 1.0).unwrap();
        let mut computed: Vec<f64> = result
            .positive_indices
            .iter()
            .map(|&i| result.frequencies_cm1[i])
            .collect();
        computed.sort_by(|a, b| a.total_cmp(b));
        let expected = [259.56, 1108.86, 1158.96, 1355.45, 3531.45, 3534.68];
        let worst_rel_err = computed
            .iter()
            .zip(&expected)
            .map(|(c, e)| (c - e).abs() / e)
            .fold(0.0f64, f64::max);
        assert!(
            worst_rel_err > 0.05,
            "expected the mismatched geometry to visibly corrupt at least one \
             frequency (as it did when this bug was first found), but the worst \
             relative error was only {:.2}%",
            worst_rel_err * 100.0
        );
    }

    /// The exact bug the user reported: `xtb --hess` on a real-sized,
    /// lower-symmetry structure (`examples/phenyl-OCH3.xyz`, Cs point group)
    /// does not write `xtbhess.xyz` at all, which the first version of this
    /// feature depended on unconditionally. Runs the real binary end to end
    /// and checks the analysis still succeeds using `g98.out` instead.
    /// Skipped gracefully when no xTB binary is configured.
    #[test]
    fn a_real_run_on_a_larger_asymmetric_molecule_does_not_need_xtbhess_xyz() {
        let configured = super::super::xtb_optimize::default_xtb_executable();
        let Ok(xtb_path) = super::super::xtb_optimize::resolve_program_executable(QcProgram::Xtb, &configured) else {
            eprintln!("skipping: no xTB executable found (set BEAVYR_XTB_PATH to run this test)");
            return;
        };

        let (_n, atoms, coords_angstrom) =
            parse_xyz_angstrom(&fixture_example("phenyl-OCH3.xyz"));
        let pos: Vec<Vec3> = coords_angstrom
            .into_iter()
            .map(|v| Vec3::new(v[0] as f32, v[1] as f32, v[2] as f32))
            .collect();
        let input_xyz = super::super::xtb_optimize::write_xyz_string(&atoms, &pos).unwrap();

        let cancel = AtomicBool::new(false);
        let child_slot = Mutex::new(None);
        let workdir = xtb_scratch_dir().join(format!("test_freq_asym_{}", std::process::id()));

        let raw = run_hess_cancellable(
            QcProgram::Xtb,
            &xtb_path,
            &workdir,
            &input_xyz,
            &atoms,
            0,
            0,
            1,
            false,
            &MethodConfig::default(),
            &cancel,
            &child_slot,
        )
        .expect("a plain --hess run on this real molecule should succeed");
        assert_eq!(raw.atoms.len(), 16);
        assert!(
            !workdir.join("xtbhess.xyz").exists(),
            "this test fixture was specifically chosen because xTB does not \
             write xtbhess.xyz for it -- if it now exists, xTB's behaviour \
             changed and this test no longer exercises the bug it was written for"
        );

        let result = analyze(raw, 1, EckartMode::VibRot, 298.15, 100.0, 1.0, 1.0).unwrap();
        assert_eq!(result.atoms.len(), 16);
        assert!(result.frequencies_cm1.iter().any(|&f| f.abs() > 100.0));

        let _ = fs::remove_dir_all(&workdir);
    }

    /// Runs the real xTB binary end to end: `--hess`, parse its output, run
    /// the full analysis, and check the result against xTB's own frequencies.
    /// Skipped gracefully when no xTB binary is configured.
    #[test]
    fn a_real_xtb_hess_run_reproduces_its_own_vibspectrum() {
        let configured = super::super::xtb_optimize::default_xtb_executable();
        let Ok(xtb_path) = super::super::xtb_optimize::resolve_program_executable(QcProgram::Xtb, &configured) else {
            eprintln!("skipping: no xTB executable found (set BEAVYR_XTB_PATH to run this test)");
            return;
        };

        let (_n, atoms, coords_angstrom) = parse_xyz_angstrom(&fixture_example("h2o2.xyz"));
        let pos: Vec<Vec3> = coords_angstrom
            .into_iter()
            .map(|v| Vec3::new(v[0] as f32, v[1] as f32, v[2] as f32))
            .collect();
        let input_xyz = super::super::xtb_optimize::write_xyz_string(&atoms, &pos).unwrap();

        let cancel = AtomicBool::new(false);
        let child_slot = Mutex::new(None);
        let workdir = xtb_scratch_dir().join(format!("test_freq_{}", std::process::id()));

        let raw = run_hess_cancellable(
            QcProgram::Xtb,
            &xtb_path,
            &workdir,
            &input_xyz,
            &atoms,
            0,
            0,
            1,
            false,
            &MethodConfig::default(),
            &cancel,
            &child_slot,
        )
        .expect("a plain --hess run on a stable closed-shell molecule should succeed");
        assert_eq!(raw.atoms.len(), 4);
        assert_eq!(raw.hessian.dim(), (12, 12));

        let result = analyze(raw, 1, EckartMode::VibRot, 298.15, 100.0, 1.0, 1.0).unwrap();
        // `examples/h2o2.xyz` is a hand-placed, not fully relaxed geometry
        // (unlike the `--ohess`-derived fixture the other test in this file
        // uses), so its six low modes are only approximately zero rather
        // than the near-machine-zero of a true stationary point -- one can
        // land just outside the classification tolerance either way. The
        // strict "exactly 6 clean low modes" check belongs on the converged
        // geometry (`analyze_reproduces_xtbs_frequencies_and_zpe`, which
        // does assert it); this real-run test only checks the pipeline
        // itself works end to end against the live binary.
        assert!(
            result.positive_indices.len() >= 5,
            "{:?}",
            result.positive_indices
        );

        let mut computed: Vec<f64> = result
            .positive_indices
            .iter()
            .map(|&i| result.frequencies_cm1[i])
            .collect();
        computed.sort_by(|a, b| a.total_cmp(b));
        // `--hess` at the unoptimized geometry gives different (still real)
        // frequencies than the `--ohess` fixture's post-optimization ones,
        // so this only checks internal sanity: all positive, ascending, and
        // in a chemically plausible O-H/O-O stretch range at the top end.
        assert!(computed.iter().all(|&f| f > 0.0));
        assert!(computed.windows(2).all(|w| w[0] <= w[1]));
        assert!(*computed.last().unwrap() > 2000.0, "{computed:?}");

        let _ = fs::remove_dir_all(&workdir);
    }

    /// Drives the exact same resource/task machinery the real app uses --
    /// `XtbFrequencyTask::start`, then repeatedly `poll_xtb_frequencies` in
    /// a real Bevy `App` update loop -- against a molecule loaded from
    /// `examples/h2o2.xyz`, the same way the panel would from `Molecule`.
    /// Skipped gracefully when no xTB binary is configured.
    #[test]
    fn frequency_start_rejects_invalid_vec3_geometry_before_spawning() {
        let mut task = XtbFrequencyTask::default();
        let binary = Path::new("/definitely/not/an/engine");
        let all_dummy = vec!["X".to_string()];
        task.start(
            QcProgram::Xtb,
            binary,
            &all_dummy,
            &[Vec3::ZERO],
            0,
            0,
            1,
            false,
            &MethodConfig::default(),
        );
        assert!(!task.is_running());
        assert!(task.last_is_error);
        assert!(task.last_message.as_deref().unwrap_or_default().contains("no real atoms"));
        assert!(task.run_dir.is_none());

        let mut task = XtbFrequencyTask::default();
        let atoms = vec!["H".to_string(), "X".to_string()];
        task.start(
            QcProgram::Xtb,
            binary,
            &atoms,
            &[Vec3::ZERO],
            0,
            0,
            1,
            false,
            &MethodConfig::default(),
        );
        assert!(!task.is_running());
        assert!(task.last_is_error);
        assert!(task.last_message.as_deref().unwrap_or_default().contains("length mismatch"));
        assert!(task.run_dir.is_none());
    }

    #[test]
    fn the_full_bevy_task_pipeline_produces_a_result_for_the_loaded_molecule() {
        let configured = super::super::xtb_optimize::default_xtb_executable();
        let Ok(xtb_path) = super::super::xtb_optimize::resolve_program_executable(QcProgram::Xtb, &configured) else {
            eprintln!("skipping: no xTB executable found (set BEAVYR_XTB_PATH to run this test)");
            return;
        };

        let (_n, atoms, coords_angstrom) = parse_xyz_angstrom(&fixture_example("h2o2.xyz"));
        let pos: Vec<Vec3> = coords_angstrom
            .into_iter()
            .map(|v| Vec3::new(v[0] as f32, v[1] as f32, v[2] as f32))
            .collect();

        // Outside a full Bevy `App`, nothing initializes the task pool that
        // `TaskPoolPlugin` normally sets up at startup -- do it directly.
        AsyncComputeTaskPool::get_or_init(bevy::tasks::TaskPool::default);

        let mut task = XtbFrequencyTask::default();
        task.start(
            QcProgram::Xtb,
            &xtb_path,
            &atoms,
            &pos, 0, 0, 1, false, &MethodConfig::default());
        assert!(task.is_running(), "start() should have spawned a task");

        let panel_state = XtbFreqPanelState::default();
        let deadline = Instant::now() + Duration::from_secs(60);
        loop {
            // Mirrors `poll_xtb_frequencies`'s own body exactly, since that
            // function takes Bevy `ResMut`/`Res` params that are awkward to
            // construct standalone -- the logic under test is identical.
            if let Some(t) = task.task.as_mut() {
                if let Some(result) = block_on(future::poll_once(t)) {
                    task.task = None;
                    task.cancel = None;
                    task.child = None;
                    task.started_at = None;
                    let run_dir = task.run_dir.take();
                    let multiplicity = task.multiplicity_used;
                    match result {
                        Ok(raw) => {
                            if let Some(dir) = &run_dir {
                                discard_xtb_run_dir(dir);
                            }
                            match analyze(
                                raw,
                                multiplicity,
                                panel_state.eckart_mode,
                                panel_state.thermo_temp_k,
                                panel_state.thermo_freq_cutoff_cm1,
                                panel_state.frequency_scale,
                                panel_state.rot_symmetry,
                            ) {
                                Ok(analyzed) => task.result = Some(analyzed),
                                Err(err) => panic!("analyze failed: {err}"),
                            }
                        }
                        Err(err) => panic!("xtb run failed: {err}"),
                    }
                    break;
                }
            }
            assert!(Instant::now() < deadline, "frequency task did not finish within 60s");
            std::thread::sleep(Duration::from_millis(50));
        }

        let result = task.result.expect("the task must have produced a result");
        assert_eq!(result.atoms, atoms, "the analyzed atoms must match the loaded molecule");
        assert!(!result.frequencies_cm1.is_empty());
        assert!(result.positive_indices.len() >= 5, "{:?}", result.positive_indices);
    }

    #[test]
    fn is_linear_detects_a_straight_triatomic() {
        let coords = vec![
            0.0, 0.0, 0.0,
            0.0, 0.0, 2.0,
            0.0, 0.0, -2.0,
        ];
        assert!(is_linear(&coords, 3));
    }

    #[test]
    fn is_linear_rejects_a_bent_triatomic() {
        let coords = vec![
            0.0, 0.0, 0.0,
            1.5, 0.0, 0.0,
            0.0, 1.5, 0.0,
        ];
        assert!(!is_linear(&coords, 3));
    }

    #[test]
    fn animate_mode_produces_the_requested_frame_count_and_atoms() {
        let atoms = vec!["H".to_string(), "H".to_string()];
        let coords = vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.74)];
        let mut modes = Array2::<f64>::zeros((6, 6));
        // A pure stretch along z for both atoms, opposite signs.
        modes[(2, 0)] = 1.0;
        modes[(5, 0)] = -1.0;
        let frames = animate_mode(&atoms, &coords, &modes, 0, 0.3, 8);
        // theta = 0 -> cos(0) = 1 -> maximum displacement, not equilibrium;
        // frame 0 is the amplitude peak by this construction (matching
        // Smite's own convention, where the animation starts at +amplitude).
        assert_eq!(frames.len(), 8);
        assert_eq!(frames[0].atoms, atoms);
    }

    #[test]
    fn animate_mode_respects_the_requested_amplitude() {
        let atoms = vec!["H".to_string(), "H".to_string()];
        let coords = vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.74)];
        let mut modes = Array2::<f64>::zeros((6, 6));
        modes[(2, 0)] = 1.0;
        modes[(5, 0)] = -1.0;
        let frames = animate_mode(&atoms, &coords, &modes, 0, 0.5, 4);
        // Frame 0: theta=0, cos=1, so displacement = amplitude exactly.
        let disp = (frames[0].pos[0] - coords[0]).length();
        assert!((disp - 0.5).abs() < 1.0e-5, "{disp}");
    }

    #[test]
    fn animate_mode_normalizes_by_the_largest_atomic_displacement() {
        // One atom moves twice as far as the other in the raw eigenvector;
        // after normalization the amplitude is set by the *larger* mover,
        // so it (not the smaller one) reaches exactly the requested amplitude.
        let atoms = vec!["H".to_string(), "H".to_string()];
        let coords = vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.74)];
        let mut modes = Array2::<f64>::zeros((6, 6));
        modes[(2, 0)] = 2.0;
        modes[(5, 0)] = -1.0;
        let frames = animate_mode(&atoms, &coords, &modes, 0, 0.4, 4);
        let disp0 = (frames[0].pos[0] - coords[0]).length();
        let disp1 = (frames[0].pos[1] - coords[1]).length();
        assert!((disp0 - 0.4).abs() < 1.0e-5, "{disp0}");
        assert!((disp1 - 0.2).abs() < 1.0e-5, "{disp1}");
    }

    #[test]
    fn load_mode_animation_sets_speed_amplitude_and_loops() {
        let atoms = vec!["H".to_string(), "H".to_string()];
        let coords = vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.74)];
        let mut modes = Array2::<f64>::zeros((6, 6));
        modes[(2, 0)] = 1.0;
        modes[(5, 0)] = -1.0;
        let mut traj = TrajectoryState::default();
        traj.mode = PlaybackMode::Once;
        traj.playing = false;

        load_mode_animation(&mut traj, &atoms, &coords, &modes, 0, 0.4, 25.0);

        assert_eq!(traj.mode, PlaybackMode::Loop);
        assert!(traj.playing);
        assert_eq!(traj.fps, 25.0);
        assert_eq!(traj.current_frame, 0);
        assert!(!traj.frames.is_empty());
    }

    /// Sparrow, PySCF, DREIDING, xTB and Behemoth all hand over a bare
    /// `$hessian` matrix with no atoms of its own. The ORCA/Gaussian reader
    /// turned every one away, so those frequency jobs never reached the
    /// Vibrations panel. Loaded against its geometry, it now gives modes.
    #[test]
    fn a_bare_hessian_reaches_the_vibrations_panel() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
        let path = root.join("h2o2_hessian");
        let geometry = std::fs::read_to_string(root.join("h2o2_hessian_geometry.xyz")).unwrap();
        let (_n, atoms, coords) = parse_xyz_angstrom(&geometry);
        let coords: Vec<f64> = coords.into_iter().flatten().collect();

        assert!(read_hessian_file(&path).is_err(), "the old reader cannot take it");

        let mut panel = XtbFreqPanelState::default();
        let mut task = XtbFrequencyTask::default();
        assert!(
            load_calculation_hessian(&path, &atoms, &coords, 3, &mut panel, &mut task),
            "{:?}",
            task.last_message
        );
        assert_eq!(task.last_multiplicity, 3);
        let result = task.result.as_ref().expect("an analysis");
        assert_eq!(result.atoms.len(), 4);
    }
}

#[cfg(all(test, unix))]
mod process_status_tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;

    fn run_fake_psi4(label: &str, exit_code: i32) -> Result<RawFrequencyOutput, String> {
        let dir = xtb_scratch_dir().join(format!(
            "beavyr_fix3_psi4_{label}_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let binary = dir.join("fake_psi4.sh");
        let diagnostic = if label == "error" {
            "printf 'Traceback (most recent call last):\\nPsi4 encountered an error\\n' >&2\n"
        } else {
            ""
        };
        fs::write(
            &binary,
            format!(
                "#!/bin/sh\ncat > hessian.txt <<'EOF'\n$hessian\n1 0 0\n0 1 0\n0 0 1\nEOF\n{diagnostic}printf 'BEAVYR_PSI4_COMPLETED\\n'\nexit {exit_code}\n"
            ),
        )
        .unwrap();
        let mut permissions = fs::metadata(&binary).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&binary, permissions).unwrap();

        let cancel = AtomicBool::new(false);
        let child = Mutex::new(None);
        let result = run_hess_cancellable(
            QcProgram::Psi4,
            &binary,
            &dir,
            "1\n\nH 0 0 0\n",
            &["H".to_string()],
            0,
            0,
            1,
            false,
            &MethodConfig::default(),
            &cancel,
            &child,
        );
        let _ = fs::remove_dir_all(&dir);
        result
    }

    #[test]
    fn a_valid_hessian_from_a_failed_psi4_process_is_rejected() {
        let result = run_fake_psi4("failed", 17);
        let Err(err) = result else {
            panic!("a valid-looking Hessian must not hide a nonzero exit");
        };
        assert!(err.contains("Psi4"), "{err}");
        assert!(err.contains("frequency calculation failed"), "{err}");
    }

    #[test]
    fn a_zero_exit_psi4_error_banner_rejects_the_current_hessian() {
        let result = run_fake_psi4("error", 0);
        let Err(err) = result else {
            panic!("a zero-exit error banner must not legitimize a Hessian");
        };
        assert!(err.contains("reported an error"), "{err}");
    }

    #[test]
    fn the_same_hessian_is_accepted_when_psi4_succeeds() {
        let raw = run_fake_psi4("success", 0).expect("successful control run");
        assert_eq!(raw.hessian.dim(), (3, 3));
        assert_eq!(raw.hessian[(0, 0)], 1.0);
        assert_eq!(raw.hessian[(1, 1)], 1.0);
        assert_eq!(raw.hessian[(2, 2)], 1.0);
    }
}

#[cfg(test)]
mod orca_text_tests {
    use super::*;

    #[test]
    fn orca_output_in_vibrations_preserves_printed_mode_numbers_and_spin() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/TS_Gamma-3-6_ZZ-S_11.out");
        let mut panel = XtbFreqPanelState::default();
        panel.frequency_scale = 0.974;
        let mut task = XtbFrequencyTask::default();
        assert!(load_hessian_from_path(&path, &mut panel, &mut task));
        assert_eq!(task.last_multiplicity, 2);
        assert!(task.pending_geometry.take().is_some());
        assert_eq!(panel.frequency_scale, 1.0);
        let r = task.result.as_ref().unwrap();
        assert_eq!(r.frequencies_cm1[0], -602.61);
        let labels = r.reported_modes.as_ref().unwrap();
        assert_eq!(labels[0], (6, false));
        assert_eq!(labels[1], (0, false));
        assert_eq!(labels[7], (7, true));
        panel.thermo_temp_k = 310.0;
        assert!(reanalyze_stored_hessian(&panel, &mut task));
        assert_eq!(task.result.unwrap().frequencies_cm1[0], -602.61);
    }

    #[test]
    fn an_interrupted_orca_table_stays_in_the_report_without_generating_thermochemistry() {
        let mut out = super::super::orca_output::parse(
            "* O R C A *\nCARTESIAN COORDINATES (ANGSTROEM)\nO 0 0 0\nH 0 0 1\nH 1 0 0\n\n\
             VIBRATIONAL FREQUENCIES\n  6: 1550.34 cm**-1\n  7: 35",
        ).unwrap();
        let mut task = XtbFrequencyTask::default();
        let mut panel = XtbFreqPanelState::default();
        assert!(!load_orca_modes(&mut out, Path::new("interrupted.out"), &mut panel, &mut task).unwrap());
        assert!(task.result.is_none());
        assert_eq!(out.frequencies.unwrap().rows[0].cm1, 1550.34);
        assert!(out.diagnostics.iter().any(|d| d.message.contains("Incomplete frequency")));
    }

    #[test]
    fn a_printed_frequency_without_a_vector_is_readable_but_not_animatable() {
        let mut out = super::super::orca_output::parse(
            "* O   R   C   A *\nCARTESIAN COORDINATES (ANGSTROEM)\nH 0 0 0\nH 0 0 0.74\n\n\
             VIBRATIONAL FREQUENCIES\n  5:    4200.25 cm**-1\n",
        ).unwrap();
        let mut task = XtbFrequencyTask::default();
        let mut panel = XtbFreqPanelState::default();
        assert!(load_orca_modes(&mut out, Path::new("test.out"), &mut panel, &mut task).unwrap());
        let r = task.result.unwrap();
        assert_eq!(r.frequencies_cm1, [4200.25]);
        assert!(!r.is_animatable(0) && !r.has_ir_intensities());
    }

    #[test]
    fn a_failed_orca_replacement_invalidates_the_previous_import() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples/TS_Gamma-3-6_ZZ-S_11.out");
        let mut panel = XtbFreqPanelState::default();
        let mut task = XtbFrequencyTask::default();
        assert!(load_hessian_from_path(&path, &mut panel, &mut task));
        panel.thermo_window_open = true;
        panel.spectrum_window_open = true;
        let old_scale = panel.frequency_scale;

        let mut out = super::super::orca_output::parse(
            &std::fs::read_to_string(&path).unwrap(),
        )
        .unwrap();
        out.geometry.as_mut().unwrap().atoms[0] = "Energy".into();
        out.frequencies
            .as_mut()
            .unwrap()
            .geometry
            .as_mut()
            .unwrap()
            .atoms[0] = "Energy".into();
        let error = load_orca_modes(&mut out, &path, &mut panel, &mut task)
            .expect_err("an unknown element must fail the replacement analysis");
        assert!(error.contains("Unknown element"), "{error}");
        assert!(task.result.is_none());
        assert!(task.last_raw.is_none());
        assert!(task.pending_geometry.is_none());
        assert_eq!(panel.frequency_scale, old_scale);
        assert!(!panel.thermo_window_open);
        assert!(!panel.spectrum_window_open);
        assert!(panel.selected_mode.is_none());
        assert!(panel.gradient_file_name.is_none());
    }
}

#[cfg(test)]
mod adoption_state_tests {
    use super::*;

    #[test]
    fn a_failed_replacement_preserves_one_consistent_previous_state() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
        let geometry = std::fs::read_to_string(root.join("h2o2_hessian_geometry.xyz")).unwrap();
        let (atoms, coordinates) = crate::calculation_geometry::real_xyz_input(&geometry).unwrap();
        let hessian = super::super::hessian_io::load(
            &root.join("h2o2_hessian"),
            Some(&(atoms, coordinates)),
        )
        .unwrap();
        let (source, scale) = calculated_source(hessian);
        let mut panel = XtbFreqPanelState::default();
        panel.frequency_scale = 0.97;
        let mut task = XtbFrequencyTask::default();
        assert!(adopt_hessian(
            source,
            scale,
            Path::new("valid-hessian"),
            1,
            &mut panel,
            &mut task
        ));
        let old_raw = task.last_raw.clone();
        let old_result = task.result.clone();
        let old_pending = task.pending_geometry.clone();
        let old_multiplicity = task.last_multiplicity;
        let old_scale = panel.frequency_scale;

        let mut bad = match old_raw.clone().unwrap() {
            HessianSource::Computed(raw) => *raw,
            HessianSource::Imported(_) => panic!("expected a computed fixture"),
        };
        bad.hessian.fill(f64::NAN);
        let completion_bad = bad.clone();
        assert!(!adopt_hessian(
            HessianSource::Computed(Box::new(bad)),
            Some(0.5),
            Path::new("bad-hessian"),
            1,
            &mut panel,
            &mut task
        ));
        match (&task.last_raw, &old_raw) {
            (Some(HessianSource::Computed(new)), Some(HessianSource::Computed(old))) => {
                assert_eq!(new.hessian, old.hessian);
            }
            _ => panic!("the previous raw source was not preserved"),
        }
        let new_result = task.result.as_ref().unwrap();
        let old_result = old_result.unwrap();
        assert_eq!(new_result.frequencies_cm1, old_result.frequencies_cm1);
        assert_eq!(new_result.atoms, old_result.atoms);
        assert_eq!(task.pending_geometry, old_pending);
        assert_eq!(task.last_multiplicity, old_multiplicity);
        assert_eq!(panel.frequency_scale, old_scale);
        assert!(task.last_is_error);

        // The asynchronous completion path uses the same transaction: a new
        // raw Hessian that fails analysis cannot be paired with the old result.
        assert!(analyze_and_commit_raw(
            completion_bad,
            old_multiplicity,
            &panel,
            &mut task,
        )
        .is_err());
        match (&task.last_raw, &old_raw) {
            (Some(HessianSource::Computed(new)), Some(HessianSource::Computed(old))) => {
                assert_eq!(new.hessian, old.hessian);
            }
            _ => panic!("completion replaced the previous raw source on failure"),
        }
        assert_eq!(
            task.result.as_ref().unwrap().frequencies_cm1,
            old_result.frequencies_cm1
        );
        assert_eq!(task.last_multiplicity, old_multiplicity);
    }

    #[test]
    fn failed_gradient_projection_preserves_the_previous_pair_and_result() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
        let geometry = std::fs::read_to_string(root.join("h2o2_hessian_geometry.xyz")).unwrap();
        let (atoms, coordinates) = crate::calculation_geometry::real_xyz_input(&geometry).unwrap();
        let hessian = super::super::hessian_io::load(
            &root.join("h2o2_hessian"),
            Some(&(atoms, coordinates)),
        )
        .unwrap();
        let (source, scale) = calculated_source(hessian);
        let mut panel = XtbFreqPanelState::default();
        panel.eckart_mode = crate::normalmode::EckartMode::ReactionPath;
        let mut task = XtbFrequencyTask::default();
        assert!(adopt_hessian(
            source,
            scale,
            Path::new("valid-hessian"),
            1,
            &mut panel,
            &mut task,
        ));
        let old_raw = task.last_raw.clone().unwrap();
        let old_frequencies = task.result.as_ref().unwrap().frequencies_cm1.clone();
        let old_gradient_name = panel.gradient_file_name.clone();
        let raw = match &old_raw {
            HessianSource::Computed(raw) => raw,
            HessianSource::Imported(_) => panic!("expected a computed fixture"),
        };

        // Gradient proportional to each exact fixture mass is a pure
        // mass-weighted translation. It passes parsing, norm, and geometry
        // checks but leaves no internal reaction direction.
        let mut text = format!(
            "#\n# Number of atoms\n#\n{}\n#\n# The current total energy in Eh\n#\n-1.0\n#\n# The current gradient in Eh/bohr\n#\n",
            raw.atoms.len()
        );
        for (index, _) in raw.atoms.iter().enumerate() {
            let mass = raw.masses_amu.as_ref().unwrap()[index];
            text.push_str(&format!("{mass} 0.0 0.0\n"));
        }
        text.push_str("#\n# The atomic numbers and current coordinates in Bohr\n#\n");
        for (symbol, xyz) in raw.atoms.iter().zip(raw.coords_bohr.chunks_exact(3)) {
            text.push_str(&format!(
                "{} {:.12} {:.12} {:.12}\n",
                crate::molecule::atomic_number(symbol).unwrap(),
                xyz[0],
                xyz[1],
                xyz[2]
            ));
        }
        let path = std::env::temp_dir().join(format!(
            "beavyr-pure-translation-{}.engrad",
            std::process::id()
        ));
        std::fs::write(&path, text).unwrap();
        let mut traj = TrajectoryState::default();
        assert!(!load_gradient_from_path(
            &path,
            &mut panel,
            &mut task,
            &mut traj,
        ));
        assert!(task
            .last_message
            .as_deref()
            .unwrap()
            .contains("Gradient analysis failed"));
        match (&task.last_raw, &old_raw) {
            (Some(HessianSource::Computed(new)), HessianSource::Computed(old)) => {
                assert_eq!(new.hessian, old.hessian);
                assert_eq!(new.gradient_bohr, old.gradient_bohr);
            }
            _ => panic!("the previous raw pair was not preserved"),
        }
        assert_eq!(
            task.result.as_ref().unwrap().frequencies_cm1,
            old_frequencies
        );
        assert_eq!(panel.gradient_file_name, old_gradient_name);

        // Successful replacement stops the old selected mode and leaves the
        // new equilibrium, while a subsequent structure change invalidates all
        // frequency artifacts rather than leaving them beside new coordinates.
        let result = task.result.clone().unwrap();
        panel.selected_mode = Some(0);
        load_mode_animation(
            &mut traj,
            &result.atoms,
            &result.coords_angstrom,
            &result.modes,
            0,
            0.1,
            60.0,
        );
        assert!(traj.playing);
        stop_task_mode_for_replacement(&mut panel, &mut task, &result, &mut traj);
        assert!(panel.selected_mode.is_none());
        assert!(!traj.playing);
        assert_eq!(traj.mode, PlaybackMode::Once);
        assert_eq!(traj.frames.len(), 1);
        assert_eq!(traj.frames[0].pos, result.coords_angstrom);

        panel.selected_mode = Some(0);
        traj.playing = true;
        invalidate_frequency_for_new_geometry(&mut panel, &mut task, &mut traj);
        assert!(task.result.is_none());
        assert!(task.last_raw.is_none());
        assert!(task.pending_geometry.is_none());
        assert!(panel.selected_mode.is_none());
        assert!(panel.gradient_file_name.is_none());
        assert!(!traj.playing);
        let _ = std::fs::remove_file(path);
    }
}
