//! Cancellable energy/gradient calls for RDA and constrained NEB images.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Child, Stdio};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Duration;

use anyhow::{bail, Context, Result};

use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;
use crate::optimizer::traits::Objective;
use crate::qchem_interfaces::{gradient, method, program::QcProgram, so3lr_worker::Worker};

#[derive(Default)]
pub struct RunControl {
    pub cancelled: AtomicBool,
    pub evaluations: AtomicUsize,
    pub latest_energy: Mutex<Option<f64>>,
    pub stage: Mutex<Option<&'static str>>,
    child: Mutex<Option<Child>>,
}

impl RunControl {
    pub fn cancel(&self) {
        self.cancelled.store(true, Ordering::Relaxed);
        if let Ok(mut slot) = self.child.lock() {
            if let Some(child) = slot.as_mut() {
                // Reaping happens on the worker; cancelling must not block the UI.
                let _ = child.kill();
            }
        }
    }

    pub fn check(&self) -> Result<()> {
        if self.cancelled.load(Ordering::Relaxed) {
            bail!("TS generation cancelled.");
        }
        Ok(())
    }
}

#[derive(Clone)]
pub struct BackendConfig {
    pub program: QcProgram,
    pub binary: PathBuf,
    pub method: method::MethodConfig,
    pub charge: i32,
    pub multiplicity: i32,
}

pub struct EnergyGradient<'a> {
    config: BackendConfig,
    atoms: Vec<String>,
    workdir: PathBuf,
    control: &'a RunControl,
    cached: Option<(Vec<f64>, f64, Vec<f64>)>,
    so3lr: Option<Worker<'a>>,
}

impl<'a> EnergyGradient<'a> {
    pub fn new(
        config: BackendConfig,
        atoms: Vec<String>,
        workdir: PathBuf,
        control: &'a RunControl,
    ) -> Self {
        Self {
            config,
            atoms,
            workdir,
            control,
            cached: None,
            so3lr: None,
        }
    }

    fn evaluate(&mut self, x: &[f64]) -> Result<(f64, Vec<f64>)> {
        crate::calculation_geometry::ensure_real_atoms(&self.atoms)
            .map_err(anyhow::Error::msg)?;
        self.control.check()?;
        let expected = self.atoms.len().checked_mul(3).context("Too many atoms")?;
        if x.len() != expected || x.iter().any(|v| !v.is_finite()) {
            bail!("The optimizer requested an invalid geometry.");
        }
        if let Some((previous, energy, gradient)) = &self.cached {
            if previous == x {
                return Ok((*energy, gradient.clone()));
            }
        }
        let (energy, gradient) = if self.config.program == QcProgram::So3lr {
            if self.so3lr.is_none() {
                self.so3lr = Some(Worker::calculator(
                    &self.workdir,
                    &self.atoms,
                    x,
                    self.config.charge,
                    self.config.multiplicity,
                    &self.config.method,
                    &self.control.child,
                )?);
            }
            let id = self.control.evaluations.fetch_add(1, Ordering::Relaxed) + 1;
            let result = self
                .so3lr
                .as_ref()
                .unwrap()
                .evaluate(id, x, &self.control.cancelled);
            self.control.check()?;
            result?
        } else {
            self.single_job(x)?
        };
        if !energy.is_finite()
            || gradient.len() != x.len()
            || gradient.iter().any(|v| !v.is_finite())
        {
            bail!("The backend returned an invalid energy or gradient.");
        }
        if let Ok(mut last) = self.control.latest_energy.lock() {
            *last = Some(energy);
        }
        self.cached = Some((x.to_vec(), energy, gradient.clone()));
        Ok((energy, gradient))
    }

    fn single_job(&self, x: &[f64]) -> Result<(f64, Vec<f64>)> {
        gradient::prepare(
            self.config.program,
            &self.workdir,
            &self.atoms,
            x,
            self.config.charge,
            self.config.multiplicity,
            &self.config.method,
        )
        .map_err(anyhow::Error::msg)?;

        let mut command = gradient::command(
            self.config.program,
            &self.config.binary,
            &self.workdir,
            self.config.charge,
            self.config.multiplicity,
            &self.config.method,
        )
        .map_err(anyhow::Error::msg)?;

        let stdout_path = self.workdir.join("gradient.stdout");
        let stderr_path = self.workdir.join("gradient.stderr");
        command
            .stdout(Stdio::from(fs::File::create(&stdout_path)?))
            .stderr(Stdio::from(fs::File::create(&stderr_path)?));
        self.control.check()?;
        let child = command
            .spawn()
            .with_context(|| format!("Could not start {}", self.config.program.label()))?;
        *self
            .control
            .child
            .lock()
            .map_err(|_| anyhow::anyhow!("Process state lock failed"))? = Some(child);
        self.control.evaluations.fetch_add(1, Ordering::Relaxed);
        let status = loop {
            let mut slot = self
                .control
                .child
                .lock()
                .map_err(|_| anyhow::anyhow!("Process state lock failed"))?;
            if self.control.cancelled.load(Ordering::Relaxed) {
                if let Some(mut child) = slot.take() {
                    let _ = child.kill();
                    let _ = child.wait();
                }
                bail!("TS generation cancelled.");
            }
            let process = slot
                .as_mut()
                .context("Energy calculation process disappeared")?;
            if let Some(status) = process.try_wait()? {
                slot.take();
                break status;
            }
            drop(slot);
            std::thread::sleep(Duration::from_millis(40));
        };
        self.control.check()?;
        if !status.success() {
            let stderr = fs::read_to_string(&stderr_path).unwrap_or_default();
            let detail = stderr
                .lines()
                .rev()
                .find(|l| !l.trim().is_empty())
                .unwrap_or("see gradient.stdout and gradient.stderr");
            // A reaction path must use one energy surface throughout. Do not
            // fall back to a different method when a single point fails.
            bail!(
                "{} energy/gradient failed ({status}): {detail}",
                self.config.program.label()
            );
        }
        let stdout = fs::read_to_string(&stdout_path)?;
        if self.config.program == QcProgram::Orca {
            // ORCA can report error termination while exiting zero. A valid-
            // looking .engrad beside that output is not a successful evaluation.
            crate::qchem_interfaces::orca_run::check_output(&stdout, status.success())
                .map_err(anyhow::Error::msg)?;
        }
        gradient::read_with_geometry(
            self.config.program,
            &self.workdir,
            &self.atoms,
            x,
            &stdout,
        )
        .map_err(anyhow::Error::msg)
    }
}

impl Objective for EnergyGradient<'_> {
    fn energy(&mut self, x: &[f64]) -> Result<f64> {
        Ok(self.evaluate(x)?.0)
    }

    fn gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<()> {
        self.energy_gradient(x, grad)?;
        Ok(())
    }

    fn energy_gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<f64> {
        if grad.len() != x.len() {
            bail!("Gradient buffer has the wrong size.");
        }
        let (energy, gradient) = self.evaluate(x)?;
        grad.copy_from_slice(&gradient);
        Ok(energy)
    }
}

pub fn xyz(atoms: &[String], q_bohr: &[f64], comment: &str) -> String {
    let mut text = format!("{}\n{comment}\n", atoms.len());
    for (atom, q) in atoms.iter().zip(q_bohr.as_chunks::<3>().0) {
        text.push_str(&format!(
            "{atom:<3} {:16.10} {:16.10} {:16.10}\n",
            q[0] * BOHR_TO_ANGSTROM,
            q[1] * BOHR_TO_ANGSTROM,
            q[2] * BOHR_TO_ANGSTROM
        ));
    }
    text
}

pub fn save_text(path: &Path, text: &str) -> Result<()> {
    fs::write(path, text).with_context(|| format!("Could not save {}", path.display()))
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;

    #[test]
    fn orca_error_termination_rejects_a_valid_looking_engrad_on_zero_exit() {
        let root = std::env::temp_dir().join(format!(
            "beavyr-ts-orca-error-termination-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let binary = root.join("fake-orca");
        fs::write(
            &binary,
            r#"#!/bin/sh
cat > orca_job.engrad <<'EOF'
#
# Number of atoms
#
1
#
# The current total energy in Eh
#
-1.0
#
# The current gradient in Eh/bohr
#
0.0
0.0
0.0
#
# The atomic numbers and current coordinates in Bohr
#
1 0.0 0.0 0.0
EOF
printf 'SCF NOT CONVERGED AFTER 125 CYCLES\nORCA finished by error termination in SCF\n'
exit 0
"#,
        )
        .unwrap();
        fs::set_permissions(&binary, fs::Permissions::from_mode(0o700)).unwrap();
        let control = RunControl::default();
        let config = BackendConfig {
            program: QcProgram::Orca,
            binary,
            method: method::MethodConfig::default(),
            charge: 0,
            multiplicity: 1,
        };
        let objective = EnergyGradient::new(
            config,
            vec!["H".to_string()],
            root.join("run"),
            &control,
        );
        let error = objective
            .single_job(&[0.0; 3])
            .expect_err("error termination must invalidate the adjacent engrad")
            .to_string();
        assert!(error.contains("ORCA stopped with an error"), "{error}");
        assert!(error.contains("NOT CONVERGED"), "{error}");
        let _ = fs::remove_dir_all(&root);
    }
}
