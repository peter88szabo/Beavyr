//! Cancellable energy and gradient evaluations shared by scans and MECP.
use super::*;
use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;
use crate::optimizer::traits::Objective;
use crate::qchem_interfaces::so3lr_worker;
pub(super) struct Evaluator<'a> {
    pub(super) program: QcProgram,
    pub(super) method: Option<QcMethod>,
    pub(super) binary: &'a Path,
    pub(super) dir: &'a Path,
    pub(super) atoms: &'a [String],
    pub(super) charge: i32,
    pub(super) multiplicity: i32,
    pub(super) config: &'a MethodConfig,
    pub(super) cancel: &'a AtomicBool,
    pub(super) child: &'a Mutex<Option<Child>>,
    pub(super) evaluations: usize,
    pub(super) cached: Option<(Vec<f64>, f64, Option<Vec<f64>>)>,
    pub(super) so3lr: Option<so3lr_worker::Worker<'a>>,
}
impl Evaluator<'_> {
    fn evaluate(&mut self, x: &[f64], gradient: bool) -> anyhow::Result<(f64, Option<Vec<f64>>)> {
        // This boundary can be called directly by optimizers; do not log or
        // construct a worker for an all-dummy/misaligned atom slice.
        crate::calculation_geometry::ensure_real_atoms(self.atoms)
            .map_err(anyhow::Error::msg)?;
        if self.cancel.load(Ordering::SeqCst) {
            anyhow::bail!("Cancelled.");
        }
        if x.len() != self.atoms.len() * 3 || x.iter().any(|v| !v.is_finite()) {
            anyhow::bail!("Invalid calculation geometry.");
        }
        if let Some((old, e, g)) = &self.cached {
            if old == x && (!gradient || g.is_some()) {
                return Ok((*e, g.clone()));
            }
        }
        self.evaluations += 1;
        let (energy, grad) = if self.program == QcProgram::So3lr {
            if self.so3lr.is_none() {
                crate::qchem_panel::calculation_record::append(self.dir, &format!(
                    "Loading {} for Beavyr…", self.config.so3lr.model.keyword()));
                self.so3lr = Some(so3lr_worker::Worker::calculator(
                    self.dir, self.atoms, x, self.charge, self.multiplicity, self.config, self.child,
                )?);
            }
            let (energy, grad) = self.so3lr.as_ref().unwrap().evaluate(self.evaluations, x, self.cancel)?;
            // ASE computes both in one call, even on line-search energy trials.
            (energy, Some(grad))
        } else {
            self.single_job(x, gradient)?
        };
        if !energy.is_finite() {
            anyhow::bail!("{} returned a non-finite energy", self.program.label());
        }
        if let Some(values) = &grad {
            if values.len() != self.atoms.len() * 3
                || values.iter().any(|value| !value.is_finite())
            {
                anyhow::bail!("{} returned an invalid gradient", self.program.label());
            }
        }
        crate::qchem_panel::calculation_record::append(self.dir, &format!(
            "Evaluation {}: energy = {:.14} Hartree{}", self.evaluations, energy,
            grad.as_ref().map(|g| format!(", gradient norm = {:.8} Hartree/bohr", g.iter().map(|v| v * v).sum::<f64>().sqrt())).unwrap_or_default()));
        self.cached = Some((x.to_vec(), energy, grad.clone()));
        Ok((energy, grad))
    }

    fn single_job(&self, x: &[f64], gradient: bool) -> anyhow::Result<(f64, Option<Vec<f64>>)> {
        let dir = self.dir.join(format!("evaluation_{:06}", self.evaluations));
        let coords: Vec<f64> = x.iter().map(|v| v * BOHR_TO_ANGSTROM).collect();
        let job = if gradient {
            JobType::Gradient
        } else {
            JobType::SinglePoint
        };
        let generated = if self.program == QcProgram::PySCF {
            Some(pyscf_script(
                job,
                self.method.unwrap(),
                self.charge,
                self.multiplicity,
                self.config,
                self.atoms,
                &coords,
            ))
        } else {
            None
        };
        crate::qchem_panel::calculation_record::append(self.dir, &format!(
            "{}: evaluation {} ({})", dir.display(), self.evaluations, job.label()));
        let output = run_cancellable(
            self.program,
            self.method,
            job,
            self.binary,
            &dir,
            self.atoms,
            &coords,
            self.charge,
            self.multiplicity,
            self.config,
            Default::default(),
            false,
            generated.as_deref(),
            self.cancel,
            self.child,
        )
        .map_err(anyhow::Error::msg)?;
        if output.converged == Some(false) || output.log.contains("SCF NOT CONVERGED") {
            anyhow::bail!("{} did not converge at this geometry", self.program.label());
        }
        let energy = output
            .energetics
            .final_energy_hartree
            .filter(|e| e.is_finite())
            .ok_or_else(|| anyhow::anyhow!("{} returned no finite energy", self.program.label()))?;
        let grad = if gradient {
            let path = if matches!(self.program, QcProgram::Behemoth | QcProgram::Xtb) {
                dir.join("energy")
            } else {
                dir.clone()
            };
            Some(
                crate::qchem_interfaces::gradient::read_with_geometry(
                    self.program,
                    &path,
                    self.atoms,
                    x,
                    &output.log,
                )
                .map_err(anyhow::Error::msg)?
                .1,
            )
        } else {
            None
        };
        Ok((energy, grad))
    }
}
fn copy_validated_gradient(
    grad: Option<Vec<f64>>,
    g: &mut [f64],
    expected: usize,
) -> anyhow::Result<()> {
    if g.len() != expected {
        anyhow::bail!(
            "Gradient buffer length mismatch: got {}, expected {}",
            g.len(),
            expected
        );
    }
    let grad = grad.ok_or_else(|| anyhow::anyhow!("Backend returned no gradient"))?;
    if grad.len() != expected {
        anyhow::bail!(
            "Backend gradient length mismatch: got {}, expected {}",
            grad.len(),
            expected
        );
    }
    if grad.iter().any(|value| !value.is_finite()) {
        anyhow::bail!("Backend returned a non-finite gradient");
    }
    g.copy_from_slice(&grad);
    Ok(())
}

impl Objective for Evaluator<'_> {
    fn energy(&mut self, x: &[f64]) -> anyhow::Result<f64> {
        Ok(self.evaluate(x, false)?.0)
    }
    fn gradient(&mut self, x: &[f64], g: &mut [f64]) -> anyhow::Result<()> {
        self.energy_gradient(x, g)?;
        Ok(())
    }
    fn energy_gradient(&mut self, x: &[f64], g: &mut [f64]) -> anyhow::Result<f64> {
        let expected = self.atoms.len() * 3;
        if g.len() != expected {
            anyhow::bail!(
                "Gradient buffer length mismatch: got {}, expected {}; backend was not called",
                g.len(),
                expected
            );
        }
        let (e, grad) = self.evaluate(x, true)?;
        copy_validated_gradient(grad, g, expected)?;
        Ok(e)
    }
}
pub(super) fn pyscf_script(
    job: JobType,
    method: QcMethod,
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    atoms: &[String],
    coords: &[f64],
) -> String {
    crate::qchem_interfaces::pyscf_run::panel_script_text(
        job,
        method,
        charge,
        multiplicity,
        config,
        Default::default(),
        false,
        atoms,
        coords,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;
    use std::sync::atomic::AtomicBool;
    use std::sync::Mutex;

    #[test]
    fn wrong_caller_gradient_buffers_fail_before_backend_work() {
        let atoms = vec!["H".to_string()];
        let binary = Path::new("/definitely/not/an/engine");
        let dir = Path::new("/definitely/not/a/beavyr-test-directory");
        let config = MethodConfig::default();
        let cancel = AtomicBool::new(false);
        let child = Mutex::new(None);
        let mut evaluator = Evaluator {
            program: QcProgram::Xtb,
            method: None,
            binary,
            dir,
            atoms: &atoms,
            charge: 0,
            multiplicity: 1,
            config: &config,
            cancel: &cancel,
            child: &child,
            evaluations: 0,
            cached: None,
            so3lr: None,
        };
        let x = [0.0; 3];
        for length in [2, 4] {
            let mut gradient = vec![0.0; length];
            let error = evaluator.energy_gradient(&x, &mut gradient).unwrap_err();
            assert!(error.to_string().contains("buffer length"), "{error}");
            assert!(error.to_string().contains("backend was not called"), "{error}");
        }
        assert_eq!(evaluator.evaluations, 0);
    }

    #[test]
    fn missing_wrong_length_and_nonfinite_backend_gradients_are_errors() {
        let mut gradient = [42.0; 3];
        let error = copy_validated_gradient(None, &mut gradient, 3).unwrap_err();
        assert!(error.to_string().contains("no gradient"), "{error}");
        assert_eq!(gradient, [42.0; 3]);

        for invalid in [
            vec![0.0; 2],
            vec![0.0; 4],
            vec![0.0, f64::NAN, 0.0],
            vec![0.0, f64::INFINITY, 0.0],
        ] {
            let error = copy_validated_gradient(Some(invalid), &mut gradient, 3).unwrap_err();
            assert!(
                error.to_string().contains("length mismatch")
                    || error.to_string().contains("non-finite"),
                "{error}"
            );
            assert_eq!(gradient, [42.0; 3], "an error must not partially overwrite output");
        }

        copy_validated_gradient(Some(vec![1.0, 2.0, 3.0]), &mut gradient, 3).unwrap();
        assert_eq!(gradient, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn dummy_atom_slices_fail_before_evaluation_or_logging() {
        for atoms in [vec!["X".to_string()], vec!["H".to_string(), "X".to_string()]] {
            let root = std::env::temp_dir().join(format!(
                "beavyr-dummy-evaluator-{}-{}",
                std::process::id(),
                atoms.len()
            ));
            let _ = std::fs::remove_dir_all(&root);
            let config = MethodConfig::default();
            let cancel = AtomicBool::new(false);
            let child = Mutex::new(None);
            let mut evaluator = Evaluator {
                program: QcProgram::Xtb,
                method: None,
                binary: Path::new("/definitely/not/an/engine"),
                dir: &root,
                atoms: &atoms,
                charge: 0,
                multiplicity: 1,
                config: &config,
                cancel: &cancel,
                child: &child,
                evaluations: 0,
                cached: None,
                so3lr: None,
            };
            let coordinates = vec![0.0; atoms.len() * 3];
            assert!(evaluator.energy(&coordinates).is_err());
            assert_eq!(evaluator.evaluations, 0);
            assert!(!root.exists());
        }
    }
}
