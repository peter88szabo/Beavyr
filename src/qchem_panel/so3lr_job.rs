//! SO3LR jobs use the same cancellable Python launch and output handoff as PySCF.
use super::*;
use crate::qchem_interfaces::{gradient, hessian_io, so3lr_run as so3lr};

#[cfg(test)]
#[path = "so3lr_tests.rs"]
mod tests;

#[allow(clippy::too_many_arguments)]
pub(super) fn run(
    job: JobType,
    dir: &Path,
    atoms: &[String],
    coords: &[f64],
    charge: i32,
    multiplicity: i32,
    config: &MethodConfig,
    custom: Option<&str>,
    cancel: &AtomicBool,
    child: &Mutex<Option<Child>>,
) -> Result<QcRunOutput, String> {
    let generated;
    let input = match custom {
        Some(text) => text,
        None => {
            generated = so3lr::script_text(job, charge, multiplicity, config, atoms, coords)?;
            &generated
        }
    };
    so3lr::write_script(dir, input)?;
    let out = dir.join("so3lr.out");
    let err = dir.join("so3lr.err");
    let mut command = so3lr::command(dir, false);
    command
        .stdout(fs::File::create(&out).map_err(|e| e.to_string())?)
        .stderr(fs::File::create(&err).map_err(|e| e.to_string())?);
    if !spawn_and_wait(command, "SO3LR", cancel, child)?.success() {
        return Err(so3lr::failure(&err));
    }
    let log = fs::read_to_string(out).map_err(|e| e.to_string())?;
    results(job, dir, atoms, log)
}

fn results(job: JobType, dir: &Path, atoms: &[String], log: String) -> Result<QcRunOutput, String> {
    let energy = so3lr::energy(&log)?;
    let read = |file: &str| {
        fs::read_to_string(dir.join(file)).map_err(|e| format!("Cannot read SO3LR {file}: {e}"))
    };
    let (symbols, _) = hessian_io::geometry(&read(so3lr::FINAL)?)?;
    if symbols != atoms {
        return Err("The SO3LR result has different atoms from the submitted geometry.".into());
    }
    let mut saveable = vec![
        ("SO3LR input", dir.join(so3lr::SCRIPT)),
        ("SO3LR output", dir.join("so3lr.out")),
        ("Final geometry (.xyz)", dir.join(so3lr::FINAL)),
    ];
    let (converged, trajectory_text) = if job.produces_trajectory() {
        let converged = so3lr::convergence(&log)?;
        let text = read(so3lr::TRAJECTORY)?;
        let frames = crate::trajectory::parse_multi_xyz(&text)?;
        let energies = crate::qchem_interfaces::behemoth::parse_trajectory_energies(&text);
        if frames.is_empty()
            || frames.len() != energies.len()
            || energies.iter().any(|e| !e.is_finite())
            || frames
                .iter()
                .any(|frame| frame.atoms != atoms || frame.pos.iter().any(|p| !p.is_finite()))
        {
            return Err("SO3LR returned an invalid FIRE trajectory.".into());
        }
        saveable.push(("FIRE trajectory", dir.join(so3lr::TRAJECTORY)));
        (Some(converged), Some(text))
    } else {
        (None, None)
    };
    let has_hessian =
        (job.produces_frequencies() || job == JobType::Hessian) && converged != Some(false);
    if job == JobType::Gradient || has_hessian {
        gradient::read(QcProgram::So3lr, dir, atoms.len(), &log)?;
        saveable.push(("Gradient (Turbomole $grad)", dir.join(so3lr::GRADIENT)));
    }
    if has_hessian {
        // hessian_output::prepare validates the matrix against final.xyz and
        // produces the same self-contained interchange file as the other codes.
        saveable.push(("Hessian ($hessian)", dir.join(so3lr::HESSIAN)));
    }
    Ok(QcRunOutput {
        program: QcProgram::So3lr,
        job,
        log,
        trajectory_text,
        converged,
        hessian_path: (has_hessian && job.produces_frequencies()).then(|| dir.join(so3lr::HESSIAN)),
        energetics: Energetics {
            final_energy_hartree: Some(energy),
            ..Default::default()
        },
        scf: Vec::new(),
        molden_path: None,
        scan: None,
        saveable,
        kept_dir: Some(dir.to_path_buf()),
    })
}
