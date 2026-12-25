//! Re-ranking conformers with xTB's GFN2.
//!
//! The search itself has to run on DREIDING: it needs tens of thousands of energies, and an
//! external program costs a process launch for each. Re-ranking is the opposite shape of problem.
//! Only the conformers that survived are re-optimised -- a few dozen, a few hundred xTB calls,
//! minutes -- and that is worth doing, because relative conformer energies are precisely where a
//! generic force field is weakest. DREIDING is reliable about which shapes *exist* and much less
//! so about their order.
//!
//! GFN2-xTB does the re-ranking. It is a semiempirical tight-binding method with a self-consistent
//! charge treatment, so unlike any force field it accounts for polarisation and for dispersion
//! from the electronic structure rather than from fitted pair terms. That is exactly what decides
//! conformer energies: an intramolecular hydrogen bond, a stacked pair of rings, a dipole that
//! prefers one torsion over another.
//!
//! Each conformer is optimised in its own scratch directory, so they can run at the same time.
//! That is what [`crate::qchem_interfaces::xtbrun::call_xtb_in`] exists for.

use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Result};

use crate::forcefield::dreiding::objective::{BOHR_TO_ANGSTROM, HARTREE_TO_KCAL};
use crate::optimizer::minimum_cartesian::{
    minimize_cartesian, CartesianMinimumMethod, CartesianMinimumOptions,
};
use crate::optimizer::traits::Objective;
use crate::qchem_interfaces::xtbrun::{call_xtb_in, QcInput, XtbCall};

use super::{Conformer, ConformerOutcome};

/// How many conformers to re-optimise unless the user says otherwise.
///
/// A default rather than a limit. Twenty-four covers the thermally accessible set for most
/// molecules -- at room temperature the twenty-fifth conformer of anything is usually far enough
/// up that its exact place in the list does not matter -- and it keeps the external cost in
/// minutes. Where that judgement is wrong, the field in the panel overrides it, up to every
/// conformer found.
pub const DEFAULT_REFINE_TOP: usize = 24;

fn validate_objective_geometry(atoms: &[String], coordinates_bohr: &[f64]) -> Result<()> {
    crate::calculation_geometry::ensure_real_atoms(atoms).map_err(anyhow::Error::msg)?;
    let expected = atoms.len().checked_mul(3).ok_or_else(|| anyhow!("Too many atoms"))?;
    if coordinates_bohr.len() != expected {
        bail!(
            "Coordinate length mismatch: got {}, expected {}",
            coordinates_bohr.len(),
            expected
        );
    }
    if coordinates_bohr.iter().any(|value| !value.is_finite()) {
        bail!("Coordinates must be finite");
    }
    Ok(())
}

fn validate_gradient_buffer(gradient: &[f64], atoms: &[String]) -> Result<()> {
    let expected = atoms.len().checked_mul(3).ok_or_else(|| anyhow!("Too many atoms"))?;
    if gradient.len() != expected {
        bail!(
            "Gradient buffer length mismatch: got {}, expected {}",
            gradient.len(),
            expected
        );
    }
    Ok(())
}

fn preflight_refinement(outcome: &ConformerOutcome, take: usize) -> Result<()> {
    if outcome.conformers.is_empty() || take == 0 {
        return Ok(());
    }
    if outcome.refined_with_xtb {
        bail!("This search has already been re-ranked with GFN2-xTB.");
    }
    crate::calculation_geometry::ensure_real_atoms(&outcome.atoms).map_err(anyhow::Error::msg)?;
    let expected = outcome.atoms.len().checked_mul(3).ok_or_else(|| anyhow!("Too many atoms"))?;
    for (index, conformer) in outcome.conformers.iter().take(take).enumerate() {
        if conformer.positions_angstrom.len() != expected
            || conformer.positions_angstrom.iter().any(|value| !value.is_finite())
        {
            bail!(
                "Conformer {} has an invalid geometry: expected {expected} finite coordinates, got {}.",
                index + 1,
                conformer.positions_angstrom.len()
            );
        }
    }
    Ok(())
}

/// An xTB calculation presented as an optimisable objective.
///
/// xTB already speaks bohr and Hartree, so unlike DREIDING there is nothing to convert.
///
/// Each instance owns a scratch directory, which is what allows several to run at once: xTB is
/// given fixed file names, so two calculations sharing a directory overwrite each other.
pub struct XtbObjective<'a> {
    workdir: PathBuf,
    atoms: &'a [String],
    input: QcInput,
    /// Counted so a caller can report how much external work something cost.
    pub calls: usize,
    /// Reject the whole optimisation if a step used the force-field retry.
    pub fell_back: bool,
}

impl<'a> XtbObjective<'a> {
    /// An objective evaluating `atoms` with xTB in `workdir`.
    ///
    /// `method_args` are passed to xTB as they stand -- `"--gfn 2 -P 1"` for GFN2 on one thread,
    /// `"--gfnff -P 1"` for the force field.
    pub fn new(
        workdir: PathBuf,
        atoms: &'a [String],
        binary: &std::path::Path,
        method_args: &str,
        charge: i32,
        multiplicity: i32,
    ) -> Self {
        Self {
            workdir,
            atoms,
            input: QcInput {
                path: binary.to_path_buf(),
                functional: String::new(),
                charge,
                multiplicity,
                additional: method_args.to_string(),
                wfu: false,
            },
            calls: 0,
            fell_back: false,
        }
    }

    fn evaluate(&mut self, x: &[f64], mode: &str) -> Result<XtbCall> {
        validate_objective_geometry(self.atoms, x)?;
        self.calls += 1;
        let call = call_xtb_in(&self.workdir, x, self.atoms, &self.input, mode)
            .map_err(anyhow::Error::msg)?;
        // Do not feed even one line-search step from a different surface into
        // an optimisation. The final energy alone cannot detect that switch.
        if call.fell_back {
            self.calls += 1;
            self.fell_back = true;
            anyhow::bail!("The requested xTB calculation failed. Its GFN-FF retry cannot be used for ranking.");
        }
        Ok(call)
    }
}

/// xTB arguments for GFN2 on a single thread, the level TStrail uses for pathway searches.
pub const GFN2_SINGLE_THREAD: &str = "--gfn 2 -P 1";

/// A Behemoth calculation presented as an optimisable objective.
///
/// The same shape as [`XtbObjective`], and for the same reason: Behemoth speaks bohr and Hartree,
/// so there is nothing to convert, and one call gives both the energy and the gradient.
///
/// Behemoth also has a conformer search of its own, which would be one process for the whole job
/// rather than one per gradient. Beavyr drives its own search instead because Beavyr's has since
/// gained ring puckering, wider generations and the Cartesian local optimiser -- so the extra
/// process launches buy a better search. Behemoth is fast enough for that to be affordable: a
/// TASI gradient on water is nine milliseconds of compute, so the launch dominates either way.
pub struct BehemothObjective<'a> {
    workdir: PathBuf,
    atoms: &'a [String],
    binary: PathBuf,
    method: crate::qchem_interfaces::method::MethodConfig,
    charge: i32,
    multiplicity: i32,
    /// Counted so a caller can report how much external work something cost.
    pub calls: usize,
}

impl<'a> BehemothObjective<'a> {
    pub fn new(
        workdir: PathBuf,
        atoms: &'a [String],
        binary: &Path,
        method: crate::qchem_interfaces::method::MethodConfig,
        charge: i32,
        multiplicity: i32,
    ) -> Self {
        Self {
            workdir,
            atoms,
            binary: binary.to_path_buf(),
            method,
            charge,
            multiplicity,
            calls: 0,
        }
    }

    /// One call, returning the energy and gradient together.
    fn evaluate(&mut self, x: &[f64]) -> Result<(f64, Vec<f64>)> {
        use crate::qchem_interfaces::behemoth::{gradient_command, parse_gradient};

        validate_objective_geometry(self.atoms, x)?;
        self.calls += 1;
        std::fs::create_dir_all(&self.workdir)
            .map_err(|e| anyhow!("could not create {}: {e}", self.workdir.display()))?;

        // Behemoth reads Å from an xyz file; the optimiser works in bohr.
        // Keep the QC boundary in f64 rather than rounding through Bevy Vec3.
        let angstrom: Vec<f64> = x.iter().map(|value| value * BOHR_TO_ANGSTROM).collect();
        let input_xyz = crate::qchem_interfaces::xtb_optimize::write_xyz_string_f64(
            self.atoms,
            &angstrom,
        )
        .map_err(|e| anyhow!("could not prepare the geometry: {e}"))?;
        let name = "geometry.xyz";
        std::fs::write(self.workdir.join(name), input_xyz)
            .map_err(|e| anyhow!("could not write the geometry: {e}"))?;

        let output = gradient_command(
            &self.binary,
            &self.workdir,
            name,
            self.charge,
            self.multiplicity,
            &self.method,
        )
        .output()
        .map_err(|e| anyhow!("could not run Behemoth: {e}"))?;
        if !output.status.success() {
            return Err(anyhow!(
                "Behemoth failed: {}",
                String::from_utf8_lossy(&output.stderr)
                    .lines()
                    .last()
                    .unwrap_or("no message")
            ));
        }
        let stdout = String::from_utf8_lossy(&output.stdout);
        parse_gradient(&stdout, self.atoms.len()).map_err(|e| anyhow!("{e}"))
    }
}

impl Objective for BehemothObjective<'_> {
    fn energy(&mut self, x: &[f64]) -> Result<f64> {
        self.evaluate(x).map(|(energy, _)| energy)
    }

    fn gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<()> {
        validate_gradient_buffer(grad, self.atoms)?;
        let (_, gradient) = self.evaluate(x)?;
        if gradient.len() != grad.len() || gradient.iter().any(|value| !value.is_finite()) {
            return Err(anyhow!(
                "Behemoth returned an invalid gradient for {} coordinates",
                grad.len()
            ));
        }
        grad.copy_from_slice(&gradient);
        Ok(())
    }

    fn energy_gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<f64> {
        validate_gradient_buffer(grad, self.atoms)?;
        let (energy, gradient) = self.evaluate(x)?;
        if gradient.len() != grad.len() || gradient.iter().any(|value| !value.is_finite()) {
            return Err(anyhow!(
                "Behemoth returned an invalid gradient for {} coordinates",
                grad.len()
            ));
        }
        grad.copy_from_slice(&gradient);
        Ok(energy)
    }
}

impl Objective for XtbObjective<'_> {
    fn energy(&mut self, x: &[f64]) -> Result<f64> {
        Ok(self.evaluate(x, "--dipole")?.energy)
    }

    fn gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<()> {
        self.energy_gradient(x, grad).map(|_| ())
    }

    fn energy_gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<f64> {
        validate_gradient_buffer(grad, self.atoms)?;
        let call = self.evaluate(x, "--grad")?;
        if call.gradient.len() != grad.len()
            || call.gradient.iter().any(|value| !value.is_finite())
        {
            return Err(anyhow!(
                "xTB returned an invalid gradient for {} coordinates",
                grad.len()
            ));
        }
        grad.copy_from_slice(&call.gradient);
        Ok(call.energy)
    }
}

/// Convergence for a refinement.
///
/// Looser than a publication geometry and deliberately so: the conformers arrive already relaxed
/// on DREIDING, so this only has to move them to the nearest GFN2 minimum and report its energy.
/// Every extra cycle is another process launch.
fn refine_options() -> CartesianMinimumOptions {
    CartesianMinimumOptions {
        method: CartesianMinimumMethod::Bfgs,
        max_cycles: 60,
        max_gradient: 5.0e-4,
        rms_gradient: 2.5e-4,
        verbosity: 0,
        ..CartesianMinimumOptions::default()
    }
}

/// Excluded geometries have no energy or population on the ranked surface.
#[derive(Debug, Clone)]
pub struct Unranked {
    pub original_rank: usize,
    pub positions_angstrom: Vec<f64>,
    pub reason: Exclusion,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Exclusion {
    OutsideLimit,
    ForceFieldRetry,
    Unconverged,
}

impl Exclusion {
    pub fn label(self) -> &'static str {
        match self {
            Self::OutsideLimit => "Outside refinement limit",
            Self::ForceFieldRetry => "GFN-FF fallback",
            Self::Unconverged => "GFN2 did not converge",
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct Refinement {
    pub refined: usize,
    pub xtb_calls: usize,
    pub reordered: usize,
}

/// The UI and CLI use a fresh scratch tree for every refinement, including
/// a retry of the same search after an external program error.
pub fn rerank(
    outcome: &mut ConformerOutcome,
    binary: &Path,
    charge: i32,
    multiplicity: i32,
    take: usize,
) -> Result<Refinement> {
    if outcome.conformers.is_empty() || take == 0 {
        return Ok(Refinement::default());
    }
    // Validate every selected geometry before allocating the scratch tree.
    preflight_refinement(outcome, take)?;
    let scratch = super::ExternalScratch::new().map_err(anyhow::Error::msg)?;
    refine_with_xtb(outcome, binary, &scratch.0, charge, multiplicity, take)
}

/// Commit the new ranking only when comparable GFN2 minima are available.
/// Keep excluded structures separately, with their original search geometry.
pub fn refine_with_xtb(
    outcome: &mut ConformerOutcome,
    binary: &Path,
    scratch: &Path,
    charge: i32,
    multiplicity: i32,
    take: usize,
) -> Result<Refinement> {
    if outcome.conformers.is_empty() || take == 0 {
        return Ok(Refinement::default());
    }
    // Do not let an earlier valid conformer launch work before a later
    // malformed selected geometry is discovered.
    preflight_refinement(outcome, take)?;

    let mut ranked = Vec::with_capacity(take.min(outcome.conformers.len()));
    let mut unranked = Vec::new();
    let mut calls = 0;
    for (index, conformer) in outcome.conformers.iter().enumerate() {
        let exclude = |reason| Unranked {
            original_rank: index + 1,
            positions_angstrom: conformer.positions_angstrom.clone(),
            reason,
        };
        if index >= take {
            unranked.push(exclude(Exclusion::OutsideLimit));
            continue;
        }
        let mut objective = XtbObjective::new(
            scratch.join(format!("conformer_{index:03}")),
            &outcome.atoms,
            binary,
            GFN2_SINGLE_THREAD,
            charge,
            multiplicity,
        );
        let x_bohr = conformer
            .positions_angstrom
            .iter()
            .map(|a| a / BOHR_TO_ANGSTROM)
            .collect();
        let result = minimize_cartesian(x_bohr, &mut objective, refine_options());
        calls += objective.calls;
        if objective.fell_back {
            unranked.push(exclude(Exclusion::ForceFieldRetry));
            continue;
        }
        let result = result.map_err(|e| anyhow!("Conformer {}: {e}", index + 1))?;
        if !result.converged {
            unranked.push(exclude(Exclusion::Unconverged));
            continue;
        }
        if !result.energy.is_finite() || result.x.iter().any(|v| !v.is_finite()) {
            anyhow::bail!("Conformer {} returned a non-finite GFN2 result.", index + 1);
        }
        ranked.push((index, result.energy, result.x));
    }

    ranked.sort_by(|a, b| a.1.total_cmp(&b.1));
    let Some(&(_, lowest, _)) = ranked.first() else {
        anyhow::bail!(
            "No conformers converged with GFN2-xTB. The original search ranking is unchanged."
        );
    };
    let reordered = ranked
        .iter()
        .enumerate()
        .filter(|(i, item)| *i != item.0)
        .count();
    let relative: Vec<_> = ranked
        .iter()
        .map(|(_, energy, _)| (energy - lowest) * HARTREE_TO_KCAL)
        .collect();
    if relative.iter().any(|e| !e.is_finite()) {
        anyhow::bail!("The GFN2 relative energies are outside the supported range.");
    }
    let populations = super::populations(&relative);
    outcome.conformers = ranked
        .into_iter()
        .enumerate()
        .map(|(i, (_, energy, x))| Conformer {
            positions_angstrom: x.into_iter().map(|b| b * BOHR_TO_ANGSTROM).collect(),
            relative_energy_kcal: relative[i],
            population_fraction: populations[i],
            energy_hartree: Some(energy),
        })
        .collect();
    outcome.unranked = unranked;
    outcome.refined_with_xtb = true;

    Ok(Refinement {
        refined: outcome.conformers.len(),
        xtb_calls: calls,
        reordered,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Runs the whole refinement against the real xTB the user has configured. Ignored, since it
    /// needs an external program and takes seconds:
    ///
    /// ```text
    /// cargo test --release --bins refinement_against_real_xtb -- --ignored --nocapture
    /// ```
    #[test]
    #[ignore = "needs the configured xTB executable"]
    fn refinement_against_real_xtb() {
        use crate::conformer::{search, ConformerSettings, Thoroughness};
        use crate::molecule::Molecule;
        use crate::qchem_interfaces::program::QcProgram;

        let configured = std::env::var("BEAVYR_TEST_XTB")
            .unwrap_or_else(|_| crate::qchem_interfaces::config::load_path(QcProgram::Xtb));
        let Ok(binary) =
            crate::qchem_interfaces::xtb_optimize::resolve_program_executable(QcProgram::Xtb, &configured)
        else {
            println!("  no xTB configured; nothing to test against");
            return;
        };
        println!("  xTB: {}", binary.display());

        // n-Butane: two conformers, anti and gauche, about 0.9 kcal/mol apart experimentally.
        let mut mol = Molecule::from_xyz(
            "14\n\n\
             C -1.9200  0.2600  0.0000\n\
             C -0.6400 -0.5700  0.0000\n\
             C  0.6400  0.2600  0.0000\n\
             C  1.9200 -0.5700  0.0000\n\
             H -2.8200 -0.3600  0.0000\n\
             H -1.9600  0.9000  0.8900\n\
             H -1.9600  0.9000 -0.8900\n\
             H -0.6200 -1.2200  0.8900\n\
             H -0.6200 -1.2200 -0.8900\n\
             H  0.6200  0.9100  0.8900\n\
             H  0.6200  0.9100 -0.8900\n\
             H  2.8200  0.0500  0.0000\n\
             H  1.9600 -1.2100  0.8900\n\
             H  1.9600 -1.2100 -0.8900\n",
        );
        mol.recompute_bonds(1.2, 2.5);

        let mut outcome = search(
            &mol,
            ConformerSettings {
                thoroughness: Thoroughness::Quick,
                ncore: 2,
                ..ConformerSettings::default()
            },
        )
        .expect("butane is searchable");
        println!("  DREIDING:");
        for (index, c) in outcome.conformers.iter().enumerate() {
            println!("    {}: {:>6.2} kcal/mol", index + 1, c.relative_energy_kcal);
        }

        let scratch = std::env::temp_dir().join(format!("beavyr_refine_{}", std::process::id()));
        let report = refine_with_xtb(&mut outcome, &binary, &scratch, 0, 1, DEFAULT_REFINE_TOP)
            .expect("the refinement runs");
        let _ = std::fs::remove_dir_all(&scratch);

        println!(
            "  GFN2 ({} conformers, {} xTB calls, {} moved):",
            report.refined, report.xtb_calls, report.reordered
        );
        for (index, c) in outcome.conformers.iter().enumerate() {
            println!("    {}: {:>6.2} kcal/mol", index + 1, c.relative_energy_kcal);
        }

        assert!(outcome.refined_with_xtb);
        assert!(report.xtb_calls > 0, "no xTB call was made");
        // The lowest is still the reference, and populations still sum to one.
        assert_eq!(outcome.conformers[0].relative_energy_kcal, 0.0);
        let total: f64 = outcome.conformers.iter().map(|c| c.population_fraction).sum();
        assert!((total - 1.0).abs() < 1.0e-9, "populations sum to {total}");
        // And the list is ordered, or the table would read wrongly.
        for pair in outcome.conformers.windows(2) {
            assert!(pair[0].relative_energy_kcal <= pair[1].relative_energy_kcal + 1.0e-9);
        }
    }

    #[test]
    fn the_default_count_is_a_sensible_size() {
        // Enough to cover the thermally accessible set, small enough that the external cost stays
        // in minutes rather than hours. Only a default -- the panel can ask for any number.
        assert!(DEFAULT_REFINE_TOP >= 10 && DEFAULT_REFINE_TOP <= 50);
    }

    fn search_result(count: usize) -> ConformerOutcome {
        ConformerOutcome {
            conformers: (0..count)
                .map(|index| Conformer {
                    positions_angstrom: vec![index as f64, 0.0, 0.0],
                    relative_energy_kcal: index as f64 * 0.01,
                    population_fraction: 1.0 / count as f64,
                    energy_hartree: None,
                })
                .collect(),
            rotors: 0,
            rings: 0,
            generations: 0,
            structures_tried: 0,
            local_optimizations: 0,
            topology_changes: 0,
            termination: String::new(),
            elapsed: std::time::Duration::ZERO,
            workers: 1,
            local_optimizer: crate::optimizer::conformer_search::LocalOptimizer::Cartesian,
            constrained: 0,
            best_found_in_generation: 0,
            atoms: vec!["He".into()],
            radical_warning: None,
            refined_with_xtb: false,
            unranked: Vec::new(),
        }
    }

    #[test]
    fn concurrent_searches_have_independent_gradient_files_and_clean_up_on_drop() {
        use crate::conformer::ExternalScratch;
        let first = ExternalScratch::new().unwrap();
        let other = ExternalScratch::new().unwrap();
        let first_gradient = first.0.join("gradient");
        let other_gradient = other.0.join("gradient");
        std::fs::write(&first_gradient, "first").unwrap();
        assert!(!other_gradient.exists());
        std::fs::write(&other_gradient, "other").unwrap();
        drop(first);
        assert!(!first_gradient.exists());
        assert_eq!(std::fs::read_to_string(other_gradient).unwrap(), "other");
    }

    #[cfg(unix)]
    fn mock_xtb() -> (PathBuf, PathBuf) {
        use std::os::unix::fs::PermissionsExt;
        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(&std::env::temp_dir())
            .unwrap();
        let binary = dir.join("xtb");
        // The retry and the unconverged geometry have artificially low energies.
        // Either would dominate the populations if accidentally included.
        std::fs::write(
            &binary,
            r#"#!/bin/sh
echo "$*" >> calls
g=0
run="$PWD"
if test -f ../only_retry; then run=./retry; fi
case "$run" in
    */conformer_000) e=-1.000 ;;
    */conformer_001|*/retry)
        case "$*" in
            *--gfnff*) e=-100.0 ;;
            *) exit 1 ;;
        esac ;;
    */conformer_002) e=-1.001 ;;
    */conformer_003) e=-200.0; g=1 ;;
    *) exit 2 ;;
esac
printf '$grad\ncycle 1\n0 0 0 He\n%s 0 0\n$end\n' "$g" > gradient
echo "TOTAL ENERGY $e"
"#,
        )
        .unwrap();
        std::fs::set_permissions(&binary, std::fs::Permissions::from_mode(0o700)).unwrap();
        (dir, binary)
    }

    #[cfg(unix)]
    #[test]
    fn only_converged_gfn2_minima_get_ranks_relative_energies_and_populations() {
        let (scratch, binary) = mock_xtb();
        let mut outcome = search_result(5);
        let before = outcome.clone();
        let report = refine_with_xtb(&mut outcome, &binary, &scratch, -1, 2, 4).unwrap();
        assert_eq!(report.refined, 2);
        assert!(outcome.refined_with_xtb);
        assert_eq!(outcome.conformers.len(), 2);
        let ranked = &outcome.conformers;
        assert_eq!(ranked[0].energy_hartree, Some(-1.001));
        assert_eq!(ranked[1].energy_hartree, Some(-1.0));
        assert_eq!(ranked[0].relative_energy_kcal, 0.0);
        let delta = 0.001 * HARTREE_TO_KCAL;
        assert!((ranked[1].relative_energy_kcal - delta).abs() < 1e-10);
        let expected = super::super::populations(&[0.0, delta]);
        for (c, fraction) in ranked.iter().zip(expected) {
            assert!((c.population_fraction - fraction).abs() < 1e-10);
        }
        let excluded = &outcome.unranked;
        assert_eq!(excluded.len(), 3);
        assert_eq!(excluded[0].reason, Exclusion::ForceFieldRetry);
        assert_eq!(excluded[1].reason, Exclusion::Unconverged);
        assert_eq!(excluded[2].reason, Exclusion::OutsideLimit);
        for c in excluded {
            assert_eq!(
                c.positions_angstrom,
                before.conformers[c.original_rank - 1].positions_angstrom
            );
        }
        assert!(!scratch.join("conformer_004").exists());
        let commands = std::fs::read_to_string(scratch.join("conformer_000/calls")).unwrap();
        assert!(commands
            .lines()
            .all(|l| l.contains("-c -1 -u 1") && l.contains("--gfn 2")));
        std::fs::remove_dir_all(scratch).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn one_refined_structure_receives_all_the_population_without_tail_offsets() {
        let (scratch, binary) = mock_xtb();
        let mut outcome = search_result(3);
        rerank(&mut outcome, &binary, 0, 1, 1).unwrap();
        assert_eq!(outcome.conformers.len(), 1);
        assert_eq!(outcome.conformers[0].relative_energy_kcal, 0.0);
        assert_eq!(outcome.conformers[0].population_fraction, 1.0);
        assert_eq!(outcome.unranked.len(), 2);
        assert!(outcome
            .unranked
            .iter()
            .all(|c| c.reason == Exclusion::OutsideLimit));
        std::fs::remove_dir_all(scratch).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn fallback_never_enters_an_xtb_search_or_overwrites_a_valid_ranking() {
        let (scratch, binary) = mock_xtb();
        let atoms = ["He".to_owned()];
        let mut objective = XtbObjective::new(
            scratch.join("retry"),
            &atoms,
            &binary,
            GFN2_SINGLE_THREAD,
            0,
            1,
        );
        let mut gradient = [9.0; 3];
        assert!(objective.energy(&[0.0; 3]).is_err());
        assert!(objective.gradient(&[0.0; 3], &mut gradient).is_err());
        assert_eq!(gradient, [9.0; 3]);
        assert!(objective.fell_back);

        let mut outcome = search_result(3);
        // Force every attempted structure onto the retry path.
        std::fs::write(scratch.join("only_retry"), "").unwrap();
        let error = refine_with_xtb(&mut outcome, &binary, &scratch, 0, 1, 2).unwrap_err();
        assert!(error.to_string().contains("No conformers converged"));
        assert!(!outcome.refined_with_xtb);
        assert_eq!(outcome.conformers.len(), 3);
        assert!(outcome.unranked.is_empty());
        assert_eq!(outcome.conformers[1].relative_energy_kcal, 0.01);
        assert_eq!(outcome.conformers[1].population_fraction, 1.0 / 3.0);
        std::fs::remove_dir_all(scratch).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn behemoth_objective_preserves_f64_input_coordinates() {
        use std::os::unix::fs::PermissionsExt;

        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
            &std::env::temp_dir(),
        )
        .unwrap();
        let binary = dir.join("behemoth");
        std::fs::write(
            &binary,
            "#!/bin/sh\ncp geometry.xyz captured.xyz\nprintf 'Analytical TASI nuclear gradient\\nUnits: Hartree/bohr\\nEnergy: -1.0 Hartree\\n1 0 0 0\\n'\n",
        )
        .unwrap();
        std::fs::set_permissions(&binary, std::fs::Permissions::from_mode(0o700)).unwrap();

        let atoms = vec!["He".to_string()];
        let method = crate::qchem_interfaces::method::MethodConfig::default();
        let mut objective = BehemothObjective::new(
            dir.clone(),
            &atoms,
            &binary,
            method,
            0,
            1,
        );
        let coordinates_bohr = [
            1.234_567_123_456_7 / BOHR_TO_ANGSTROM,
            -0.000_000_123_456_789_1 / BOHR_TO_ANGSTROM,
            2.345_678_901_234_5 / BOHR_TO_ANGSTROM,
        ];
        let expected: Vec<f64> = coordinates_bohr
            .iter()
            .map(|value| value * BOHR_TO_ANGSTROM)
            .collect();
        assert!((expected[0] - expected[0] as f32 as f64).abs() > 1.0e-8);
        assert_eq!(objective.energy(&coordinates_bohr).unwrap(), -1.0);

        let captured = std::fs::read_to_string(dir.join("captured.xyz")).unwrap();
        let (count, _, parsed) = crate::molecule::parse_xyz_angstrom(&captured);
        assert_eq!(count, 1);
        for (actual, expected) in parsed[0].iter().zip(expected) {
            assert!((actual - expected).abs() < 6.0e-13);
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn xtb_objective_rejects_invalid_input_before_external_work() {
        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
            &std::env::temp_dir(),
        )
        .unwrap();
        let dummy = vec!["He".to_string(), "X".to_string()];
        let mut objective = XtbObjective::new(
            dir.clone(),
            &dummy,
            &dir.join("missing-xtb"),
            "--gfn 2 -P 1",
            0,
            1,
        );
        let error = objective.energy(&[0.0; 6]).unwrap_err().to_string();
        assert!(error.contains("Dummy"), "{error}");
        assert_eq!(objective.calls, 0);
        assert!(!dir.join("xtb_geom_file_for_abinitioMD.xyz").exists());

        let real = vec!["He".to_string()];
        let mut objective = XtbObjective::new(
            dir.clone(),
            &real,
            &dir.join("missing-xtb"),
            "--gfn 2 -P 1",
            0,
            1,
        );
        assert!(objective.energy(&[0.0; 2]).is_err());
        assert!(objective.energy(&[f64::NAN, 0.0, 0.0]).is_err());
        assert_eq!(objective.calls, 0);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn behemoth_objective_rejects_dummy_atoms_before_launch() {
        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
            &std::env::temp_dir(),
        )
        .unwrap();
        let atoms = vec!["He".to_string(), "X".to_string()];
        let mut objective = BehemothObjective::new(
            dir.clone(),
            &atoms,
            &dir.join("missing-behemoth"),
            crate::qchem_interfaces::method::MethodConfig::default(),
            0,
            1,
        );

        let error = objective.energy(&[0.0; 6]).unwrap_err().to_string();
        assert!(error.contains("Dummy"), "{error}");
        assert_eq!(objective.calls, 0, "an invalid input is not external work");
        assert!(!dir.join("geometry.xyz").exists());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn gradient_buffers_and_all_selected_geometries_are_preflighted() {
        let dir = crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir(
            &std::env::temp_dir(),
        )
        .unwrap();
        let atoms = vec!["He".to_string()];
        let mut xtb = XtbObjective::new(
            dir.join("xtb"),
            &atoms,
            &dir.join("missing-xtb"),
            GFN2_SINGLE_THREAD,
            0,
            1,
        );
        let mut sentinel = [7.0; 3];
        assert!(xtb.energy_gradient(&[0.0; 3], &mut sentinel[..2]).is_err());
        assert_eq!(xtb.calls, 0);
        assert_eq!(sentinel, [7.0; 3]);

        let mut behemoth = BehemothObjective::new(
            dir.join("behemoth"),
            &atoms,
            &dir.join("missing-behemoth"),
            crate::qchem_interfaces::method::MethodConfig::default(),
            0,
            1,
        );
        assert!(behemoth
            .energy_gradient(&[0.0; 3], &mut sentinel[..2])
            .is_err());
        assert_eq!(behemoth.calls, 0);
        assert_eq!(sentinel, [7.0; 3]);

        let mut outcome = search_result(2);
        outcome.conformers[1].positions_angstrom[0] = f64::NAN;
        let scratch = dir.join("preflight");
        let error = refine_with_xtb(
            &mut outcome,
            &dir.join("missing-xtb"),
            &scratch,
            0,
            1,
            2,
        )
        .unwrap_err();
        assert!(error.to_string().contains("Conformer 2"), "{error}");
        assert!(!scratch.join("conformer_000").exists());
        assert!(!scratch.join("conformer_001").exists());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn refining_nothing_is_not_an_error() {
        let mut outcome = search_result(0);
        let report = refine_with_xtb(
            &mut outcome,
            Path::new("/nonexistent/xtb"),
            Path::new("/tmp"),
            0,
            1,
            DEFAULT_REFINE_TOP,
        )
        .expect("an empty set is a no-op");
        assert_eq!(report.refined, 0);
        assert!(!outcome.refined_with_xtb);
    }
}
