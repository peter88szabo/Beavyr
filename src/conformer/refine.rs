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

use anyhow::{anyhow, Result};

use crate::optimizer::minimum_cartesian::{
    minimize_cartesian, CartesianMinimumMethod, CartesianMinimumOptions,
};
use crate::optimizer::traits::Objective;
use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;
use crate::qchem_interfaces::xtbrun::{call_xtb_in, QcInput};

use super::{Conformer, ConformerOutcome};

/// How many conformers to re-optimise unless the user says otherwise.
///
/// A default rather than a limit. Twenty-four covers the thermally accessible set for most
/// molecules -- at room temperature the twenty-fifth conformer of anything is usually far enough
/// up that its exact place in the list does not matter -- and it keeps the external cost in
/// minutes. Where that judgement is wrong, the field in the panel overrides it, up to every
/// conformer found.
pub const DEFAULT_REFINE_TOP: usize = 24;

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
    /// Set the moment any call in this objective's life fell back to the force
    /// field, so the caller can say the number it got is not what it asked for.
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

        self.calls += 1;
        std::fs::create_dir_all(&self.workdir)
            .map_err(|e| anyhow!("could not create {}: {e}", self.workdir.display()))?;

        // Behemoth reads Å from an xyz file; the optimiser works in bohr.
        let angstrom: Vec<bevy::prelude::Vec3> = x
            .chunks_exact(3)
            .map(|c| {
                bevy::prelude::Vec3::new(
                    (c[0] * BOHR_TO_ANGSTROM) as f32,
                    (c[1] * BOHR_TO_ANGSTROM) as f32,
                    (c[2] * BOHR_TO_ANGSTROM) as f32,
                )
            })
            .collect();
        let name = "geometry.xyz";
        std::fs::write(
            self.workdir.join(name),
            crate::qchem_interfaces::xtb_optimize::write_xyz_string(self.atoms, &angstrom),
        )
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
        let (_, gradient) = self.evaluate(x)?;
        if gradient.len() != grad.len() {
            return Err(anyhow!(
                "Behemoth returned {} gradient components for {} coordinates",
                gradient.len(),
                grad.len()
            ));
        }
        grad.copy_from_slice(&gradient);
        Ok(())
    }

    fn energy_gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<f64> {
        let (energy, gradient) = self.evaluate(x)?;
        if gradient.len() != grad.len() {
            return Err(anyhow!(
                "Behemoth returned {} gradient components for {} coordinates",
                gradient.len(),
                grad.len()
            ));
        }
        grad.copy_from_slice(&gradient);
        Ok(energy)
    }
}

impl Objective for XtbObjective<'_> {
    fn energy(&mut self, x: &[f64]) -> Result<f64> {
        self.calls += 1;
        // `--dipole` is the cheapest single-point argument that still prints the total energy.
        let call = call_xtb_in(&self.workdir, x, self.atoms, &self.input, "--dipole")
            .map_err(|e| anyhow!("{e}"))?;
        self.fell_back |= call.fell_back;
        Ok(call.energy)
    }

    fn gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<()> {
        self.calls += 1;
        let call = call_xtb_in(&self.workdir, x, self.atoms, &self.input, "--grad")
            .map_err(|e| anyhow!("{e}"))?;
        self.fell_back |= call.fell_back;
        let gradient = call.gradient;
        if gradient.len() != grad.len() {
            return Err(anyhow!(
                "xTB returned {} gradient components for {} coordinates",
                gradient.len(),
                grad.len()
            ));
        }
        grad.copy_from_slice(&gradient);
        Ok(())
    }

    fn energy_gradient(&mut self, x: &[f64], grad: &mut [f64]) -> Result<f64> {
        self.calls += 1;
        // One call for both, which halves the number of process launches.
        let call = call_xtb_in(&self.workdir, x, self.atoms, &self.input, "--grad")
            .map_err(|e| anyhow!("{e}"))?;
        self.fell_back |= call.fell_back;
        let (energy, gradient) = (call.energy, call.gradient);
        if gradient.len() != grad.len() {
            return Err(anyhow!(
                "xTB returned {} gradient components for {} coordinates",
                gradient.len(),
                grad.len()
            ));
        }
        grad.copy_from_slice(&gradient);
        Ok(energy)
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

/// What a refinement did.
#[derive(Debug, Clone)]
pub struct Refinement {
    /// How many conformers were re-optimised.
    pub refined: usize,
    /// How many xTB calls that took.
    pub xtb_calls: usize,
    /// How many conformers changed places in the ranking.
    pub reordered: usize,
    /// Which conformers, by their position in the list, got an energy from the
    /// force-field retry rather than from the method that was asked for.
    ///
    /// Not an error: the retry is how a structure whose self-consistent field
    /// will not converge still produces a number. But it is a different energy
    /// surface, so these are not comparable with the rest and their place in
    /// the ranking means nothing. Reported so the user can see which, rather
    /// than being left to wonder why one conformer sits oddly.
    pub fell_back: Vec<usize>,
}

/// Re-optimises the leading conformers with GFN2-xTB and re-ranks the set.
///
/// `binary` is the xTB executable. `take` is how many conformers to refine, counted from the
/// lowest; anything past it is left where it is, after the refined ones, and keeps its DREIDING
/// energy -- which is why the outcome records that the energies are mixed rather than pretending
/// otherwise. Passing more than there are conformers refines all of them.
pub fn refine_with_xtb(
    outcome: &mut ConformerOutcome,
    binary: &Path,
    scratch: &Path,
    charge: i32,
    multiplicity: i32,
    take: usize,
) -> Result<Refinement> {
    if outcome.conformers.is_empty() {
        return Ok(Refinement {
            refined: 0,
            xtb_calls: 0,
            reordered: 0,
            fell_back: Vec::new(),
        });
    }

    let input = QcInput {
        path: binary.to_path_buf(),
        functional: String::new(),
        charge,
        multiplicity,
        // GFN2-xTB, one thread each.
        //
        // GFN2 rather than GFN-FF: it is a semiempirical tight-binding method with an SCF, not a
        // force field, so it describes polarisation and dispersion properly -- which is the whole
        // reason to re-rank at all. It costs more per structure than GFN-FF, but the count is
        // dozens of conformers rather than the tens of thousands the search itself needs, so the
        // cost lands in minutes either way.
        //
        // The thread limit is so that running several conformers at once does not oversubscribe
        // the machine.
        additional: "--gfn 2 -P 1".to_string(),
        wfu: false,
    };

    let take = outcome.conformers.len().min(take.max(1));
    let before: Vec<Vec<f64>> = outcome.conformers[..take]
        .iter()
        .map(|c| c.positions_angstrom.clone())
        .collect();

    let mut energies = Vec::with_capacity(take);
    let mut calls = 0usize;
    // Which conformers got a force-field number instead of the method asked
    // for, recorded per conformer rather than as a single flag: knowing that
    // "one of these is not comparable" without knowing which would be worse
    // than useless.
    let mut fell_back: Vec<usize> = Vec::new();
    for (index, positions) in before.iter().enumerate() {
        let mut objective = XtbObjective {
            workdir: scratch.join(format!("conformer_{index:03}")),
            atoms: &outcome.atoms,
            input: input.clone(),
            calls: 0,
            fell_back: false,
        };
        let x_bohr: Vec<f64> = positions
            .iter()
            .map(|a| a / crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM)
            .collect();
        let result = minimize_cartesian(x_bohr, &mut objective, refine_options())?;
        calls += objective.calls;
        if objective.fell_back {
            fell_back.push(index);
        }
        energies.push((index, result.energy, result.x));
    }

    // Re-rank on the GFN2 energies, lowest first.
    let mut order: Vec<usize> = (0..take).collect();
    order.sort_by(|a, b| energies[*a].1.total_cmp(&energies[*b].1));
    let reordered = order.iter().enumerate().filter(|(at, was)| *at != **was).count();

    let lowest = energies
        .iter()
        .map(|(_, energy, _)| *energy)
        .fold(f64::INFINITY, f64::min);
    let refined: Vec<Conformer> = order
        .iter()
        .map(|&slot| {
            let (_, energy, ref x) = energies[slot];
            Conformer {
                positions_angstrom: x
                    .iter()
                    .map(|b| b * crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM)
                    .collect(),
                relative_energy_kcal: (energy - lowest)
                    * crate::forcefield::dreiding::objective::HARTREE_TO_KCAL,
                // Filled in below, once the whole set is known.
                population_fraction: 0.0,
                energy_hartree: Some(energy),
            }
        })
        .collect();

    // Everything past the cap keeps its place and its DREIDING energy, shifted so it still sits
    // above the refined set rather than appearing to compete with it.
    let tail_offset = refined
        .last()
        .map(|c| c.relative_energy_kcal)
        .unwrap_or(0.0);
    let tail: Vec<Conformer> = outcome.conformers[take..]
        .iter()
        .map(|c| Conformer {
            positions_angstrom: c.positions_angstrom.clone(),
            relative_energy_kcal: c.relative_energy_kcal + tail_offset,
            population_fraction: 0.0,
            // Still the search's energy, not GFN2: not comparable with the refined set.
            energy_hartree: None,
        })
        .collect();

    outcome.conformers = refined.into_iter().chain(tail).collect();
    let relative: Vec<f64> = outcome
        .conformers
        .iter()
        .map(|c| c.relative_energy_kcal)
        .collect();
    for (conformer, fraction) in outcome
        .conformers
        .iter_mut()
        .zip(super::populations(&relative))
    {
        conformer.population_fraction = fraction;
    }
    outcome.refined_with_xtb = true;

    // Recorded against the new order, since that is the list the user reads.
    let fell_back = order
        .iter()
        .enumerate()
        .filter(|(_, was)| fell_back.contains(was))
        .map(|(at, _)| at)
        .collect();

    Ok(Refinement {
        refined: take,
        xtb_calls: calls,
        reordered,
        fell_back,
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

        let configured = crate::qchem_interfaces::config::load_path(QcProgram::Xtb);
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

    /// An empty set must be a no-op rather than an error: a search that found nothing is not a
    /// refinement failure.
    #[test]
    fn refining_nothing_is_not_an_error() {
        let mut outcome = ConformerOutcome {
            conformers: Vec::new(),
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
            atoms: Vec::new(),
            radical_warning: None,
            refined_with_xtb: false,
        };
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
