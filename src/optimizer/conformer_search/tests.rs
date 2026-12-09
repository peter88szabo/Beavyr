use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::time::Duration;

use anyhow::Result;

use crate::optimizer::internal_coords::ConnectivityModel;
use crate::optimizer::Objective;

use super::geometry::{coordinates_from_genome, dihedral_angle, wrap_angle};
use super::rmsd::test_aligned_rmsd;
use super::topology::{PreparedTorsion, TorsionKind};
use super::{genetic_conformer_search, genetic_conformer_search_parallel, ConformerSearchOptions};

fn chain_geometry() -> Vec<f64> {
    vec![
        0.0, 0.0, 0.0, // C1
        2.5, 0.0, 0.0, // C2
        3.5, 2.0, 0.0, // C3
        4.5, 2.0, 2.0, // C4
    ]
}

fn chain_connectivity() -> ConnectivityModel {
    ConnectivityModel {
        rcov_disp: vec![1.3; 4],
        kcn: 7.5,
        facmin: 0.45,
    }
}

#[test]
fn torsion_builder_sets_the_requested_angle() {
    let template = chain_geometry();
    let torsion = PreparedTorsion {
        atoms: [0, 1, 2, 3],
        central_bond: [1, 2],
        moving_atoms: vec![2, 3],
        kind: TorsionKind::Rotatable,
        ring: None,
        user_selected: true,
    };
    let target = -1.2;
    let coordinates = coordinates_from_genome(&template, &[torsion.clone()], &[target]).unwrap();
    assert!(wrap_angle(dihedral_angle(&coordinates, torsion.atoms) - target).abs() < 1.0e-8);
}

#[test]
fn fixed_axis_lengths_and_adjacent_angles_allow_torsional_sampling() {
    use crate::conformer::constraints::{measure_angle, measure_bond};
    use crate::optimizer::constrained::ConstraintTarget;

    let coordinates = chain_geometry();
    let bond01 = measure_bond(&coordinates, 0, 1);
    let bond12 = measure_bond(&coordinates, 1, 2);
    let angle012 = measure_angle(&coordinates, 0, 1, 2);
    let angle123 = measure_angle(&coordinates, 1, 2, 3);
    let constraints = [
        ConstraintTarget::bond_bohr([0, 1], bond01),
        ConstraintTarget::bond_bohr([1, 2], bond12),
        ConstraintTarget::angle_radian([0, 1, 2], angle012),
        ConstraintTarget::angle_radian([1, 2, 3], angle123),
    ];
    let (_, torsions) = super::discover_torsions(
        &coordinates,
        &vec!["C".into(); 4],
        &chain_connectivity(),
        &[],
        &[],
        true,
        &constraints,
    )
    .expect("fixed lengths and angles leave the central torsion free");
    assert_eq!(torsions.len(), 1);
    let initial = dihedral_angle(&coordinates, torsions[0].atoms);
    for target in [initial - 1.0, initial + 1.0] {
        let sampled = coordinates_from_genome(&coordinates, &torsions, &[target]).unwrap();
        assert!(wrap_angle(dihedral_angle(&sampled, torsions[0].atoms) - target).abs() < 1e-8);
        assert!((measure_bond(&sampled, 0, 1) - bond01).abs() < 1e-10);
        assert!((measure_bond(&sampled, 1, 2) - bond12).abs() < 1e-10);
        assert!((measure_angle(&sampled, 0, 1, 2) - angle012).abs() < 1e-10);
        assert!((measure_angle(&sampled, 1, 2, 3) - angle123).abs() < 1e-10);
    }
}

#[test]
fn fixed_cross_branch_coordinates_block_automatic_and_explicit_rotations() {
    use crate::optimizer::constrained::ConstraintTarget;

    let coordinates = chain_geometry();
    let elements = vec!["C".into(); 4];
    for constraint in [
        ConstraintTarget::bond_bohr([0, 3], 5.0),
        ConstraintTarget::angle_radian([0, 1, 3], 1.5),
        ConstraintTarget::dihedral_radian([0, 1, 2, 3], 1.0),
        ConstraintTarget::dihedral_radian([3, 2, 1, 0], -1.0),
    ] {
        for (rotatable, cis_trans) in [
            (vec![], vec![]),
            (vec![[0, 1, 2, 3]], vec![]),
            (vec![], vec![[0, 1, 2, 3]]),
        ] {
            assert!(
                super::discover_torsions(
                    &coordinates,
                    &elements,
                    &chain_connectivity(),
                    &rotatable,
                    &cis_trans,
                    true,
                    &[constraint.clone()],
                )
                .is_err(),
                "a rotation must not change {constraint:?}"
            );
        }
    }
}

#[test]
fn heavy_atom_rmsd_removes_translation_and_rotation() {
    let reference = vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0, 0.0];
    let transformed = vec![3.0, -2.0, 1.0, 3.0, -1.0, 1.0, 1.0, -2.0, 1.0];
    assert!(test_aligned_rmsd(&reference, &transformed, &[0, 1, 2]) < 1.0e-10);
}

struct FlatObjective;

impl Objective for FlatObjective {
    fn energy(&mut self, _coordinates: &[f64]) -> Result<f64> {
        Ok(-1.0)
    }

    fn gradient(&mut self, _coordinates: &[f64], gradient: &mut [f64]) -> Result<()> {
        gradient.fill(0.0);
        Ok(())
    }

    fn energy_gradient(&mut self, _coordinates: &[f64], gradient: &mut [f64]) -> Result<f64> {
        gradient.fill(0.0);
        Ok(-1.0)
    }
}

#[test]
fn genetic_search_builds_a_reproducible_population() {
    let mut options = ConformerSearchOptions::default();
    options.population_size = 2;
    options.max_generations = 1;
    options.stagnation_generations = 2;
    options.rotatable_dihedrals = vec![[0, 1, 2, 3]];
    options.minimum_nonbonded_distance_angstrom = 0.0;
    options.maximum_bonded_distance_angstrom = 10.0;
    options.rmsd_cutoff_angstrom = 0.001;
    options.torsion_mutation_probability = 1.0;
    options.random_seed = Some(7);
    options.verbosity = 0;
    let elements = vec!["C".to_string(); 4];
    let result = genetic_conformer_search(
        chain_geometry(),
        &elements,
        chain_connectivity(),
        &mut FlatObjective,
        options,
    )
    .unwrap();
    assert_eq!(result.final_population.len(), 2);
    assert!(result.conformers.len() >= 2);
    assert!(result
        .conformers
        .iter()
        .all(|conformer| conformer.energy_hartree == -1.0));
}

struct CountingObjective {
    active: Arc<AtomicUsize>,
    maximum: Arc<AtomicUsize>,
}

impl CountingObjective {
    fn evaluate(&self, gradient: Option<&mut [f64]>) -> f64 {
        let active = self.active.fetch_add(1, Ordering::SeqCst) + 1;
        self.maximum.fetch_max(active, Ordering::SeqCst);
        // Keep the deliberately trivial evaluation alive long enough for the
        // test to observe overlapping initial-population jobs.
        std::thread::sleep(Duration::from_millis(20));
        if let Some(gradient) = gradient {
            gradient.fill(0.0);
        }
        self.active.fetch_sub(1, Ordering::SeqCst);
        -1.0
    }
}

impl Objective for CountingObjective {
    fn energy(&mut self, _coordinates: &[f64]) -> Result<f64> {
        Ok(self.evaluate(None))
    }

    fn gradient(&mut self, _coordinates: &[f64], gradient: &mut [f64]) -> Result<()> {
        self.evaluate(Some(gradient));
        Ok(())
    }

    fn energy_gradient(&mut self, _coordinates: &[f64], gradient: &mut [f64]) -> Result<f64> {
        Ok(self.evaluate(Some(gradient)))
    }
}

#[test]
fn parallel_search_overlaps_initial_local_optimizations() {
    let mut options = ConformerSearchOptions::default();
    options.parallel_workers = Some(4);
    options.population_size = 4;
    options.max_generations = 1;
    options.stagnation_generations = 2;
    options.rotatable_dihedrals = vec![[0, 1, 2, 3]];
    options.minimum_nonbonded_distance_angstrom = 0.0;
    options.maximum_bonded_distance_angstrom = 10.0;
    options.rmsd_cutoff_angstrom = 0.001;
    options.torsion_mutation_probability = 1.0;
    options.random_seed = Some(17);
    options.verbosity = 0;

    let active = Arc::new(AtomicUsize::new(0));
    let maximum = Arc::new(AtomicUsize::new(0));
    let factory_active = Arc::clone(&active);
    let factory_maximum = Arc::clone(&maximum);
    let result = genetic_conformer_search_parallel(
        chain_geometry(),
        &vec!["C".to_string(); 4],
        chain_connectivity(),
        || {
            Ok(CountingObjective {
                active: Arc::clone(&factory_active),
                maximum: Arc::clone(&factory_maximum),
            })
        },
        options,
    )
    .unwrap();

    assert_eq!(result.final_population.len(), 4);
    let expected = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .min(4);
    assert_eq!(maximum.load(Ordering::SeqCst), expected);
}

/// A structure that reacted during its optimisation is not a conformer of the template.
#[test]
fn a_change_of_bonding_is_caught_and_a_held_pair_is_not_compared() {
    use super::topology::TopologyGuard;
    use crate::optimizer::constrained::ConstraintTarget;

    let template = chain_geometry();
    let connectivity = chain_connectivity();
    let guard = TopologyGuard::new(&template, &connectivity, &[], true).unwrap();
    assert!(guard.keeps(&template), "the template itself must pass");

    // C4 swung round onto C1: a C1-C4 bond forms and C3-C4 breaks -- a ring closure.
    let mut closed = template.clone();
    closed[9..12].copy_from_slice(&[0.5, 2.0, 0.0]);
    assert!(!guard.keeps(&closed), "a ring closure must be rejected");

    let off = TopologyGuard::new(&template, &connectivity, &[], false).unwrap();
    assert!(off.keeps(&closed), "with the check off everything is kept");

    // C3-C4 pulled apart, but that pair is held by a constraint, as a forming bond in a
    // transition-state search is: it is not compared, so the structure is kept.
    let mut stretched = template.clone();
    stretched[9..12].copy_from_slice(&[4.5, 2.0, 3.5]);
    assert!(!guard.keeps(&stretched), "unheld, the broken bond is a change");
    let held = [ConstraintTarget::bond_bohr([2, 3], 2.24)];
    let ts_guard = TopologyGuard::new(&template, &connectivity, &held, true).unwrap();
    assert!(ts_guard.keeps(&stretched), "a held pair must not be compared");
}
