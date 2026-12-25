//! `beavyr confsearch`: the Conformer Search panel, without the window.

use std::path::Path;

use crate::conformer::{search, ConformerOutcome, SearchEngine};
use crate::qchem_interfaces::program::QcProgram;

use super::args::Args;
use super::common::{self, SEARCH_FLAGS, SEARCH_HELP, SEARCH_VALUED};

pub fn help() -> String {
    format!(
        "\
beavyr confsearch -- heuristic conformer search from a starting structure

    beavyr confsearch --input start.xyz --level GFN2-xTB --xtb /path/to/xtb --mult 2 --max 50

Options:
{SEARCH_HELP}
    --rerank N            afterwards, re-optimise the N lowest with GFN2-xTB and re-rank them,
                            as the panel's \"re-rank with xTB\" button does (needs --xtb)

Output: a multi-frame XYZ, lowest first; each comment line carries the rank within the full
ranked ensemble, the absolute energy on the level that ranked it (Hartree, where it has one),
the relative energy and the 298 K population normalized over all ranked conformers found.
--max limits only the frames written; the omitted count and population are reported. --max 0
writes an empty file and reports the entire ranked population as omitted. This heuristic search
does not prove a global minimum or that every conformer was found."
    )
}

pub fn run(argv: &[String]) -> Result<(), String> {
    let mut valued = SEARCH_VALUED.to_vec();
    valued.push("rerank");
    let args = Args::parse(argv, &valued, SEARCH_FLAGS)?;
    if args.flag("help") {
        println!("{}", help());
        return Ok(());
    }

    let (input, mol) = common::read_input(&args)?;
    let settings = common::search_settings(&args, mol.atoms.len())?;
    let max = common::max_kept(&args)?;
    let rerank: usize = args.parsed("rerank", 0usize)?;
    let output = common::output_path(&args, &input, "confsearch");
    let level = settings.engine.label();
    let (charge, multiplicity) = (settings.charge, settings.multiplicity);

    // Resolve the re-rank program before the search, not after: finding out it is missing only
    // once a long search has finished would waste the search.
    let rerank_xtb = if rerank > 0 {
        Some(match settings.xtb_binary.clone() {
            Some(path) => path,
            None => common::resolve_program(QcProgram::Xtb, args.value("xtb"), "BEAVYR_XTB", "xtb")?,
        })
    } else {
        None
    };

    println!("beavyr confsearch");
    println!("  input         {} ({} atoms)", input.display(), mol.atoms.len());
    println!("  level         {level}");
    if let Some(xtb) = &settings.xtb_binary {
        println!("  xtb           {}", xtb.display());
    }
    println!("  charge/mult   {charge} / {multiplicity}");
    println!(
        "  search        {}, {} at once, window {} kcal/mol{}",
        settings.thoroughness.label(),
        settings.ncore,
        settings.energy_window_kcal,
        if settings.reproducible { ", fixed seed" } else { "" }
    );

    for &[a, b] in &settings.frozen_bonds {
        println!("  frozen        {}{}-{}{} (torsion not sampled)", mol.atoms[a], a + 1, mol.atoms[b], b + 1);
    }
    for note in common::unfrozen_double_bonds(&mol, &settings.frozen_bonds) {
        println!("  note          {note}");
    }

    let mut outcome = search(&mol, settings).map_err(|e| e.to_string())?;

    let mut level_label = level.to_string();
    if let Some(xtb) = rerank_xtb {
        let refinement =
            crate::conformer::refine::rerank(&mut outcome, &xtb, charge, multiplicity, rerank)
                .map_err(|e| format!("re-ranking with GFN2-xTB failed: {e}"))?;
        println!(
            "  re-ranked     {} conformers with GFN2-xTB ({} xTB calls, {} changed place)",
            refinement.refined, refinement.xtb_calls, refinement.reordered
        );
        if !outcome.unranked.is_empty() {
            use crate::conformer::refine::Exclusion;
            println!("  excluded      {} original geometries omitted from ranking, populations and output", outcome.unranked.len());
            for reason in [
                Exclusion::OutsideLimit,
                Exclusion::ForceFieldRetry,
                Exclusion::Unconverged,
            ] {
                let count = outcome
                    .unranked
                    .iter()
                    .filter(|c| c.reason == reason)
                    .count();
                if count > 0 {
                    println!("                {count} ({})", reason.label());
                }
            }
        }
        level_label = "GFN2-xTB".to_string();
    }

    report(&outcome, &level_label);
    let written = write_conformers(&output, &outcome, &input, &level_label, max)?;
    print_write_report(&written, &output);
    Ok(())
}

/// The search's statistics, then the ranked list.
fn report(outcome: &ConformerOutcome, level: &str) {
    println!(
        "  found         {} conformers ({} rotors, {} rings; {} generations, {} local optimisations, {:.1} s; {})",
        outcome.conformers.len(),
        outcome.rotors,
        outcome.rings,
        outcome.generations,
        outcome.local_optimizations,
        outcome.elapsed.as_secs_f64(),
        outcome.termination
    );
    common::report_rejected_products(outcome);
    if let Some(warning) = &outcome.radical_warning {
        println!("  warning       {warning}");
    }
    println!();
    println!("  rank   rel/kcal mol-1   E({level})/Eh        pop(298 K)");
    for (rank, c) in sorted(outcome).iter().enumerate() {
        println!(
            "  {:>4}   {:>14.3}   {:>18}   {:>9.4}",
            rank + 1,
            c.relative_energy_kcal,
            c.energy_hartree
                .map(|e| format!("{e:.10}"))
                .unwrap_or_else(|| "n/a".into()),
            c.population_fraction
        );
    }
    println!();
}

fn sorted(outcome: &ConformerOutcome) -> Vec<&crate::conformer::Conformer> {
    let mut list: Vec<_> = outcome.conformers.iter().collect();
    list.sort_by(|a, b| a.relative_energy_kcal.total_cmp(&b.relative_energy_kcal));
    list
}

/// The output limit's effect on the full ranked ensemble.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WriteReport {
    pub total: usize,
    pub written: usize,
    pub omitted: usize,
    pub omitted_population: f64,
    pub max: usize,
}

/// Prints the write count and the population omitted by the output limit.
pub fn print_write_report(report: &WriteReport, path: &Path) {
    println!("  wrote         {} conformers to {}", report.written, path.display());
    println!(
        "  omitted       {} of {} ranked conformers (population {:.8}, {:.4}%)",
        report.omitted,
        report.total,
        report.omitted_population,
        report.omitted_population * 100.0,
    );
    if report.max == 0 && report.total > 0 {
        println!(
            "  note          --max 0 requested an empty output; populations above still use the full ranked ensemble"
        );
    }
}

/// Writes up to `max` low-energy conformers without renormalizing their populations over the
/// retained subset. A zero limit successfully writes an empty file and reports the full ranked
/// population as omitted.
pub fn write_conformers(
    path: &Path,
    outcome: &ConformerOutcome,
    input: &Path,
    level: &str,
    max: usize,
) -> Result<WriteReport, String> {
    let stem = input
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    let list = sorted(outcome);
    let total = list.len();
    let kept = total.min(max);
    let omitted = total - kept;
    let omitted_population: f64 = if omitted == 0 {
        0.0
    } else {
        list[kept..]
            .iter()
            .map(|c| c.population_fraction)
            .sum()
    };
    let mut text = String::new();
    for (rank, c) in list[..kept].iter().enumerate() {
        let energy = c
            .energy_hartree
            .map(|e| format!("{e:.10}"))
            .unwrap_or_else(|| "n/a".into());
        let rel = c.relative_energy_kcal;
        let pop = c.population_fraction;
        let truncation = if omitted > 0 {
            format!(" omitted={omitted} omitted_pop={omitted_population:.8}")
        } else {
            String::new()
        };
        let comment = format!(
            "{stem} conformer {}/{} level={level} E={energy} Eh rel={rel:.3} kcal/mol pop={pop:.8}{truncation}{}",
            rank + 1,
            total,
            if outcome.constrained > 0 { " (constrained: TS-region conformer)" } else { "" }
        );
        text.push_str(&common::xyz_frame(&outcome.atoms, &c.positions_angstrom, &comment));
    }
    std::fs::write(path, text).map_err(|e| format!("could not write {}: {e}", path.display()))?;
    Ok(WriteReport {
        total,
        written: kept,
        omitted,
        omitted_population,
        max,
    })
}

/// Whether a level can describe a bond forming or breaking.
pub fn describes_bond_breaking(engine: SearchEngine) -> bool {
    matches!(engine, SearchEngine::Gfn1 | SearchEngine::Gfn2 | SearchEngine::Tasi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformer::Conformer;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_FILE: AtomicU64 = AtomicU64::new(0);

    struct TempFile(std::path::PathBuf);

    impl TempFile {
        fn new() -> Self {
            Self(std::env::temp_dir().join(format!(
                "beavyr-confsearch-write-{}-{}.xyz",
                std::process::id(),
                NEXT_FILE.fetch_add(1, Ordering::Relaxed),
            )))
        }
    }

    impl Drop for TempFile {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    fn outcome() -> ConformerOutcome {
        let relative = [0.0, 1.0, 2.0];
        let populations = crate::conformer::populations(&relative);
        ConformerOutcome {
            conformers: relative
                .iter()
                .zip(populations)
                .enumerate()
                .map(|(index, (&relative_energy_kcal, population_fraction))| Conformer {
                    positions_angstrom: vec![index as f64, 0.0, 0.0],
                    relative_energy_kcal,
                    population_fraction,
                    energy_hartree: None,
                })
                .collect(),
            rotors: 1,
            rings: 0,
            generations: 1,
            structures_tried: 3,
            local_optimizations: 3,
            topology_changes: 0,
            termination: "test".into(),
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

    fn write(file: &TempFile, outcome: &ConformerOutcome, max: usize) -> WriteReport {
        write_conformers(
            &file.0,
            outcome,
            std::path::Path::new("start.xyz"),
            "DREIDING",
            max,
        )
        .unwrap()
    }

    #[test]
    fn truncation_preserves_full_ensemble_populations_and_reports_the_omitted_tail() {
        let outcome = outcome();
        let expected: Vec<f64> = outcome
            .conformers
            .iter()
            .map(|c| c.population_fraction)
            .collect();
        let file = TempFile::new();
        let report = write(&file, &outcome, 2);

        assert_eq!(report.total, 3);
        assert_eq!(report.written, 2);
        assert_eq!(report.omitted, 1);
        assert_eq!(report.max, 2);
        assert!((report.omitted_population - expected[2]).abs() < 1.0e-12);

        let text = std::fs::read_to_string(&file.0).unwrap();
        let frames = crate::trajectory::parse_multi_xyz(&text).unwrap();
        assert_eq!(frames.len(), 2);
        for (index, frame) in frames.iter().enumerate() {
            let comment = &frame.metadata.comment;
            assert!(comment.contains(&format!("conformer {}/3", index + 1)), "{comment}");
            assert!(comment.contains(&format!("pop={:.8}", expected[index])), "{comment}");
            assert!(comment.contains("omitted=1"), "{comment}");
            assert!(
                comment.contains(&format!("omitted_pop={:.8}", expected[2])),
                "{comment}"
            );
        }

        // The old writer normalized over these two frames alone. Ensure this fixture distinguishes
        // that incorrect result from the preserved full-ensemble value.
        let subset = crate::conformer::populations(&[0.0, 1.0]);
        assert!((subset[0] - expected[0]).abs() > 0.01);
        assert!(!frames[0]
            .metadata
            .comment
            .contains(&format!("pop={:.8}", subset[0])));
    }

    #[test]
    fn zero_max_writes_an_empty_file_and_reports_the_entire_population_omitted() {
        let outcome = outcome();
        let file = TempFile::new();
        let report = write(&file, &outcome, 0);

        assert_eq!(report.total, 3);
        assert_eq!(report.written, 0);
        assert_eq!(report.omitted, 3);
        assert_eq!(report.max, 0);
        assert!((report.omitted_population - 1.0).abs() < 1.0e-12);
        assert_eq!(std::fs::metadata(&file.0).unwrap().len(), 0);
    }

    #[test]
    fn unlimited_output_keeps_every_frame_and_omits_no_population() {
        let outcome = outcome();
        let file = TempFile::new();
        let report = write(&file, &outcome, usize::MAX);

        assert_eq!(report.total, 3);
        assert_eq!(report.written, 3);
        assert_eq!(report.omitted, 0);
        assert_eq!(report.omitted_population, 0.0);
        assert!(report.omitted_population.is_sign_positive());
        let text = std::fs::read_to_string(&file.0).unwrap();
        let frames = crate::trajectory::parse_multi_xyz(&text).unwrap();
        assert_eq!(frames.len(), 3);
        assert!(frames
            .iter()
            .all(|frame| !frame.metadata.comment.contains("omitted=")));
    }

    #[test]
    fn help_states_population_scope_zero_limit_and_search_limits() {
        let text = help();
        assert!(text.contains("normalized over all ranked conformers found"));
        assert!(text.contains("--max 0"));
        assert!(text.contains("does not prove a global minimum"));
        assert!(!text.contains("search of a minimum"));
    }

    #[test]
    fn single_result_status_does_not_claim_global_uniqueness() {
        let status = crate::conformer::SINGLE_CONFORMER_TERMINATION;
        assert!(status.contains("other minima may exist"));
        assert!(!status.contains("only one"));
    }
}
