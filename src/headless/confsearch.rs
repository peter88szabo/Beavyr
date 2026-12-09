//! `beavyr confsearch`: the Conformer Search panel, without the window.

use std::path::Path;

use crate::conformer::{search, ConformerOutcome, SearchEngine};
use crate::qchem_interfaces::program::QcProgram;

use super::args::Args;
use super::common::{self, SEARCH_FLAGS, SEARCH_HELP, SEARCH_VALUED};

pub fn help() -> String {
    format!(
        "\
beavyr confsearch -- conformer search of a minimum (the Conformer Search panel)

    beavyr confsearch --input start.xyz --level GFN2-xTB --xtb /path/to/xtb --mult 2 --max 50

Options:
{SEARCH_HELP}
    --rerank N            afterwards, re-optimise the N lowest with GFN2-xTB and re-rank them,
                            as the panel's \"re-rank with xTB\" button does (needs --xtb)

Output: a multi-frame XYZ, lowest first; each comment line carries the rank, the absolute
energy on the level that ranked it (Hartree, where it has one), the relative energy and the
298 K population."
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
        let scratch = crate::qchem_interfaces::xtb_optimize::xtb_scratch_dir()
            .join(format!("headless_rerank_{}", std::process::id()));
        let refinement = crate::conformer::refine::refine_with_xtb(
            &mut outcome,
            &xtb,
            &scratch,
            charge,
            multiplicity,
            rerank,
        )
        .map_err(|e| format!("re-ranking with GFN2-xTB failed: {e}"))?;
        crate::qchem_interfaces::xtb_optimize::discard_xtb_run_dir(&scratch);
        println!(
            "  re-ranked     {} conformers with GFN2-xTB ({} xTB calls, {} changed place)",
            refinement.refined, refinement.xtb_calls, refinement.reordered
        );
        if !refinement.fell_back.is_empty() {
            println!(
                "  warning       {} conformer(s) fell back to the force field during re-ranking; \
                 their energies are not GFN2",
                refinement.fell_back.len()
            );
        }
        if outcome.conformers.len() > refinement.refined {
            // Only the refined ones have GFN2 energies; the rest would be mixed in misleadingly.
            outcome.conformers.truncate(refinement.refined);
            println!("  note          only the {} re-ranked conformers are written", refinement.refined);
        }
        level_label = "GFN2-xTB".to_string();
    }

    report(&outcome, &level_label);
    let written = write_conformers(&output, &outcome, &input, &level_label, max)?;
    println!("  wrote         {written} conformers to {}", output.display());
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

/// Writes the `max` lowest conformers as one multi-frame XYZ and returns how many were written.
pub fn write_conformers(
    path: &Path,
    outcome: &ConformerOutcome,
    input: &Path,
    level: &str,
    max: usize,
) -> Result<usize, String> {
    let stem = input
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    let list = sorted(outcome);
    let kept = list.len().min(max);
    // Relative energies and populations are recomputed over what is written, so the file is
    // self-consistent on its own even when --max dropped the tail.
    let lowest = list.first().map(|c| c.relative_energy_kcal).unwrap_or(0.0);
    let relative: Vec<f64> = list[..kept]
        .iter()
        .map(|c| c.relative_energy_kcal - lowest)
        .collect();
    let populations = crate::conformer::populations(&relative);
    let mut text = String::new();
    for (rank, (c, (rel, pop))) in list[..kept]
        .iter()
        .zip(relative.iter().zip(&populations))
        .enumerate()
    {
        let energy = c
            .energy_hartree
            .map(|e| format!("{e:.10}"))
            .unwrap_or_else(|| "n/a".into());
        let comment = format!(
            "{stem} conformer {}/{kept} level={level} E={energy} Eh rel={rel:.3} kcal/mol pop={pop:.4}{}",
            rank + 1,
            if outcome.constrained > 0 { " (constrained: TS-region conformer)" } else { "" }
        );
        text.push_str(&common::xyz_frame(&outcome.atoms, &c.positions_angstrom, &comment));
    }
    std::fs::write(path, text).map_err(|e| format!("could not write {}: {e}", path.display()))?;
    Ok(kept)
}

/// Whether a level can describe a bond forming or breaking.
pub fn describes_bond_breaking(engine: SearchEngine) -> bool {
    matches!(engine, SearchEngine::Gfn1 | SearchEngine::Gfn2 | SearchEngine::Tasi)
}
