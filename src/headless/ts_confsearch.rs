//! `beavyr ts-confsearch`: transition-state conformers, without the window.
//!
//! Two methods, because they answer from different starting points:
//!
//! * `tstrail` -- the panel's "Transition-state conformers" section. Start from the **reactant**,
//!   find its conformers, and push each over the barrier along the active bonds with an artificial
//!   force (GFN2-xTB). Each pathway maximum is a TS guess, with its own active bond lengths.
//! * `constrained` -- start from a **transition state** already found (say at DFT), hold its
//!   forming/breaking coordinates at the values it has, and search everything else. Every
//!   conformer keeps that TS's stereochemistry and reacting geometry; what varies is the rest of
//!   the molecule.
//!
//! Neither returns optimised saddle points: both sets are the input to a TS optimisation and a
//! frequency check at the level of theory that matters.

use crate::conformer::afir::ActiveBond;
use crate::conformer::constraints::{measure_angle, measure_bond, measure_dihedral, Constraint};
use crate::conformer::tstrail::{self, TrailSettings};
use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;
use crate::optimizer::constrained::ConstraintCoordinate;
use crate::qchem_interfaces::program::QcProgram;

use super::args::{atom_list, Args};
use super::common::{self, SEARCH_FLAGS, SEARCH_HELP, SEARCH_VALUED};
use super::confsearch::{describes_bond_breaking, print_write_report, write_conformers};

pub fn help() -> String {
    format!(
        "\
beavyr ts-confsearch -- transition-state conformers

    # TStrail (the panel's \"Transition-state conformers\"): from the REACTANT
    beavyr ts-confsearch --method tstrail --input reactant.xyz --active 13,6 \\
                         --level GFN2-xTB --xtb /path/to/xtb --mult 2 --max 50

    # Constrained search: from a TRANSITION STATE, holding the forming bond
    beavyr ts-confsearch --method constrained --input ts.xyz --fix-bond 13,6 \\
                         --level GFN2-xTB --xtb /path/to/xtb --mult 2 --max 50

Atom numbers are one-based, as in the XYZ file.

Method:
    --method M            tstrail or constrained                         [default: tstrail]

TStrail options:
    --active I,J          a bond forming or breaking (repeat for several)        [required]
    --force F             artificial force, kcal/mol/Å                         [default: 100]
    --cycles N            optimisation cycles per pathway                       [default: 30]
    --pathways N          reactant conformers to push over the barrier          [default: 20]
    --rmsd R              heavy-atom RMSD (Å) below which two guesses are one [default: 0.35]
  --level sets the reactant conformer search only; the pathways always run on GFN2-xTB, so
  --xtb is always needed.

Constrained options (values are read from the input geometry):
    --fix-bond I,J        hold a bond length          (repeat for several)
    --fix-angle I,J,K     hold an angle
    --fix-dihedral I,J,K,L hold a dihedral
  --level must describe bond breaking: GFN1-xTB, GFN2-xTB or TASI.

Common options:
{SEARCH_HELP}

Output: a multi-frame XYZ, lowest first. TStrail energies are pathway maxima relative to the
lowest guess; constrained energies are constrained minima on the chosen level.

TStrail is Matsutani, Shomura, Tsuji & Maeda, J. Comput. Chem. 2026, 47, e70480 -- cite it if
you publish structures found with it."
    )
}

const TRAIL_VALUED: &[&str] = &["method", "active", "force", "cycles", "pathways", "rmsd"];
const CONSTRAINED_VALUED: &[&str] = &["fix-bond", "fix-angle", "fix-dihedral"];

pub fn run(argv: &[String]) -> Result<(), String> {
    let mut valued = SEARCH_VALUED.to_vec();
    valued.extend_from_slice(TRAIL_VALUED);
    valued.extend_from_slice(CONSTRAINED_VALUED);
    let args = Args::parse(argv, &valued, SEARCH_FLAGS)?;
    if args.flag("help") {
        println!("{}", help());
        return Ok(());
    }
    match args.value("method").unwrap_or("tstrail").to_ascii_lowercase().as_str() {
        "tstrail" => run_tstrail(&args),
        "constrained" => run_constrained(&args),
        other => Err(format!(
            "unknown --method {other:?}; choose tstrail or constrained"
        )),
    }
}

fn label(atoms: &[String], indices: &[usize]) -> String {
    indices
        .iter()
        .map(|&i| format!("{}{}", atoms[i], i + 1))
        .collect::<Vec<_>>()
        .join("-")
}

fn run_tstrail(args: &Args) -> Result<(), String> {
    for name in CONSTRAINED_VALUED {
        if !args.values(name).is_empty() {
            return Err(format!("--{name} belongs to --method constrained, not tstrail"));
        }
    }
    let (input, mol) = common::read_input(args)?;
    let natoms = mol.atoms.len();
    let conformer_settings = common::search_settings(args, natoms)?;
    let max = common::max_kept(args)?;
    let output = common::output_path(args, &input, "ts-confsearch");
    // The pathways are GFN2 whatever the reactant search used, so xTB is always needed.
    let xtb = match conformer_settings.xtb_binary.clone() {
        Some(path) => path,
        None => common::resolve_program(QcProgram::Xtb, args.value("xtb"), "BEAVYR_XTB", "xtb")?,
    };

    let mut active = Vec::new();
    for text in args.values("active") {
        let pair = atom_list(text, 2, natoms).map_err(|e| format!("--active {e}"))?;
        active.push(ActiveBond { a: pair[0], b: pair[1] });
    }
    if active.is_empty() {
        return Err("--active I,J is required: TStrail needs the bond(s) forming or breaking".into());
    }
    let defaults = TrailSettings::default();
    let settings = TrailSettings {
        active: active.clone(),
        force_kcal_per_angstrom: args.parsed("force", defaults.force_kcal_per_angstrom)?,
        cycles: args.parsed("cycles", defaults.cycles)?,
        max_pathways: args.parsed("pathways", defaults.max_pathways)?.max(1),
        rmsd_threshold: args.parsed("rmsd", defaults.rmsd_threshold)?,
        charge: conformer_settings.charge,
        multiplicity: conformer_settings.multiplicity,
    };

    println!("beavyr ts-confsearch --method tstrail");
    println!("  input         {} ({natoms} atoms, the reactant)", input.display());
    println!(
        "  active        {}",
        active
            .iter()
            .map(|b| label(&mol.atoms, &[b.a, b.b]))
            .collect::<Vec<_>>()
            .join(", ")
    );
    println!(
        "  reactant      {} search, {}",
        conformer_settings.engine.label(),
        conformer_settings.thoroughness.label()
    );
    println!(
        "  pathways      up to {} on GFN2-xTB, force {} kcal/mol/Å, {} cycles",
        settings.max_pathways, settings.force_kcal_per_angstrom, settings.cycles
    );
    println!("  xtb           {}", xtb.display());
    println!(
        "  charge/mult   {} / {}",
        settings.charge, settings.multiplicity
    );

    for &[a, b] in &conformer_settings.frozen_bonds {
        println!("  frozen        {}{}-{}{} (torsion not sampled)", mol.atoms[a], a + 1, mol.atoms[b], b + 1);
    }
    for note in common::unfrozen_double_bonds(&mol, &conformer_settings.frozen_bonds) {
        println!("  note          {note}");
    }

    let scratch = crate::qchem_interfaces::xtb_optimize::xtb_scratch_dir()
        .join(format!("headless_tstrail_{}", std::process::id()));
    let outcome = tstrail::run(&mol, &settings, &conformer_settings, &xtb, &scratch)
        .map_err(|e| e.to_string())?;
    crate::qchem_interfaces::xtb_optimize::discard_xtb_run_dir(&scratch);

    println!(
        "  found         {} TS guesses from {} pathways ({} reactant conformers, {} discarded as broken, {} pathways failed; {} xTB calls)",
        outcome.guesses.len(),
        outcome.pathways,
        outcome.reactant_conformers,
        outcome.discarded_broken,
        outcome.failed,
        outcome.xtb_calls
    );
    if let Some(problem) = &outcome.first_failure {
        println!("  first failure {problem}");
    }
    for (which, (lo, hi)) in outcome.active_length_range().iter().enumerate() {
        println!(
            "  spread        {}: {lo:.3} to {hi:.3} Å",
            label(&mol.atoms, &[active[which].a, active[which].b])
        );
    }

    let stem = input
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    let total = outcome.guesses.len();
    let kept = total.min(max);
    let omitted = total - kept;
    let mut text = String::new();
    println!();
    println!("  rank   rel/kcal mol-1   active lengths/Å         crossed");
    for (rank, guess) in outcome.guesses[..kept].iter().enumerate() {
        let lengths = active
            .iter()
            .zip(&guess.active_lengths)
            .map(|(b, r)| format!("{}={r:.3}", label(&mol.atoms, &[b.a, b.b])))
            .collect::<Vec<_>>()
            .join(" ");
        println!(
            "  {:>4}   {:>14.3}   {:<24} {}",
            rank + 1,
            guess.relative_energy_kcal,
            lengths,
            if guess.crossed { "yes" } else { "no" }
        );
        let truncation = if omitted > 0 {
            format!(" omitted={omitted}")
        } else {
            String::new()
        };
        let comment = format!(
            "{stem} TS-guess {}/{} level=GFN2-xTB (TStrail pathway maximum) rel={:.3} kcal/mol active: {lengths} crossed={}{truncation}",
            rank + 1,
            total,
            guess.relative_energy_kcal,
            if guess.crossed { "yes" } else { "no" }
        );
        text.push_str(&common::xyz_frame(&mol.atoms, &guess.positions_angstrom, &comment));
    }
    std::fs::write(&output, text)
        .map_err(|e| format!("could not write {}: {e}", output.display()))?;
    println!();
    println!("  wrote         {kept} TS guesses to {}", output.display());
    println!(
        "  omitted       {omitted} of {total} TS guesses (no Boltzmann population is assigned)"
    );
    if max == 0 && total > 0 {
        println!("  note          --max 0 requested an empty output");
    }
    println!("  cite          {}", tstrail::CITATION);
    Ok(())
}

fn run_constrained(args: &Args) -> Result<(), String> {
    for name in ["active", "force", "cycles", "pathways", "rmsd"] {
        if args.value(name).is_some() {
            return Err(format!("--{name} belongs to --method tstrail, not constrained"));
        }
    }
    let (input, mol) = common::read_input(args)?;
    let natoms = mol.atoms.len();
    let mut settings = common::search_settings(args, natoms)?;
    if !describes_bond_breaking(settings.engine) {
        return Err(format!(
            "{} cannot describe a bond forming or breaking, so a transition state relaxed on it \
             means nothing; use --level GFN2-xTB (or GFN1-xTB, TASI)",
            settings.engine.label()
        ));
    }
    let max = common::max_kept(args)?;
    let output = common::output_path(args, &input, "ts-confsearch");
    let x = common::coords_bohr(&mol);

    let mut constraints = Vec::new();
    for text in args.values("fix-bond") {
        let a = atom_list(text, 2, natoms).map_err(|e| format!("--fix-bond {e}"))?;
        constraints.push(Constraint {
            coordinate: ConstraintCoordinate::Bond([a[0], a[1]]),
            value: measure_bond(&x, a[0], a[1]),
        });
    }
    for text in args.values("fix-angle") {
        let a = atom_list(text, 3, natoms).map_err(|e| format!("--fix-angle {e}"))?;
        constraints.push(Constraint {
            coordinate: ConstraintCoordinate::Angle([a[0], a[1], a[2]]),
            value: measure_angle(&x, a[0], a[1], a[2]),
        });
    }
    for text in args.values("fix-dihedral") {
        let a = atom_list(text, 4, natoms).map_err(|e| format!("--fix-dihedral {e}"))?;
        constraints.push(Constraint {
            coordinate: ConstraintCoordinate::Dihedral([a[0], a[1], a[2], a[3]]),
            value: measure_dihedral(&x, a[0], a[1], a[2], a[3]),
        });
    }
    if constraints.is_empty() {
        return Err(
            "give at least one --fix-bond (or --fix-angle/--fix-dihedral): the reacting \
             coordinates to hold"
                .into(),
        );
    }

    println!("beavyr ts-confsearch --method constrained");
    println!("  input         {} ({natoms} atoms, a transition state)", input.display());
    for c in &constraints {
        println!("  hold          {}", c.describe(&mol.atoms));
    }
    println!("  level         {}", settings.engine.label());
    if let Some(xtb) = &settings.xtb_binary {
        println!("  xtb           {}", xtb.display());
    }
    println!(
        "  charge/mult   {} / {}",
        settings.charge, settings.multiplicity
    );
    println!(
        "  search        {}, {} at once, window {} kcal/mol",
        settings.thoroughness.label(),
        settings.ncore,
        settings.energy_window_kcal
    );

    for &[a, b] in &settings.frozen_bonds {
        println!("  frozen        {}{}-{}{} (torsion not sampled)", mol.atoms[a], a + 1, mol.atoms[b], b + 1);
    }
    for note in common::unfrozen_double_bonds(&mol, &settings.frozen_bonds) {
        println!("  note          {note}");
    }

    let level = settings.engine.label().to_string();
    settings.constraints = constraints.clone();
    let outcome = crate::conformer::search(&mol, settings).map_err(|e| e.to_string())?;
    println!(
        "  found         {} constrained conformers ({} rotors sampled; {} generations, {} local optimisations, {:.1} s; {})",
        outcome.conformers.len(),
        outcome.rotors,
        outcome.generations,
        outcome.local_optimizations,
        outcome.elapsed.as_secs_f64(),
        outcome.termination
    );
    common::report_rejected_products(&outcome);
    // Show that the held coordinates really were held, on the lowest conformer.
    if let Some(best) = outcome
        .conformers
        .iter()
        .min_by(|a, b| a.relative_energy_kcal.total_cmp(&b.relative_energy_kcal))
    {
        let xb: Vec<f64> = best
            .positions_angstrom
            .iter()
            .map(|a| a / BOHR_TO_ANGSTROM)
            .collect();
        for c in &constraints {
            let held = match c.coordinate {
                ConstraintCoordinate::Bond([a, b]) => {
                    format!("{:.3} Å", measure_bond(&xb, a, b) * BOHR_TO_ANGSTROM)
                }
                ConstraintCoordinate::Angle([a, b, d]) => {
                    format!("{:.1}°", measure_angle(&xb, a, b, d).to_degrees())
                }
                ConstraintCoordinate::Dihedral([a, b, d, e]) => {
                    format!("{:.1}°", measure_dihedral(&xb, a, b, d, e).to_degrees())
                }
            };
            println!(
                "  lowest has    {} = {held}",
                label(&mol.atoms, &c.atoms())
            );
        }
    }
    let written = write_conformers(&output, &outcome, &input, &level, max)?;
    print_write_report(&written, &output);
    println!(
        "  note          constrained minima, not saddle points: optimise each as a TS at the \
         level that matters"
    );
    Ok(())
}
