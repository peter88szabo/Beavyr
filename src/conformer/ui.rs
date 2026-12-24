//! The Conformer Search panel.
//!
//! Deliberately short on controls. The number of rotatable bonds, which torsions to sample, the
//! population size and the generation count are all worked out from the structure, because they
//! are not things a chemist should have to guess at -- and a wrong guess quietly limits what the
//! search can find. What is left is how hard to look, and whether to re-rank the answers with
//! xTB.

use crate::ui_style::ResponseExt;

#[path = "results_window.rs"]
mod results_window;
pub(crate) use results_window::{window as results_window, is_open as results_open};

use bevy::prelude::*;
use bevy_egui::egui;

use crate::events::MoleculeChanged;
use crate::molecule::Molecule;
use crate::settings::MolSettings;
use crate::trajectory::{TrajectoryFrame, TrajectoryState};

use crate::optimizer::conformer_search::LocalOptimizer;
use crate::qchem_interfaces::program::QcProgram;

use super::{available_cores, ConformerOutcome, ConformerRun, SearchEngine, Thoroughness};

/// Draws search setup; completed results are displayed in their own window.
pub fn conformer_panel(
    ui: &mut egui::Ui,
    run: &mut ConformerRun,
    mol: &mut Molecule,
) {
    ui.scope(|ui| {
        crate::ui_style::modern(ui);
        panel_body(ui, run, mol)
    });
}

fn panel_body(
    ui: &mut egui::Ui,
    run: &mut ConformerRun,
    mol: &mut Molecule,
) {
    crate::ui_style::group(ui, "", |ui| {
        // --- Engine -------------------------------------------------------------------------------
        ui.horizontal(|ui| {
            ui.label("Engine");
            let previous_engine = run.settings.engine;
            egui::ComboBox::from_id_salt("conformer_engine")
                .selected_text(run.settings.engine.label())
                .show_ui(ui, |ui| {
                    for engine in SearchEngine::ALL {
                        ui.selectable_value(&mut run.settings.engine, engine, engine.label());
                    }
                });
            if run.settings.engine != previous_engine {
                run.error = None;
            }
        });
        if run.settings.engine != SearchEngine::Dreiding {
            ui.small(run.settings.engine.speed_note());
        }

        engine_path_rows(ui, run);
        if run.settings.engine.needs_xtb() || run.settings.engine.needs_behemoth() {
            ui.horizontal(|ui| {
                ui.label("Charge");
                ui.add_enabled(
                    !run.is_running(),
                    egui::DragValue::new(&mut run.settings.charge).range(-10..=10),
                );
                ui.label("Multiplicity");
                ui.add_enabled(
                    !run.is_running(),
                    egui::DragValue::new(&mut run.settings.multiplicity).range(1..=10),
                );
            });
        }
    });

    crate::ui_style::group(ui, "", |ui| {
        ui.horizontal(|ui| {
            ui.strong("Search effort");
            ui.add_space(56.0);
            ui.checkbox(&mut run.settings.reproducible, "Repeatable")
                .on_hover_text(
                    "Fixes the random seed, so running the search again on the same structure gives \
                     the same conformers.",
                );
        });
        // --- How hard to look ---------------------------------------------------------------------
        let effort_width = (ui.available_width() - 16.0) / 3.0;
        ui.horizontal(|ui| {
            for level in [
                Thoroughness::Quick,
                Thoroughness::Normal,
                Thoroughness::Thorough,
            ] {
                if ui
                    .add_sized(
                        [effort_width, 34.0],
                        egui::Button::new(level.label())
                            .selected(run.settings.thoroughness == level),
                    )
                    .on_hover_text(level.description())
                    .clicked_once()
                {
                    run.settings.thoroughness = level;
                }
            }
        });
        ui.add_space(4.0);
        let cores = available_cores().min(4);
        if !run.is_running() {
            run.settings.ncore = run.settings.ncore.clamp(1, cores);
        }
        ui.horizontal(|ui| {
            egui::ComboBox::from_id_salt("conformer_local_optimiser")
                .selected_text(run.settings.local_optimizer.label())
                .show_ui(ui, |ui| {
                    for method in LocalOptimizer::ALL {
                        ui.selectable_value(
                            &mut run.settings.local_optimizer,
                            method,
                            method.label(),
                        )
                        .on_hover_text(method.description());
                    }
                });
            ui.add_space(40.0);
            ui.label("Cores");
            ui.add_enabled(
                !run.is_running(),
                egui::DragValue::new(&mut run.settings.ncore)
                    .speed(1.0)
                    .range(1..=cores),
            )
            .on_hover_text(
                "How many structures to optimise at once. Every local optimisation is independent, \
                 so this scales almost linearly. It does not change the answer: with a fixed seed the \
                 same conformers come back on any number of cores.",
            );
        });

        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.label("Keep within");
            ui.add(
                egui::DragValue::new(&mut run.settings.energy_window_kcal)
                    .speed(0.5)
                    .range(1.0..=50.0)
                    .suffix(" kcal/mol"),
            );
            ui.label("of the best");
        });
    });

    frozen_bond_section(ui, run, mol);

    // --- Run ----------------------------------------------------------------------------------
    //
    // An external engine needs the xTB executable. Resolved here rather than inside the search, so
    // that module never has to know how paths are configured, and so the button can simply be
    // disabled with the reason shown when it is missing.
    let engine_binary = if run.settings.engine.needs_xtb() {
        Some(resolve_xtb(&run.xtb_path))
    } else if run.settings.engine.needs_behemoth() {
        Some(resolve(QcProgram::Behemoth, &run.behemoth_path))
    } else {
        None
    };
    let resolved_binary = match &engine_binary {
        Some(Ok(path)) => Some(path.clone()),
        _ => None,
    };
    run.settings.xtb_binary = run
        .settings
        .engine
        .needs_xtb()
        .then(|| resolved_binary.clone())
        .flatten();
    run.settings.behemoth_binary = run
        .settings
        .engine
        .needs_behemoth()
        .then(|| resolved_binary.clone())
        .flatten();

    let have_engine = engine_binary.is_none() || resolved_binary.is_some();
    let can_run = !run.is_running() && !run.is_refining() && !mol.atoms.is_empty() && have_engine;
    if ui
        .add_enabled(
            can_run,
            crate::ui_style::primary(
                egui::RichText::new("Search for conformers").color(egui::Color32::WHITE),
            )
            .min_size([ui.available_width(), 36.0].into()),
        )
        .clicked_once()
    {
        let before = mol.clone();
        match crate::calculation_geometry::prepare_display(ui.ctx(), mol) {
            Ok(()) => run.start(&before),
            Err(error) => run.error = Some(error),
        }
    }
    if run.is_running() {
        ui.horizontal(|ui| {
            ui.spinner();
            if let Some(elapsed) = run.elapsed() {
                ui.label(format!("Searching · {:.1} s", elapsed.as_secs_f64()));
            }
        });
    }

    if mol.atoms.is_empty() {
        ui.label(
            egui::RichText::new("Load or build a structure first.")
                .small()
                .weak(),
        );
    }
    if let Some(Err(problem)) = &engine_binary {
        ui.label(egui::RichText::new(problem).small().weak());
    }

    if let Some(error) = &run.error {
        ui.add_space(6.0);
        ui.colored_label(egui::Color32::from_rgb(220, 120, 90), error);
    }

    trail_section(ui, run, mol);

    results_window::reopen_button(ui, run);
}

/// Bonds whose torsion is not sampled, so that a C=C keeps the configuration it was drawn with.
///
/// Torsion perception reads geometry only, so a double bond looks like any other rotatable bond and
/// an E alkene or enol can come back Z. The bonds that look double and are still being sampled are
/// offered for one-click freezing, and named above the fold so the risk is visible even when the
/// section is closed.
fn frozen_bond_section(ui: &mut egui::Ui, run: &mut ConformerRun, mol: &Molecule) {
    let busy = run.is_running() || run.is_trailing();
    let same = |[p, q]: [usize; 2], a: usize, b: usize| (p, q) == (a, b) || (p, q) == (b, a);
    let suggestions: Vec<(usize, usize, f32)> = super::likely_double_bonds(mol)
        .into_iter()
        .filter(|&(a, b, _)| !run.settings.frozen_bonds.iter().any(|&f| same(f, a, b)))
        .collect();
    let name = |atom: usize| match mol.atoms.get(atom) {
        Some(symbol) => format!("{symbol}{}", atom + 1),
        None => format!("#{}", atom + 1),
    };
    let length = |a: usize, b: usize| match (mol.pos.get(a), mol.pos.get(b)) {
        (Some(p), Some(q)) => format!(" ({:.2} Å)", (*p - *q).length()),
        _ => String::new(),
    };

    let mut add: Option<[usize; 2]> = None;
    let mut remove: Option<usize> = None;
    ui.add_space(4.0);
    egui::CollapsingHeader::new(format!(
        "Frozen bonds ({})",
        run.settings.frozen_bonds.len()
    ))
    .id_salt("conformer_frozen_bonds")
    .default_open(false)
    .show(ui, |ui| {
        ui.label(
            egui::RichText::new(
                "The search finds rotatable bonds from the geometry alone -- a structure file \
                 carries no bond orders -- so a C=C is turned like a single bond and an E alkene \
                 or enol can come back Z. A frozen bond's torsion is not sampled; every other \
                 rotor still is.",
            )
            .small()
            .weak(),
        );

        // Entry by atom number, as for the active bonds.
        let count = mol.atoms.len();
        ui.horizontal(|ui| {
            ui.label("Atom");
            ui.add_enabled(
                !busy,
                egui::DragValue::new(&mut run.pending_frozen.0).range(1..=count.max(1)),
            );
            ui.label("to");
            ui.add_enabled(
                !busy,
                egui::DragValue::new(&mut run.pending_frozen.1).range(1..=count.max(1)),
            );
            let (a, b) = run.pending_frozen;
            let in_range = a != b && a >= 1 && b >= 1 && a <= count && b <= count;
            // Only a bond has a torsion to freeze; say so before it is added, not at search time.
            let bonded = in_range
                && mol
                    .bonds
                    .iter()
                    .any(|&(p, q, _)| same([p, q], a - 1, b - 1));
            if in_range {
                let text = if bonded {
                    format!("{} - {}{}", name(a - 1), name(b - 1), length(a - 1, b - 1))
                } else {
                    format!("{} and {} are not bonded", name(a - 1), name(b - 1))
                };
                ui.label(egui::RichText::new(text).small());
            }
            if ui
                .add_enabled(bonded && !busy, egui::Button::new("Freeze"))
                .clicked_once()
            {
                add = Some([a - 1, b - 1]);
            }
        });

        for (index, &[a, b]) in run.settings.frozen_bonds.iter().enumerate() {
            ui.horizontal(|ui| {
                ui.label(
                    egui::RichText::new(format!("{} - {}{}", name(a), name(b), length(a, b)))
                        .small(),
                );
                if ui
                    .add_enabled(!busy, egui::Button::new(egui::RichText::new("Remove").small()))
                    .clicked_once()
                {
                    remove = Some(index);
                }
            });
        }

        if !suggestions.is_empty() {
            ui.add_space(4.0);
            ui.label(egui::RichText::new("Short enough to be double, and sampled:").small());
            for &(a, b, bond_length) in &suggestions {
                ui.horizontal(|ui| {
                    ui.label(
                        egui::RichText::new(format!(
                            "{} - {} ({bond_length:.2} Å)",
                            name(a),
                            name(b)
                        ))
                        .small(),
                    );
                    if ui
                        .add_enabled(
                            !busy,
                            egui::Button::new(egui::RichText::new("Freeze").small()),
                        )
                        .clicked_once()
                    {
                        add = Some([a, b]);
                    }
                });
            }
        }
    });
    if !suggestions.is_empty() {
        let names: Vec<String> = suggestions
            .iter()
            .map(|&(a, b, _)| format!("{}-{}", name(a), name(b)))
            .collect();
        ui.label(
            egui::RichText::new(format!(
                "Looks double and will be sampled: {}. Freeze to keep its configuration.",
                names.join(", ")
            ))
            .small()
            .weak(),
        );
    }

    if let Some([a, b]) = add {
        if !run.settings.frozen_bonds.iter().any(|&f| same(f, a, b)) {
            run.settings.frozen_bonds.push([a, b]);
        }
    }
    if let Some(index) = remove {
        run.settings.frozen_bonds.remove(index);
    }
}

/// The reference for the search algorithm, shown once a search has produced results.
///
/// The genetic algorithm here is someone else's published work, not ours, so anyone using these
/// conformers in a paper should cite it. Putting this next to the results rather than in a
/// documentation file elsewhere is the only way it reliably gets seen.
fn citation(ui: &mut egui::Ui) {
    ui.label(egui::RichText::new("Please cite").strong());
    ui.label(
        egui::RichText::new(
            "The search algorithm is not ours. If you publish these conformers, cite the paper \
             it comes from:",
        )
        .small(),
    );
    ui.add_space(2.0);
    ui.label(
        egui::RichText::new(
            "A. Supady, V. Blum, C. Baldauf, \"First-Principles Molecular Structure Search with \
             a Genetic Algorithm\", J. Chem. Inf. Model. 2015, 55, 2338-2348.",
        )
        .small()
        .italics(),
    );
    ui.add_space(2.0);
    ui.horizontal(|ui| {
        ui.label(
            egui::RichText::new("doi:10.1021/acs.jcim.5b00243")
                .small()
                .weak(),
        );
        if ui
            .small_button("Copy")
            .on_hover_text("Copies the full reference to the clipboard.")
            .clicked_once()
        {
            ui.ctx().copy_text(CITATION.to_string());
        }
    });
    ui.add_space(4.0);
    ui.label(
        egui::RichText::new(
            "The DREIDING force field used for the energies has its own reference: \
             S. L. Mayo, B. D. Olafson, W. A. Goddard III, J. Phys. Chem. 1990, 94, 8897-8909.",
        )
        .small()
        .weak(),
    );
}

/// The reference in full, for the clipboard.
const CITATION: &str = "A. Supady, V. Blum, C. Baldauf, \"First-Principles Molecular Structure \
Search with a Genetic Algorithm\", J. Chem. Inf. Model. 2015, 55, 2338-2348. \
doi:10.1021/acs.jcim.5b00243\n\
S. L. Mayo, B. D. Olafson, W. A. Goddard III, \"DREIDING: A Generic Force Field for Molecular \
Simulations\", J. Phys. Chem. 1990, 94, 8897-8909. doi:10.1021/j100389a010";

/// An external program's path, editable here as well as in the optimizer panel.
///
/// Both read and write the same configuration file, so a path set in either -- or in an earlier
/// session -- is found by the other. Offering it here matters because an external engine simply
/// does not run without it, and being told to go and set it somewhere else is a dead end.
fn program_path_row(ui: &mut egui::Ui, running: bool, program: QcProgram, path: &mut String) {
    ui.horizontal(|ui| {
        ui.label(format!("{} path", program.label()));
        let response = ui.add_enabled(
            !running,
            egui::TextEdit::singleline(path)
                .desired_width(200.0)
                .hint_text(program.binary_hint()),
        );
        if response.lost_focus() {
            crate::qchem_interfaces::config::save_path(program, path);
        }
        if ui
            .add_enabled(!running, egui::Button::new("Browse…"))
            .clicked_once()
        {
            let mut dialog = rfd::FileDialog::new();
            if let Some(directory) = std::path::Path::new(path.as_str())
                .parent()
                .filter(|p| p.is_dir())
            {
                dialog = dialog.set_directory(directory);
            }
            if let Some(picked) = crate::recent_dir::pick_file(dialog) {
                *path = picked.display().to_string();
                crate::qchem_interfaces::config::save_path(program, path);
            }
        }
        // A marker as soon as it resolves, so there is no need to press Search to find out.
        if resolve(program, path).is_ok() {
            ui.label(egui::RichText::new("found").small().weak());
        }
    });
}

/// The path rows an engine needs, if any.
fn engine_path_rows(ui: &mut egui::Ui, run: &mut ConformerRun) {
    let running = run.is_running();
    if run.settings.engine.needs_xtb() {
        program_path_row(ui, running, QcProgram::Xtb, &mut run.xtb_path);
    }
    if run.settings.engine.needs_behemoth() {
        program_path_row(ui, running, QcProgram::Behemoth, &mut run.behemoth_path);
    }
}

/// Resolves a program path the way the optimizer panel does, so both agree on what counts as set.
fn resolve(program: QcProgram, path: &str) -> Result<std::path::PathBuf, String> {
    crate::qchem_interfaces::xtb_optimize::resolve_program_executable(program, path)
}

/// Shorthand for xTB, which three places here need.
fn resolve_xtb(path: &str) -> Result<std::path::PathBuf, String> {
    resolve(QcProgram::Xtb, path)
}

/// Transition-state conformers, by TStrail.
///
/// Its own section rather than part of the ordinary search, because it answers a different
/// question and costs differently: minutes of xTB rather than seconds of force field, and it needs
/// to be told which bonds are reacting.
fn trail_section(ui: &mut egui::Ui, run: &mut ConformerRun, mol: &mut Molecule) {
    ui.add_space(8.0);
    egui::CollapsingHeader::new("Transition-state conformers")
        .id_salt("conformer_tstrail")
        .default_open(false)
        .show(ui, |ui| {
            ui.label(
                egui::RichText::new(
                    "A transition state cannot simply be relaxed -- an optimiser slides it to \
                     reactant or product. This samples the conformers of the reactant instead, \
                     where the reacting atoms are still apart, then pushes each one over the \
                     barrier with an artificial force. Each pathway reaches its own transition \
                     state, so the results have a spread of active bond lengths rather than all \
                     sharing one.",
                )
                .small(),
            );

            ui.add_space(6.0);
            active_bond_editor(ui, run, mol);

            ui.add_space(6.0);
            ui.horizontal(|ui| {
                ui.label("Force");
                ui.add_enabled(
                    !run.is_trailing(),
                    egui::DragValue::new(&mut run.trail.force_kcal_per_angstrom)
                        .speed(5.0)
                        .range(10.0..=500.0)
                        .suffix(" kcal/mol/Å"),
                )
                .on_hover_text(
                    "How hard the reacting atoms are pulled together. Too weak and the barrier is \
                     never crossed; too strong and the structure is crushed on the way.",
                );
            });
            ui.horizontal(|ui| {
                ui.label("Steps per pathway");
                ui.add_enabled(
                    !run.is_trailing(),
                    egui::DragValue::new(&mut run.trail.cycles).range(5..=200),
                );
                ui.label("Pathways");
                ui.add_enabled(
                    !run.is_trailing(),
                    egui::DragValue::new(&mut run.trail.max_pathways).range(1..=100),
                )
                .on_hover_text("One per reactant conformer, so this caps the external cost.");
            });
            ui.horizontal(|ui| {
                ui.label("Charge");
                ui.add_enabled(
                    !run.is_trailing(),
                    egui::DragValue::new(&mut run.trail.charge).range(-10..=10),
                );
                ui.label("Multiplicity");
                ui.add_enabled(
                    !run.is_trailing(),
                    egui::DragValue::new(&mut run.trail.multiplicity).range(1..=10),
                );
            });

            program_path_row(ui, run.is_running(), QcProgram::Xtb, &mut run.xtb_path);
            let resolved = resolve_xtb(&run.xtb_path);

            ui.add_space(6.0);
            ui.horizontal(|ui| {
                let ready = resolved.is_ok()
                    && !run.trail.active.is_empty()
                    && !mol.atoms.is_empty()
                    && !run.is_trailing()
                    && !run.is_running();
                if ui
                    .add_enabled(
                        ready,
                        egui::Button::new("Search transition-state conformers"),
                    )
                    .clicked_once()
                {
                    if let Ok(binary) = &resolved {
                        let before = mol.clone();
                        match crate::calculation_geometry::prepare_display(ui.ctx(), mol) {
                            Ok(()) => run.start_trail(&before, binary.clone()),
                            Err(error) => run.trail_error = Some(error),
                        }
                    }
                }
                if run.is_trailing() {
                    ui.spinner();
                    if let Some(elapsed) = run.trail_elapsed() {
                        ui.label(format!("{:.0} s", elapsed.as_secs_f64()));
                    }
                }
            });
            if run.trail.active.is_empty() {
                ui.label(
                    egui::RichText::new("Add at least one active bond first.")
                        .small()
                        .weak(),
                );
            }
            if let Err(problem) = &resolved {
                ui.label(
                    egui::RichText::new(format!(
                        "{problem} This needs xTB: a force field cannot break a bond."
                    ))
                    .small()
                    .weak(),
                );
            }
            if let Some(problem) = &run.trail_error {
                ui.colored_label(
                    egui::Color32::from_rgb(220, 120, 90),
                    egui::RichText::new(problem).small(),
                );
            }

            if let Some(outcome) = run.trail_outcome.clone() {
                trail_results(ui, &outcome);
            }
        });
}

/// Entering and listing the bonds that are forming or breaking.
fn active_bond_editor(ui: &mut egui::Ui, run: &mut ConformerRun, mol: &Molecule) {
    ui.label(egui::RichText::new("Active bonds").strong());
    ui.label(
        egui::RichText::new(
            "The atoms whose bond is forming or breaking, by the numbers shown on screen.",
        )
        .small()
        .weak(),
    );

    let count = mol.atoms.len();
    ui.horizontal(|ui| {
        ui.label("Atom");
        ui.add_enabled(
            !run.is_trailing(),
            egui::DragValue::new(&mut run.pending_active.0).range(1..=count.max(1)),
        );
        ui.label("to");
        ui.add_enabled(
            !run.is_trailing(),
            egui::DragValue::new(&mut run.pending_active.1).range(1..=count.max(1)),
        );

        // Show what those numbers mean, so a mistyped index is obvious before it is added.
        let name = |one_based: usize| match mol.atoms.get(one_based.wrapping_sub(1)) {
            Some(symbol) => format!("{symbol}{one_based}"),
            None => format!("#{one_based}"),
        };
        let (a, b) = run.pending_active;
        let sensible = a != b && a >= 1 && b >= 1 && a <= count && b <= count;
        if sensible {
            let distance = (mol.pos[a - 1] - mol.pos[b - 1]).length();
            ui.label(
                egui::RichText::new(format!("{} - {} ({:.2} Å)", name(a), name(b), distance))
                    .small(),
            );
        }
        if ui
            .add_enabled(sensible && !run.is_trailing(), egui::Button::new("Add"))
            .clicked_once()
        {
            let bond = crate::conformer::afir::ActiveBond { a: a - 1, b: b - 1 };
            // Adding the same pair twice would double the force on it.
            let already = run.trail.active.iter().any(|existing| {
                (existing.a, existing.b) == (bond.a, bond.b)
                    || (existing.a, existing.b) == (bond.b, bond.a)
            });
            if !already {
                run.trail.active.push(bond);
            }
        }
    });

    let mut remove = None;
    for (index, bond) in run.trail.active.iter().enumerate() {
        ui.horizontal(|ui| {
            let name = |atom: usize| match mol.atoms.get(atom) {
                Some(symbol) => format!("{symbol}{}", atom + 1),
                None => format!("#{}", atom + 1),
            };
            let distance = if bond.a < mol.pos.len() && bond.b < mol.pos.len() {
                format!(" ({:.2} Å)", (mol.pos[bond.a] - mol.pos[bond.b]).length())
            } else {
                String::new()
            };
            ui.label(
                egui::RichText::new(format!("{} - {}{distance}", name(bond.a), name(bond.b)))
                    .small(),
            );
            if ui.small_button("Remove").clicked_once() {
                remove = Some(index);
            }
        });
    }
    if let Some(index) = remove {
        run.trail.active.remove(index);
    }
}

/// What a pathway search found.
fn trail_results(ui: &mut egui::Ui, outcome: &crate::conformer::tstrail::TrailOutcome) {
    ui.add_space(8.0);
    ui.separator();
    ui.add_space(6.0);
    ui.label(egui::RichText::new("Transition-state guesses").strong());
    ui.label(format!(
        "{} guess{} from {} pathway{} ({} reactant conformers, {} discarded as broken), {} xTB          calls.",
        outcome.guesses.len(),
        if outcome.guesses.len() == 1 { "" } else { "es" },
        outcome.pathways,
        if outcome.pathways == 1 { "" } else { "s" },
        outcome.reactant_conformers,
        outcome.discarded_broken,
        outcome.xtb_calls
    ));
    if outcome.failed > 0 {
        ui.label(
            egui::RichText::new(format!(
                "{} pathway{} failed{}",
                outcome.failed,
                if outcome.failed == 1 { "" } else { "s" },
                match &outcome.first_failure {
                    Some(problem) => format!(": {problem}"),
                    None => ".".into(),
                }
            ))
            .small()
            .weak(),
        );
    }

    // The spread is the point of the method, so it is stated rather than left to be read off the
    // table: a single value means a fixed-length search would have found the same thing.
    for (which, (lo, hi)) in outcome.active_length_range().iter().enumerate() {
        ui.label(
            egui::RichText::new(format!(
                "Active bond {} spans {lo:.2} to {hi:.2} Å across the guesses.",
                which + 1
            ))
            .small(),
        );
    }

    ui.add_space(6.0);
    egui::ScrollArea::vertical()
        .id_salt("tstrail_table")
        .max_height(220.0)
        .show(ui, |ui| {
            egui::Grid::new("tstrail_grid")
                .num_columns(4)
                .striped(true)
                .show(ui, |ui| {
                    ui.label(egui::RichText::new("#").strong());
                    ui.label(egui::RichText::new("ΔE (kcal/mol)").strong());
                    ui.label(egui::RichText::new("Active bonds (Å)").strong());
                    ui.label(egui::RichText::new("Crossed").strong());
                    ui.end_row();
                    for (index, guess) in outcome.guesses.iter().enumerate() {
                        ui.label(format!("{}", index + 1));
                        ui.label(format!("{:.2}", guess.relative_energy_kcal));
                        ui.label(
                            guess
                                .active_lengths
                                .iter()
                                .map(|l| format!("{l:.2}"))
                                .collect::<Vec<_>>()
                                .join(", "),
                        );
                        // A pathway still climbing when it stopped is a weaker starting point,
                        // and saying so is more use than hiding it.
                        if guess.crossed {
                            ui.label("yes");
                        } else {
                            ui.label(egui::RichText::new("no").weak());
                        }
                        ui.end_row();
                    }
                });
        });

    ui.add_space(4.0);
    ui.label(
        egui::RichText::new(
            "These are transition-state guesses, not transition states: the pathway maximum is \
             not refined and no saddle-point optimisation or IRC has been run. Take them to a \
             transition-state optimisation.",
        )
        .small()
        .weak(),
    );

    ui.add_space(6.0);
    ui.label(egui::RichText::new("Please cite").strong());
    ui.label(
        egui::RichText::new(
            "This method is not ours. If you publish transition states found with it, cite:",
        )
        .small(),
    );
    ui.label(
        egui::RichText::new(crate::conformer::tstrail::CITATION)
            .small()
            .italics(),
    );
    if ui
        .small_button("Copy")
        .on_hover_text("Copies the reference to the clipboard.")
        .clicked_once()
    {
        ui.ctx()
            .copy_text(crate::conformer::tstrail::CITATION.to_string());
    }
}

/// The GFN2 re-ranking: the button, and what the last one did.
///
/// Offered on the results rather than as a search setting, because it is a different kind of
/// wait. The search is seconds; this is minutes of process launches, so it is started
/// deliberately and the results already on screen stay readable while it runs.
fn refinement_row(ui: &mut egui::Ui, run: &mut ConformerRun, outcome: &ConformerOutcome) {
    ui.add_space(8.0);
    ui.separator();
    ui.add_space(6.0);

    if outcome.refined_with_xtb {
        if let Some(Ok(report)) = &run.refinement {
            ui.small(format!(
                "GFN2-xTB ranked {} structures in {} xTB calls. {} changed rank.",
                report.refined, report.xtb_calls, report.reordered
            ));
        }
        if !outcome.unranked.is_empty() {
            ui.colored_label(
                egui::Color32::from_rgb(230, 170, 90),
                format!(
                    "Populations use only converged GFN2 structures. Unranked geometries below are excluded ({} of {}).",
                    outcome.unranked.len(),
                    outcome.conformers.len() + outcome.unranked.len(),
                ),
            );
        }
        return;
    }
    let resolved = resolve_xtb(&run.xtb_path);
    let available = outcome.conformers.len();
    ui.horizontal(|ui| {
        ui.label("Re-rank the lowest");
        ui.add_enabled(
            !run.is_refining(),
            egui::DragValue::new(&mut run.refine_top).range(1..=available.max(1)),
        )
        .on_hover_text(
            "How many conformers to re-optimise. The cost is roughly linear in this, so it is a \
             judgement about how much the ordering matters -- refine all of them if it matters a \
             lot.",
        );
        ui.label(format!("of {available}"));
        if ui
            .add_enabled(!run.is_refining(), egui::Button::new("All"))
            .clicked_once()
        {
            run.refine_top = available.max(1);
        }
    });

    ui.horizontal(|ui| {
        let count = available.min(run.refine_top.max(1));
        let can_refine = resolved.is_ok() && !run.is_refining();
        if ui
            .add_enabled(
                can_refine,
                egui::Button::new(format!("Re-rank top {count} with xTB GFN2")),
            )
            .on_hover_text(
                "Re-optimises the leading conformers with GFN2 and re-orders them. Relative \
                 conformer energies are where a generic force field is weakest, so this is \
                 usually worth the wait.",
            )
            .clicked_once()
        {
            if let Ok(binary) = &resolved {
                run.start_refinement(binary.clone());
            }
        }
        if run.is_refining() {
            ui.spinner();
            ui.label("running xTB…");
        }
    });

    if let Err(problem) = &resolved {
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new(problem).small().weak());
        });
        program_path_row(ui, run.is_refining(), QcProgram::Xtb, &mut run.xtb_path);
    }

    if let Some(Err(problem)) = &run.refinement {
        ui.colored_label(
            egui::Color32::from_rgb(220, 120, 90),
            egui::RichText::new(format!(
                "xTB re-ranking failed. Showing the original results. {problem}"
            ))
            .small(),
        );
    }
}

enum ResultRow<'a> {
    Ranked(&'a super::Conformer),
    Unranked(&'a super::refine::Unranked),
}

fn result_rows(outcome: &ConformerOutcome) -> impl Iterator<Item = ResultRow<'_>> {
    outcome
        .conformers
        .iter()
        .map(ResultRow::Ranked)
        .chain(outcome.unranked.iter().map(ResultRow::Unranked))
}

impl ResultRow<'_> {
    fn positions(&self) -> &[f64] {
        match self {
            Self::Ranked(c) => &c.positions_angstrom,
            Self::Unranked(c) => &c.positions_angstrom,
        }
    }

    fn metadata(
        &self,
        index: usize,
        outcome: &ConformerOutcome,
    ) -> crate::trajectory_data::Metadata {
        use crate::trajectory_data::Metadata;
        match self {
            Self::Ranked(c) => Metadata::energy(
                c.relative_energy_kcal / crate::forcefield::dreiding::objective::HARTREE_TO_KCAL,
                true,
                format!(
                    "conformer {} of {}{}   relative_energy_kcal={:.10}   population = {:.2} %",
                    index + 1,
                    outcome.conformers.len(),
                    if outcome.refined_with_xtb {
                        "   level=GFN2-xTB"
                    } else {
                        ""
                    },
                    c.relative_energy_kcal,
                    c.population_fraction * 100.0,
                ),
            ),
            Self::Unranked(c) => Metadata::comment(format!(
                "Unranked original conformer {} ({})",
                c.original_rank,
                c.reason.label()
            )),
        }
    }
}

/// Puts the conformers into the Trajectory tool, lowest energy first.
fn load_as_trajectory(
    outcome: &ConformerOutcome,
    mol: &mut Molecule,
    traj: &mut TrajectoryState,
    settings: &MolSettings,
) {
    traj.frames = result_rows(outcome)
        .enumerate()
        .map(|(index, row)| TrajectoryFrame {
            metadata: row.metadata(index, outcome),
            atoms: outcome.atoms.clone(),
            pos: row
                .positions()
                .chunks_exact(3)
                .map(|c| Vec3::new(c[0] as f32, c[1] as f32, c[2] as f32))
                .collect(),
        })
        .collect();
    traj.current_frame = 0;
    traj.last_applied = None;
    traj.playing = false;
    traj.mode = crate::trajectory::PlaybackMode::Once;
    traj.direction = 1;
    traj.accum = 0.0;
    traj.overlay_dirty = true;
    traj.current_file = None;
    // Conformers differ only in torsion angles, so the bond graph is the same in every frame.
    // This is the case `fixed_bonds` exists for, and it avoids re-perceiving bonds per frame.
    traj.fixed_bonds = true;

    if let Some(first) = traj.frames.first() {
        mol.topology = None;
        mol.atoms = first.atoms.clone();
        mol.pos = first.pos.clone();
        mol.recompute_bonds(settings.bond_thresh_scale, settings.hbond_cutoff);
    }
}

/// Writes ranked structures first, followed by any excluded search geometries.
fn save_trajectory(ctx: &egui::Context, outcome: &ConformerOutcome) {
    let dialog = rfd::FileDialog::new()
        .set_file_name("conformers.xyz")
        .add_filter("XYZ trajectory", &["xyz"]);
    let Some(path) = crate::recent_dir::save_file(dialog) else {
        return;
    };

    if let Err(error) = std::fs::write(&path, conformer_xyz(outcome)) {
        crate::runtime_warning::push(
            ctx,
            "Cannot save conformers",
            &format!("{}: {error}", path.display()),
        );
    }
}

fn conformer_xyz(outcome: &ConformerOutcome) -> String {
    use std::fmt::Write;
    let mut text = String::new();
    for (index, row) in result_rows(outcome).enumerate() {
        let metadata = row.metadata(index, outcome);
        writeln!(text, "{}\n{}", outcome.atoms.len(), metadata.comment).unwrap();
        for (symbol, xyz) in outcome.atoms.iter().zip(row.positions().as_chunks::<3>().0) {
            writeln!(
                text,
                "{:<3} {:>14.8} {:>14.8} {:>14.8}",
                symbol, xyz[0], xyz[1], xyz[2]
            )
            .unwrap();
        }
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformer::Conformer;
    use std::time::Duration;

    pub(super) fn outcome() -> ConformerOutcome {
        ConformerOutcome {
            conformers: vec![
                Conformer {
                    positions_angstrom: vec![0.0, 0.0, 0.0, 1.1, 0.0, 0.0],
                    relative_energy_kcal: 0.0,
                    population_fraction: 0.8,
                    energy_hartree: None,
                },
                Conformer {
                    positions_angstrom: vec![0.0, 0.0, 0.0, 0.0, 1.1, 0.0],
                    relative_energy_kcal: 0.9,
                    population_fraction: 0.2,
                    energy_hartree: None,
                },
            ],
            rotors: 1,
            rings: 0,
            generations: 4,
            structures_tried: 40,
            local_optimizations: 30,
            topology_changes: 0,
            termination: "Converged".into(),
            elapsed: Duration::from_millis(1500),
            workers: 4,
            local_optimizer: LocalOptimizer::Cartesian,
            constrained: 0,
            best_found_in_generation: 3,
            radical_warning: None,
            refined_with_xtb: false,
            unranked: Vec::new(),
            atoms: vec!["C".into(), "H".into()],
        }
    }

    #[test]
    fn excluded_geometries_remain_viewable_without_population_or_energy_metadata() {
        use crate::conformer::refine::{Exclusion, Unranked};
        let mut outcome = outcome();
        outcome.refined_with_xtb = true;
        outcome.unranked.push(Unranked {
            original_rank: 3,
            positions_angstrom: vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.1],
            reason: Exclusion::ForceFieldRetry,
        });
        let mut traj = TrajectoryState::default();
        load_as_trajectory(
            &outcome,
            &mut Molecule::empty(),
            &mut traj,
            &MolSettings::default(),
        );
        let xyz = conformer_xyz(&outcome);
        let saved = crate::trajectory::parse_multi_xyz(&xyz).unwrap();
        for frames in [&traj.frames, &saved] {
            assert_eq!(frames.len(), 3);
            assert!(frames[1].metadata.energy_hartree.is_some());
            assert!(frames[1].metadata.energy_is_relative);
            assert!(frames[1].metadata.comment.contains("level=GFN2-xTB"));
            assert!(frames[1].metadata.comment.contains("population"));
            let last = &frames[2];
            assert_eq!(last.metadata.energy_hartree, None);
            assert!(last.metadata.comment.contains("GFN-FF fallback"));
            assert!(!last.metadata.comment.contains("population"));
            assert_eq!(last.pos[1], Vec3::new(0.0, 0.0, 1.1));
        }
    }

    #[test]
    fn loading_as_a_trajectory_keeps_every_conformer_in_order() {
        let mut mol = Molecule::empty();
        let mut traj = TrajectoryState::default();
        let settings = MolSettings::default();
        let outcome = outcome();

        load_as_trajectory(&outcome, &mut mol, &mut traj, &settings);

        assert_eq!(traj.frames.len(), 2);
        assert_eq!(traj.current_frame, 0);
        assert!(!traj.playing, "a fresh load should not start animating");
        // The first frame is the lowest-energy conformer, and it is what the viewer shows.
        assert_eq!(mol.atoms, outcome.atoms);
        assert!((mol.pos[1].x - 1.1).abs() < 1.0e-5);
        // Conformers share a bond graph, so it need not be re-perceived per frame.
        assert!(traj.fixed_bonds);
        // A stale frame index from a previous trajectory would show the wrong structure.
        assert_eq!(traj.last_applied, None);
    }

    #[test]
    fn every_frame_has_one_position_per_atom() {
        let mut mol = Molecule::empty();
        let mut traj = TrajectoryState::default();
        load_as_trajectory(&outcome(), &mut mol, &mut traj, &MolSettings::default());
        for frame in &traj.frames {
            assert_eq!(frame.pos.len(), frame.atoms.len());
        }
    }
}
