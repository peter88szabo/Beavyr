//! Quantum Chemistry panel. Presentation state lives in egui.

use crate::ui_style::ResponseExt;

use super::*;
use crate::molecule::dummy_count;
use crate::qchem_interfaces::{method, orca_method, psi4_method, pyscf_method, sparrow_method};
use std::path::PathBuf;

#[path = "input_editor.rs"]
mod input_editor;
pub(crate) use input_editor::{show as input_editor_window, project_input_state, restore_project_input_state};

#[path = "spectrum_controls.rs"]
mod spectrum_controls;
#[path = "tolerance_window.rs"]
pub(super) mod tolerance_window;

const ACCENT: egui::Color32 = egui::Color32::from_rgb(104, 174, 255);
const WARNING: egui::Color32 = egui::Color32::from_rgb(230, 170, 90);
const ERROR: egui::Color32 = egui::Color32::from_rgb(230, 120, 90);
const WIDTH: f32 = 400.0;
const PREFS_ID: &str = "qc_panel_presentation_v1";

#[derive(Clone)]
struct Presentation {
    docked: bool,
    configure: bool,
    method_search: String,
    functional_search: String,
    basis_search: String,
    generator_path: String,
    generator_error: Option<String>,
    binary_check: Option<(QcProgram, String, Result<PathBuf, String>)>,
}

impl Default for Presentation {
    fn default() -> Self {
        Self {
            docked: false,
            configure: false,
            method_search: String::new(),
            functional_search: String::new(),
            basis_search: String::new(),
            generator_path: crate::qchem_panel::run::spectrum_job::generator_path(),
            generator_error: None,
            binary_check: None,
        }
    }
}

fn presentation(ctx: &egui::Context) -> Presentation {
    ctx.data_mut(|data| {
        data.get_temp_mut_or_default::<Presentation>(egui::Id::new(PREFS_ID))
            .clone()
    })
}

fn store(ctx: &egui::Context, state: Presentation) {
    ctx.data_mut(|data| data.insert_temp(egui::Id::new(PREFS_ID), state));
}

pub(crate) fn project_presentation(ctx: &egui::Context) -> (bool, bool) {
    let state = presentation(ctx);
    (true, state.docked)
}

pub(crate) fn restore_project_presentation(ctx: &egui::Context, value: (bool, bool)) {
    let mut state = presentation(ctx);
    state.docked = value.1;
    store(ctx, state);
}

pub(crate) fn is_docked(ctx: &egui::Context) -> bool {
    let state = presentation(ctx);
    state.docked
}

pub(crate) fn docked_width(ctx: &egui::Context) -> f32 {
    ctx.data_mut(|data| {
        data.get_temp::<f32>(egui::Id::new("qc_panel_docked_width"))
            .unwrap_or(WIDTH)
    })
}

pub(super) fn show(
    ctx: &egui::Context,
    host_ui: &mut egui::Ui,
    panel: &mut QcPanelState,
    task: &mut QcRunTask,
    opt_panel: &mut XtbPanelState,
    mol: &mut Molecule,
) -> Option<egui::Rect> {
    let mut open = panel.open;
    let mut close = false;
    let rect = if is_docked(ctx) {
        let result = egui::Panel::right("modern_quantum_chemistry")
            .default_size(WIDTH)
            .min_size(352.0)
            .max_size(576.0)
            .resizable(true)
            .show(host_ui, |ui| {
                close = contents(ui, panel, task, opt_panel, mol)
            });
        ctx.data_mut(|data| {
            data.insert_temp(
                egui::Id::new("qc_panel_docked_width"),
                result.response.rect.width(),
            )
        });
        Some(result.response.rect)
    } else {
        let viewport = ctx.viewport_rect();
        egui::Window::new("Quantum Chemistry")
            .id(egui::Id::new("quantum_chemistry_window_v2"))
            .open(&mut open)
            .resizable(true)
            .default_size([WIDTH, 760.0_f32.min(viewport.height() - 32.0)])
            .min_width(352.0)
            .min_height(540.0)
            .default_pos([
                viewport.left() + 16.0,
                viewport.top() + 16.0,
            ])
            .show(ctx, |ui| close = contents(ui, panel, task, opt_panel, mol))
            .map(|window| window.response.rect)
    };
    panel.open = open && !close;
    rect
}

fn style(ui: &mut egui::Ui) {
    let style = ui.style_mut();
    style.spacing.item_spacing = egui::vec2(8.0, 8.0);
    style.spacing.button_padding = egui::vec2(10.0, 6.0);
    style.spacing.interact_size.y = 30.0;
    style.visuals.selection.bg_fill = egui::Color32::from_rgb(35, 75, 117);
    style.visuals.selection.stroke = egui::Stroke::new(1.0, ACCENT);
    for widget in [
        &mut style.visuals.widgets.inactive,
        &mut style.visuals.widgets.hovered,
        &mut style.visuals.widgets.active,
    ] {
        widget.corner_radius = egui::CornerRadius::same(6);
    }
}

fn card(ui: &egui::Ui) -> egui::Frame {
    egui::Frame::new()
        .fill(ui.visuals().faint_bg_color)
        .stroke(ui.visuals().widgets.noninteractive.bg_stroke)
        .corner_radius(8)
        .inner_margin(10)
}

struct CodeStatus {
    ready: bool,
    label: &'static str,
    detail: String,
}

fn code_status(
    state: &mut Presentation,
    panel: &QcPanelState,
    opt_panel: &XtbPanelState,
) -> CodeStatus {
    if let Some(module) = panel.program.python_module() {
        let environment = crate::qchem_interfaces::python_env::cached(module);
        return CodeStatus {
            ready: environment.is_ready(),
            label: if environment.is_ready() {
                "Python ready"
            } else {
                "Setup needed"
            },
            detail: environment.detail(),
        };
    }
    if !panel.program.needs_binary_path() {
        return CodeStatus {
            ready: true,
            label: "Built in",
            detail: "DREIDING runs inside Beavyr.".into(),
        };
    }
    let path = opt_panel
        .paths
        .iter()
        .find(|(program, _)| *program == panel.program)
        .map(|(_, path)| path.as_str())
        .unwrap_or("");
    if !state
        .binary_check
        .as_ref()
        .is_some_and(|(program, checked, _)| *program == panel.program && checked == path)
    {
        state.binary_check = Some((
            panel.program,
            path.to_owned(),
            resolve_program_executable(panel.program, path),
        ));
    }
    match &state.binary_check.as_ref().unwrap().2 {
        Ok(path) => CodeStatus {
            ready: true,
            label: "Executable found",
            detail: path.display().to_string(),
        },
        Err(error) => CodeStatus {
            ready: false,
            label: "Setup needed",
            detail: error.clone(),
        },
    }
}

fn header(
    ui: &mut egui::Ui,
    state: &mut Presentation,
    panel: &mut QcPanelState,
    running: bool,
) -> bool {
    let mut close = false;
    ui.horizontal(|ui| {
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            close = ui
                .small_button("×")
                .on_hover_text("Close setup; a running calculation continues")
                .clicked_once();
            if ui
                .small_button(if state.docked { "Float" } else { "Dock" })
                .clicked_once()
            {
                state.docked = !state.docked;
            }
        });
    });

    // The code chooser is deliberately outside the scrolling settings.
    ui.horizontal(|ui| {
        let mut chosen = panel.program;
        ui.add_enabled_ui(!running, |ui| {
            egui::ComboBox::from_id_salt("modern_qc_program")
                .width((ui.available_width() - 116.0).max(180.0))
                .height(360.0)
                .selected_text(panel.program.label())
                .show_ui(ui, |ui| {
                    for program in QcProgram::ALL {
                        ui.selectable_value(&mut chosen, program, program.label());
                    }
                });
        });
        if chosen != panel.program {
            panel.set_program(chosen);
            state.method_search.clear();
            state.functional_search.clear();
            state.basis_search.clear();
            state.binary_check = None;
        }
        if ui.button("Configure…").clicked_once() {
            state.configure = !state.configure;
        }
    });
    close
}

fn electronic_state_row(
    ui: &mut egui::Ui,
    panel: &mut QcPanelState,
    mol: &Molecule,
    running: bool,
) {
    charge_and_multiplicity(ui, panel, running);
    let dummies = dummy_count(&mol.atoms);
    if dummies > 0 {
        ui.small(format!(
            "{dummies} dummy atom(s) will be removed from the geometry before calculation"
        ));
    }
}

fn job_problem(panel: &QcPanelState, job_type: JobType) -> Option<&'static str> {
    if job_type == panel.job {
        if let Some(problem) = panel.custom_input_problem() {
            return Some(problem);
        }
    }
    if !(panel.has_input_file() && panel.advanced) {
        if let Some(reason) = method::method_selection_problem(
            panel.program,
            panel.method,
            &panel.config,
        ) {
            return Some(reason);
        }
        if let Some(reason) = job::search::direct_method_problem(
            panel.program,
            panel.method,
            job_type,
            &panel.config.search,
            panel.wavefunction,
        ) {
            return Some(reason);
        }
    }
    job::correlated::unsupported_job(panel.program, panel.method, job_type)
}

fn job_choices(ui: &mut egui::Ui, panel: &mut QcPanelState, running: bool) {
    card(ui).show(ui, |ui| {
        ui.set_min_width((ui.available_width() - 1.0).max(0.0));
        if panel.program == QcProgram::StdaXtb {
            ui.strong("UV-Vis / excited states");
            return;
        }
        ui.horizontal(|ui| {
            ui.strong("What to calculate");
            ui.add_enabled_ui(!running, |ui| {
                ui.menu_button("More…", |ui| {
                    for (job, label) in [
                        (JobType::SinglePoint, "Single-point energy"),
                        (JobType::Gradient, "Gradient"),
                        (JobType::Frequencies, "Freq/Hessian"),
                        (JobType::OptimizeThenFrequencies, "Opt+Freq"),
                        (JobType::TransitionState, "Transition-state optimization"),
                        (JobType::Scan, "Scan"),
                        (JobType::Optimize, "Optimization"),
                        (JobType::Irc, "IRC"),
                        (JobType::TdDft, "UV-Vis / excited states"),
                        (JobType::Mecp, "MECP / Spin crossing"),
                    ] {
                        let reason = job_problem(panel, job);
                        let response = ui.add_enabled(
                            reason.is_none(),
                            egui::Button::new(label).selected(panel.job == job),
                        );
                        if let Some(reason) = reason {
                            response.clone().on_disabled_hover_text(reason);
                        }
                        if response.clicked_once() {
                            panel.job = job;
                            ui.close();
                        }
                    }
                });
            });
        });
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 6.0;
            ui.spacing_mut().button_padding = egui::vec2(8.0, 4.0);
            for (job, label) in [
                (JobType::SinglePoint, "Energy"),
                (JobType::Optimize, "Optimize"),
                (JobType::Frequencies, "Freq/Hessian"),
                (JobType::OptimizeThenFrequencies, "Opt+Freq"),
            ]
            {
                let reason = job_problem(panel, job);
                let response = ui.add_enabled(
                    !running && reason.is_none(),
                    egui::Button::new(label).selected(panel.job == job),
                );
                if let Some(reason) = reason {
                    response.clone().on_disabled_hover_text(reason);
                }
                if response.clicked_once() {
                    panel.job = job;
                }
            }
        });
        if panel.needs_excited_state_options() && !spectrum_controls::active(panel) {
            excited_state_row(ui, panel, running);
        }
    });
}

#[derive(Clone)]
struct Choice {
    label: &'static str,
    keyword: &'static str,
    group: &'static str,
}

impl Choice {
    fn matches(&self, query: &str) -> bool {
        let query = query.trim().to_lowercase();
        self.label.to_lowercase().contains(&query)
            || self.keyword.to_lowercase().contains(&query)
            || self.group.to_lowercase().contains(&query)
    }
}

fn picker(
    ui: &mut egui::Ui,
    label: &str,
    id: &str,
    value: &mut String,
    choices: &[Choice],
    search: &mut String,
    allow_custom: bool,
    enabled: bool,
) {
    ui.horizontal(|ui| {
        ui.add_sized([86.0, 30.0], egui::Label::new(label));
        let selected = choices
            .iter()
            .find(|choice| choice.keyword == value)
            .map(|choice| choice.label)
            .unwrap_or(value.as_str())
            .to_owned();
        ui.add_enabled_ui(enabled, |ui| {
            egui::ComboBox::from_id_salt(id)
                .width(ui.available_width())
                .selected_text(selected)
                .close_behavior(egui::PopupCloseBehavior::CloseOnClickOutside)
                .show_ui(ui, |ui| {
                    ui.add(
                        egui::TextEdit::singleline(search)
                            .hint_text("Search by name or keyword")
                            .desired_width(f32::INFINITY),
                    );
                    egui::ScrollArea::vertical()
                        .max_height(280.0)
                        .show(ui, |ui| {
                            let mut group = None;
                            let mut found = false;
                            for (index, choice) in choices
                                .iter()
                                .enumerate()
                                .filter(|(_, choice)| choice.matches(search))
                            {
                                found = true;
                                if group != Some(choice.group) && !choice.group.is_empty() {
                                    ui.small(choice.group);
                                    group = Some(choice.group);
                                }
                                ui.push_id(index, |ui| {
                                    if ui
                                        .selectable_label(*value == choice.keyword, choice.label)
                                        .clicked_once()
                                    {
                                        *value = choice.keyword.to_owned();
                                        ui.close();
                                    }
                                });
                            }
                            if !found {
                                ui.small("No matching entries");
                            }
                            if allow_custom
                                && !search.trim().is_empty()
                                && !choices.iter().any(|choice| {
                                    choice.keyword.eq_ignore_ascii_case(search.trim())
                                })
                            {
                                if ui
                                    .button(format!("Use custom: {}", search.trim()))
                                    .clicked_once()
                                {
                                    *value = search.trim().to_owned();
                                    ui.close();
                                }
                            }
                        });
                });
        });
    });
}

fn functional_choices(program: QcProgram, method: Option<QcMethod>) -> Vec<Choice> {
    let dft = method == Some(QcMethod::Dft);
    if program == QcProgram::Mrcc {return crate::qchem_interfaces::mrcc::FUNCTIONALS.iter().map(|(s,g)|Choice{label:s,keyword:s,group:g}).collect();}
    match program {
        QcProgram::Orca => orca_method::FUNCTIONALS
            .iter()
            .filter(|entry| !dft || entry.family != orca_method::Family::HartreeFock)
            .map(|entry| Choice {
                label: entry.label,
                keyword: entry.keyword,
                group: entry.family.heading(),
            })
            .collect(),
        QcProgram::PySCF => pyscf_method::FUNCTIONALS
            .iter()
            .filter(|entry| !dft || !entry.is_hartree_fock())
            .map(|entry| Choice {
                label: entry.label,
                keyword: entry.cli,
                group: entry.family.heading(),
            })
            .collect(),
        QcProgram::Psi4 | QcProgram::Psi4Py => psi4_method::FUNCTIONALS
            .iter()
            .filter(|entry| !dft || !entry.is_hartree_fock())
            .map(|entry| Choice {
                label: entry.label,
                keyword: entry.name,
                group: entry.family.heading(),
            })
            .collect(),
        QcProgram::SparrowPy => sparrow_method::METHODS
            .iter()
            .map(|entry| Choice {
                label: entry.label,
                keyword: entry.name,
                group: entry.family.heading(),
            })
            .collect(),
        _ => method::FUNCTIONALS
            .iter()
            .filter(|entry| !dft || !entry.cli.eq_ignore_ascii_case("hf"))
            .map(|entry| Choice {
                label: entry.label,
                keyword: entry.cli,
                group: if entry.composite.is_some() {
                    "Composite"
                } else {
                    "Functionals"
                },
            })
            .collect(),
    }
}

fn basis_choices(program: QcProgram, f12: bool) -> Vec<Choice> {
    if program == QcProgram::Mrcc {
        return crate::qchem_interfaces::mrcc::BASES.iter().filter(|s| !f12 || s.contains("-F12")).map(|s| Choice {label:s,keyword:s,group:"MRCC"}).collect();
    }
    if f12 {
        return orca_run::F12_BASIS_SETS
            .iter()
            .map(|(label, keyword)| Choice {
                label,
                keyword,
                group: "F12 basis sets",
            })
            .collect();
    }
    match program {
        QcProgram::Orca => orca_method::BASIS_GROUPS
            .iter()
            .flat_map(|group| {
                group.sets.iter().map(move |(label, keyword)| Choice {
                    label,
                    keyword,
                    group: group.name,
                })
            })
            .collect(),
        QcProgram::PySCF => pyscf_method::BASIS_GROUPS
            .iter()
            .flat_map(|group| {
                group.sets.iter().map(move |(label, keyword)| Choice {
                    label,
                    keyword,
                    group: group.name,
                })
            })
            .collect(),
        QcProgram::Psi4 | QcProgram::Psi4Py => psi4_method::BASIS_GROUPS
            .iter()
            .flat_map(|group| {
                group.sets.iter().map(move |(label, keyword)| Choice {
                    label,
                    keyword,
                    group: group.name,
                })
            })
            .collect(),
        _ => method::BASIS_GROUPS
            .iter()
            .flat_map(|group| {
                group.sets.iter().map(move |(label, keyword)| Choice {
                    label,
                    keyword,
                    group: group.name,
                })
            })
            .collect(),
    }
}

fn theory_card(
    ui: &mut egui::Ui,
    state: &mut Presentation,
    panel: &mut QcPanelState,
    running: bool,
) {
    card(ui).show(ui, |ui| {
        ui.set_min_width((ui.available_width() - 1.0).max(0.0));
        if spectrum_controls::active(panel) {
            spectrum_controls::settings(ui, panel, running);
            return;
        }
        if panel.program == QcProgram::So3lr {
            use crate::qchem_interfaces::so3lr::Model;
            let model = &mut panel.config.so3lr.model;
            let mut selected = model.keyword().to_owned();
            let choices: Vec<_> = Model::ALL.iter().map(|m| Choice {
                label: m.label(), keyword: m.keyword(), group: "",
            }).collect();
            picker(ui, "Method", "modern_qc_so3lr", &mut selected, &choices,
                   &mut state.method_search, false, !running);
            if let Some(choice) = Model::ALL.into_iter().find(|m| m.keyword() == selected) {
                *model = choice;
            }
            ui.small(model.description());
            return;
        }
        let methods = job::methods_for(panel.program);
        if methods.is_empty() {
            ui.small("DREIDING force field · parameters follow the atom types");
            return;
        }
        let choices: Vec<_> = methods
            .iter()
            .map(|method| Choice {
                label: method.label(),
                keyword: method.label(),
                group: "",
            })
            .collect();
        let mut selected = panel
            .method
            .map(|method| method.label())
            .unwrap_or("Choose a method")
            .to_owned();
        picker(
            ui,
            "Method",
            "modern_qc_method",
            &mut selected,
            &choices,
            &mut state.method_search,
            false,
            !running,
        );
        if let Some(&method) = methods.iter().find(|method| method.label() == selected) {
            if panel.method != Some(method) {
                panel.method = Some(method);
                adopt_method_defaults(panel, method);
                state.basis_search.clear();
            }
        }

        if job::correlated::reference_choice(panel.program, panel.method) {
            let current = job::correlated::reference(panel.config.cc_reference, panel.multiplicity);
            ui.horizontal(|ui| {
                ui.add_sized([86.0, 30.0], egui::Label::new("Reference"));
                ui.add_enabled_ui(!running, |ui| {
                    egui::ComboBox::from_id_salt("modern_qc_cc_reference")
                        .selected_text(current.label())
                        .show_ui(ui, |ui| {
                            for r in job::correlated::Reference::options(panel.multiplicity) {
                                if ui.selectable_label(current == r, r.label()).clicked() {
                                    panel.config.cc_reference = Some(r);
                                }
                            }
                        });
                });
            })
            .response
            .on_hover_text("SCF reference for CCSD(T). Closed shell: RHF (default) or UHF. Open shell: UHF (default, as in ORCA) or ROHF.");
        }
        if panel.method.is_some_and(job::correlated::needs_active_space) {
            ui.horizontal(|ui| {
                ui.label("Active electrons");
                ui.add_enabled(!running, egui::DragValue::new(&mut panel.config.active_space.electrons).range(0..=1000));
                ui.label("Orbitals");
                ui.add_enabled(!running, egui::DragValue::new(&mut panel.config.active_space.orbitals).range(0..=1000));
            });
        }

        if panel.needs_functional() {
            picker(
                ui,
                if panel.program == QcProgram::SparrowPy {
                    "Parameters"
                } else {
                    "Functional"
                },
                "modern_qc_functional",
                &mut panel.config.functional,
                &functional_choices(panel.program, panel.method),
                &mut state.functional_search,
                true,
                !running,
            );
            if panel.program == QcProgram::Orca {
                if let Some(note) = orca_method::composite_note(&panel.config.functional) {
                    ui.add(
                        egui::Label::new(
                            egui::RichText::new(format!("Includes: {note}"))
                                .small()
                                .weak(),
                        )
                        .truncate(),
                    )
                    .on_hover_text(note);
                }
                let built_in = orca_method::is_composite(&panel.config.functional)
                    || orca_method::carries_own_dispersion(&panel.config.functional);
                ui.horizontal(|ui| {
                    ui.add_sized([86.0, 30.0], egui::Label::new("Dispersion"));
                    ui.add_enabled_ui(!running && !built_in, |ui| {
                        egui::ComboBox::from_id_salt("modern_qc_dispersion")
                            .width(ui.available_width())
                            .selected_text(if built_in {
                                "Included in functional"
                            } else {
                                panel.config.orca_dispersion.label()
                            })
                            .show_ui(ui, |ui| {
                                for value in orca_method::Dispersion::ALL {
                                    ui.selectable_value(
                                        &mut panel.config.orca_dispersion,
                                        value,
                                        value.label(),
                                    );
                                }
                            });
                    })
                    .response
                    .on_disabled_hover_text(
                        "This functional carries its own dispersion correction.",
                    );
                });
            }
        }
        if panel.needs_basis() {
            let f12 = panel.method.is_some_and(|method| method.is_f12());
            picker(
                ui,
                "Basis set",
                "modern_qc_basis",
                &mut panel.config.basis,
                &basis_choices(panel.program, f12),
                &mut state.basis_search,
                !f12,
                !running,
            );
            if panel.program == QcProgram::Orca {
                let auxiliary = panel
                    .method
                    .map(|method| {
                        orca_run::basis_keywords(
                            method,
                            &panel.config.functional,
                            &panel.config.basis,
                        )
                    })
                    .unwrap_or_default();
                if auxiliary.len() > 1 {
                    let text = format!(
                        "Fitting basis added automatically: {}",
                        auxiliary[1..].join(", ")
                    );
                    ui.add(egui::Label::new(egui::RichText::new(&text).small().weak()).truncate())
                        .on_hover_text(text);
                }
            }
        }
        if panel.method.is_some_and(|method| method.is_expensive()) {
            ui.label(
                egui::RichText::new("Computationally demanding method")
                    .small()
                    .color(WARNING),
            );
        }
    });
}

fn configuration(
    ui: &mut egui::Ui,
    state: &mut Presentation,
    panel: &mut QcPanelState,
    opt_panel: &mut XtbPanelState,
    running: bool,
) {
    let response = egui::CollapsingHeader::new(format!("Configure {}", panel.program.label()))
        .id_salt("modern_qc_configuration")
        .open(Some(state.configure))
        .show(ui, |ui| {
            program_path_row(ui, panel, opt_panel, running);
            if panel.program == QcProgram::StdaXtb { spectrum_controls::generator_row(ui, state, running); }
            if panel.program.python_module().is_some() {
                python_environment_row(ui, panel.program, running);
            } else if !panel.program.needs_binary_path() {
                ui.small("Built into Beavyr; no external executable is needed.");
            }
            if panel.program.needs_binary_path()
                && ui
                    .add_enabled(!running, egui::Button::new("Check again"))
                    .clicked_once()
            {
                state.binary_check = None;
            }
        });
    if response.header_response.clicked_once() {
        state.configure = !state.configure;
    }
}

fn resources_row(ui: &mut egui::Ui, panel: &mut QcPanelState, running: bool) {
    ui.add_enabled_ui(!running, |ui| {
        ui.horizontal(|ui| {
            ui.label("CPU cores");
            ui.add(
                egui::DragValue::new(&mut panel.config.nproc)
                    .range(1..=4)
                    .speed(1.0),
            );
            ui.label("Memory (MB)");
            let memory = ui.add(
                egui::DragValue::new(&mut panel.config.memory_mb)
                    .range(256..=1_048_576)
                    .speed(64.0),
            );
            if panel.program == QcProgram::Orca {
                memory.on_hover_text(format!(
                    "ORCA receives {} MB per core",
                    (panel.config.memory_mb / panel.config.nproc).max(256)
                ));
            }
        });
    });
}

fn optional_settings(ui: &mut egui::Ui, panel: &mut QcPanelState, atoms: &[String], running: bool) {
    let orbitals = panel.program != QcProgram::So3lr && !spectrum_controls::active(panel)
        && !matches!(panel.job, JobType::Scan | JobType::Mecp);
    let correlated = job::correlated::correlated_electrons_choice(panel.program, panel.method);
    ui.horizontal(|ui| {
        tolerance_window::button(ui, panel, running);
    });
    if orbitals || correlated {
        egui::CollapsingHeader::new("Advanced")
            .id_salt("modern_qc_advanced")
            .show(ui, |ui| {
                ui.add_enabled_ui(!running, |ui| {
                    if orbitals {
                        ui.checkbox(&mut panel.wavefunction, "Write orbitals")
                            .on_hover_text("Write a Molden file, load it into Surface Tools, and offer it to save.");
                    }
                    if correlated {
                        correlated_electrons_row(ui, panel, atoms);
                    }
                });
            });
    }
    if panel.program == QcProgram::Orca {
        ui.label("Extra keywords");
        ui.add_enabled(
            !running,
            egui::TextEdit::singleline(&mut panel.config.orca_extra)
                .desired_width(f32::INFINITY)
                .hint_text("e.g. TightSCF CPCM(water)"),
        );
    }
}

/// Number of correlated electrons; unset keeps the program's frozen core.
fn correlated_electrons_row(ui: &mut egui::Ui, panel: &mut QcPanelState, atoms: &[String]) {
    let total = job::correlated::total_electrons(atoms, panel.charge).unwrap_or(0).max(0) as u32;
    ui.horizontal_wrapped(|ui| {
        let mut custom = panel.config.correlated_electrons.is_some();
        if ui
            .checkbox(&mut custom, "Correlated electrons")
            .on_hover_text("Unchecked: the program's default frozen core. Checked: correlate exactly this many electrons (the rest are frozen as core). All electrons = no frozen core; needs a core-correlation basis such as cc-pwCVXZ.")
            .changed()
        {
            panel.config.correlated_electrons = custom.then_some(total);
        }
        match &mut panel.config.correlated_electrons {
            Some(n) => {
                ui.add(egui::DragValue::new(n).range(1..=total.max(1)).speed(2.0));
                ui.label(format!("of {total}"));
                if ui.small_button("All").clicked_once() {
                    *n = total;
                }
            }
            None => {
                ui.label(egui::RichText::new("frozen core (program default)").weak());
            }
        }
    });
    if let Err(e) = job::correlated::frozen_electrons(panel.config.correlated_electrons, atoms, panel.charge, panel.multiplicity) {
        ui.colored_label(WARNING, e);
    }
}

fn start_label(job: JobType) -> &'static str {
    match job {
        JobType::SinglePoint => "Calculate energy",
        JobType::Scan => "Run scan",
        JobType::Mecp => "Find crossing point",
        JobType::Gradient => "Calculate gradient",
        JobType::Hessian => "Calculate Hessian",
        JobType::Optimize => "Start optimization",
        JobType::Frequencies => "Calculate frequencies",
        JobType::OptimizeThenFrequencies => "Optimize + calculate frequencies",
        JobType::TransitionState => "Start transition-state search",
        JobType::Irc => "Start IRC calculation",
        JobType::TdDft => "Calculate excited states",
    }
}

fn blocking_reason(panel: &QcPanelState, mol: &Molecule, code: &CodeStatus) -> Option<String> {
    if mol.atoms.is_empty() {
        return Some("Load or build a molecule first".into());
    }
    if let Err(error) = validate_electronic_state(mol, panel.charge, panel.multiplicity) {
        return Some(error.to_string());
    }
    if !code.ready {
        return Some(code.detail.clone());
    }
    if let Some(reason) = job_problem(panel, panel.job) {
        return Some(reason.into());
    }
    if panel.program == QcProgram::So3lr {
        let settings = &panel.config.so3lr;
        if let Err(error) = settings.model.validate(&mol.atoms) {
            return Some(error);
        }
        if matches!(panel.job, JobType::Optimize | JobType::OptimizeThenFrequencies)
            && panel.config.search.driver == job::search::Driver::Native
        {
            if let Err(error) = settings.validate_fire() {
                return Some(error);
            }
        }
    }
    if job::search::active(panel.job) {
        if let Some(error) = job::search::method_problem(panel.program, panel.method, panel.job, &panel.config.search) { return Some(error.into()); }
        if job::search::local(panel.program, panel.job, &panel.config.search) || (panel.program == QcProgram::Behemoth && panel.job == JobType::TransitionState) {
            if let Err(error) = job::search::validate(&panel.config.search, panel.job, &mol.atoms) { return Some(error); }
        }
    }
    if panel.job == JobType::Mecp {
        if let Err(error) = job::mecp::validate(panel.program, panel.method, &panel.config.mecp, mol, panel.charge, panel.multiplicity) { return Some(error); }
    }
    if panel.job == JobType::Scan {
        if let Some(reason) = job::scan::driver_problem(panel.program, panel.method, &panel.config.scan) { return Some(reason.into()); }
        if let Some(reason) = job::scan::method_problem(panel.program, panel.method, panel.config.scan.mode) { return Some(reason.into()); }
        if let Err(error) = panel.config.scan.prepare(&mol.atoms) { return Some(error); }
    }
    if spectrum_controls::active(panel) {
        if let Err(error) = crate::qchem_panel::run::spectrum_job::validate(panel.program, panel.excited, &panel.config, panel.multiplicity, &mol.atoms) { return Some(error); }
        if panel.program == QcProgram::StdaXtb {
            let path = crate::qchem_panel::run::spectrum_job::generator_path();
            if let Err(error) = resolve_program_executable(QcProgram::StdaXtb, &path) { return Some(format!("Set xtb4stda path in Configure: {error}")); }
        }
        return None;
    }
    if !(panel.has_input_file() && panel.advanced) {
        if !job::methods_for(panel.program).is_empty()
            && !panel
                .method
                .is_some_and(|method| job::methods_for(panel.program).contains(&method))
        {
            return Some("Choose a method supported by this code".into());
        }
        if let Some(method) = panel.method {
            if let Err(error) = job::correlated::validate_active_space(method, &panel.config.active_space,
                &mol.atoms, panel.charge, panel.multiplicity) { return Some(error); }
        }
    }
    if panel.program == QcProgram::Orca && job::correlated::correlated_electrons_choice(panel.program, panel.method) {
        if let Err(error) = job::correlated::frozen_electrons(panel.config.correlated_electrons, &mol.atoms, panel.charge, panel.multiplicity) {
            return Some(error);
        }
    }
    if panel.program == QcProgram::Mrcc {
        if let Err(error) = crate::qchem_interfaces::mrcc::validate(panel.job, panel.method.unwrap_or(QcMethod::Hf), panel.charge, panel.multiplicity, &panel.config, &mol.atoms) {return Some(error);}
        if panel.advanced && panel.has_input_file() {
            let xyz:Vec<f64>=mol.pos.iter().flat_map(|p|[p.x as f64,p.y as f64,p.z as f64]).collect();
            if let Err(error)=crate::qchem_interfaces::mrcc::validate_custom(&panel.generated_input(&mol.atoms,&xyz),&panel.advanced_text){return Some(error);}
        }
    }
    if panel.has_input_file() && panel.advanced && panel.advanced_text.trim().is_empty() {
        return Some("The custom input is empty".into());
    }
    None
}

fn footer(
    ui: &mut egui::Ui,
    panel: &mut QcPanelState,
    task: &mut QcRunTask,
    opt_panel: &XtbPanelState,
    mol: &mut Molecule,
    code: &CodeStatus,
) {
    ui.separator();
    input_editor::entry(ui, panel, mol, task.is_running());
    let summary = if spectrum_controls::active(panel) {
        if panel.program == QcProgram::StdaXtb { "sTDA-xTB (Grimme)".to_owned() } else { panel.excited.spectrum_method.label().to_owned() }
    } else if panel.has_input_file() && panel.advanced {
        "Custom input is used exactly as written".to_owned()
    } else {
        panel.summary_line()
    };
    ui.add(
        egui::Label::new(egui::RichText::new(&summary).small().color(
            if panel.has_input_file() && panel.advanced {
                WARNING
            } else {
                ACCENT
            },
        ))
        .truncate(),
    )
    .on_hover_text(summary);
    let running = task.is_running();
    ui.horizontal_wrapped(|ui| {
        if ui.add_enabled(task.live_output.root.is_some(), egui::Button::new("Live output…")).clicked_once() {
            task.live_output.open = true;
        }
        super::super::calculation_export::button(ui, task.live_output.root.as_deref(), !running);
    });
    let reason = input_editor::program_mismatch(ui.ctx(), panel)
        .or_else(|| blocking_reason(panel, mol, code));
    let status = if running {
        format!(
            "Running · {}",
            task.elapsed()
                .map(crate::qchem_interfaces::xtb_optimize::format_elapsed)
                .unwrap_or_default()
        )
    } else if let Some(reason) = &reason {
        reason.clone()
    } else if task.last_is_error {
        format!(
            "Last run failed: {}",
            task.last_message
                .as_deref()
                .unwrap_or("See the calculation output")
        )
    } else if let Some(message) = &task.last_message {
        message.clone()
    } else {
        "Ready to run".to_owned()
    };
    ui.add(
        egui::Label::new(egui::RichText::new(&status).small().color(
            if reason.is_some() || task.last_is_error {
                ERROR
            } else {
                ui.visuals().text_color()
            },
        ))
        .truncate(),
    )
    .on_hover_text(&status);
    if running {
        ui.horizontal(|ui| {
            ui.spinner();
            ui.label("Calculation running");
            if ui.button("Cancel calculation").clicked_once() {
                task.cancel();
            }
        });
    } else {
        let response = ui.add_enabled(
            reason.is_none(),
            egui::Button::new(
                egui::RichText::new(start_label(panel.job)).color(egui::Color32::WHITE),
            )
            .fill(egui::Color32::from_rgb(38, 96, 159))
            .min_size([ui.available_width(), 36.0].into()),
        );
        if let Some(reason) = &reason {
            response.clone().on_disabled_hover_text(reason);
        }
        if response.clicked_once() {
            start_run(ui.ctx(), panel, task, opt_panel, mol);
        }
    }
    if task.last.as_ref().is_some_and(|result| result.job != JobType::Scan) {
        if ui
            .button(if panel.summary_open {
                "Hide results"
            } else {
                "View results ↗"
            })
            .clicked_once()
        {
            panel.summary_open = !panel.summary_open;
        }
    }
}

fn contents(
    ui: &mut egui::Ui,
    panel: &mut QcPanelState,
    task: &mut QcRunTask,
    opt_panel: &mut XtbPanelState,
    mol: &mut Molecule,
) -> bool {
    let mut state = presentation(ui.ctx());
    let mut close = false;
    ui.scope(|ui| {
        style(ui);
        close = header(ui, &mut state, panel, task.is_running());
        if panel.program == QcProgram::StdaXtb { panel.job = JobType::TdDft; }
        let code = code_status(&mut state, panel, opt_panel);
        if let Some(module) = panel.program.python_module() {
            crate::qchem_interfaces::python_env::notify_missing(
                ui.ctx(), &crate::qchem_interfaces::python_env::cached(module),
            );
        }
        let mut status = |ui: &mut egui::Ui| {
            let response = ui
                .add(
                    egui::Button::new(
                        egui::RichText::new(code.label)
                            .small()
                            .color(if code.ready { ACCENT } else { WARNING }),
                    )
                    .small(),
                )
                .on_hover_text(&code.detail);
            if response.clicked_once() {
                state.configure = true;
            }
        };
        if panel.program == QcProgram::So3lr {
            ui.horizontal_wrapped(|ui| {
                status(ui);
                ui.label("CPU cores");
                ui.add_enabled(
                    !task.is_running(),
                    egui::DragValue::new(&mut panel.config.nproc).range(1..=4),
                );
                ui.small("float64").on_hover_text("Isolated molecule, double precision");
            });
        } else {
            status(ui);
        }
        electronic_state_row(ui, panel, mol, task.is_running());
        if panel.program != QcProgram::So3lr {
            resources_row(ui, panel, task.is_running());
        }
        if panel.has_input_file() && panel.advanced {
            ui.label(
                egui::RichText::new(
                    "Custom input active · settings and geometry do not update its text",
                )
                .small()
                .color(WARNING),
            );
        }
        let remaining = ui.available_rect_before_wrap();
        let footer_height = 150.0
            + if panel.has_input_file() { 38.0 } else { 0.0 }
            + if task.last.as_ref().is_some_and(|result| result.job != JobType::Scan) { 38.0 } else { 0.0 };
        let body_bottom = (remaining.bottom() - footer_height - 8.0).max(remaining.top() + 70.0);
        let body_rect =
            egui::Rect::from_min_max(remaining.min, egui::pos2(remaining.right(), body_bottom));
        let footer_rect = egui::Rect::from_min_max(
            egui::pos2(remaining.left(), body_bottom + 8.0),
            egui::pos2(
                remaining.right(),
                (body_bottom + footer_height + 8.0).max(remaining.bottom()),
            ),
        );
        let mut body = ui.new_child(
            egui::UiBuilder::new()
                .id_salt("modern_qc_body")
                .max_rect(body_rect),
        );
        egui::ScrollArea::vertical()
            .id_salt("modern_qc_scroll")
            .auto_shrink([false, false])
            .max_height(body_rect.height())
            .show(&mut body, |ui| {
                if state.configure {
                    configuration(ui, &mut state, panel, opt_panel, task.is_running());
                }
                job_choices(ui, panel, task.is_running());
                theory_card(ui, &mut state, panel, task.is_running());
                if panel.job == JobType::Scan {
                    super::super::scan_controls::settings(ui, panel, mol, task);
                }
                if panel.job == JobType::Mecp { super::super::mecp_controls::settings(ui, panel, task); }
                if job::search::active(panel.job) { super::super::geometry_search_controls::settings(ui, panel, task); }
                optional_settings(ui, panel, &mol.atoms, task.is_running());
                super::super::scan_results::reopen_button(ui, task);
                if panel.show_warnings {
                    if let Ok((_, warnings)) =
                        validate_electronic_state(mol, panel.charge, panel.multiplicity)
                    {
                        if !warnings.is_empty() {
                            ui.small(crate::qchem_interfaces::valence::BONDING_WARNING);
                        }
                    }
                }
            });
        // A path or Python check may have changed inside Configure this frame.
        let code = code_status(&mut state, panel, opt_panel);
        let mut footer_ui = ui.new_child(
            egui::UiBuilder::new()
                .id_salt("modern_qc_footer")
                .max_rect(footer_rect),
        );
        footer(&mut footer_ui, panel, task, opt_panel, mol, &code);
        ui.allocate_rect(remaining, egui::Sense::hover());
    });
    store(ui.ctx(), state);
    close
}

#[cfg(test)]
#[path = "modern_ui_tests.rs"]
mod tests;
