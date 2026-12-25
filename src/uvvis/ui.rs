//! The UV-Vis tool's panel and its absorption-spectrum window.

use crate::ui_style::ResponseExt;

#[path = "table_energy.rs"]
mod table_energy;
use table_energy::EnergyUnit;
use bevy_egui::egui;

use super::excited_state::{spectrum_functionals, visible_fields, ExcitedStateMethod};
use super::run::SpectrumTask;
use super::types::{ExcitedState, TddftResult};
use super::{SpectrumUnit, UvVisState};
use crate::molecule::Molecule;
use crate::qchem_interfaces::method::{basis_label, is_blocked, Severity, BASIS_GROUPS};
use crate::qchem_interfaces::xtb_optimize::format_elapsed;
use crate::spectrum::broadening::{format_spectrum_export, BroadeningKind};
use crate::spectrum::plot::{draw_spectrum, SpectrumAxis};

/// The "Run Calculation" block: pick a method, say how many roots, and run.
///
/// Closed by default, matching the frequency panel's own run block -- the tool
/// is as often used to look at a spectrum already in hand as to compute one --
/// but forced open while a run is in flight, so Cancel cannot end up hidden
/// behind a collapsed header.
fn run_block(
    ui: &mut egui::Ui,
    state: &mut UvVisState,
    task: &mut SpectrumTask,
    mol: &mut Molecule,
    behemoth_path: &str,
    animating: bool,
) {
    let running = task.is_running();
    if !running {
        state.reference.nproc = state.reference.nproc.clamp(1, 4);
    }
    ui.horizontal_wrapped(|ui| {
        // A fixed label, not a dropdown: Behemoth is the only program
        // Beavyr can run an excited-state calculation with, and a
        // dropdown of one would misrepresent the choice available.
        ui.label("Program");
        ui.label(egui::RichText::new("Behemoth").strong());
        ui.weak("\u{2014} configured in Quantum Chemistry");
    });
    if behemoth_path.trim().is_empty() {
        ui.colored_label(
            egui::Color32::from_rgb(210, 160, 40),
            "No Behemoth path set. Set it in the Quantum Chemistry panel.",
        );
    }

    ui.horizontal_wrapped(|ui| {
        ui.label("Method");
        ui.add_enabled_ui(!running, |ui| {
            egui::ComboBox::from_id_salt("uvvis_method")
                .selected_text(state.run_config.method.label())
                .show_ui(ui, |ui| {
                    for method in ExcitedStateMethod::ALL {
                        ui.selectable_value(&mut state.run_config.method, method, method.label());
                    }
                });
        });
    });
    ui.weak(state.run_config.method.description());

    let fields = visible_fields(&state.run_config);

    if fields.xtb4stda_path {
        ui.horizontal_wrapped(|ui| {
            ui.label("xtb4stda");
            ui.add_enabled(
                !running,
                egui::TextEdit::singleline(&mut state.run_config.xtb4stda_path)
                    .desired_width(200.0)
                    .hint_text("xtb4stda"),
            );
            if ui
                .add_enabled(!running, egui::Button::new("Browse\u{2026}"))
                .clicked_once()
            {
                if let Some(path) = crate::recent_dir::pick_file(crate::recent_dir::open()) {
                    state.run_config.xtb4stda_path = path.display().to_string();
                }
            }
        });
    }

    if fields.functional {
        ui.horizontal_wrapped(|ui| {
            ui.label("Functional");
            ui.add_enabled_ui(!running, |ui| {
                let selected = spectrum_functionals()
                    .iter()
                    .find(|f| f.cli.eq_ignore_ascii_case(&state.reference.functional))
                    .map(|f| f.label.to_string())
                    .unwrap_or_else(|| state.reference.functional.clone());
                egui::ComboBox::from_id_salt("uvvis_functional")
                    .selected_text(selected)
                    .show_ui(ui, |ui| {
                        // Hybrids only: the engine refuses a
                        // functional with no exact exchange.
                        for entry in spectrum_functionals() {
                            let mut chosen = state.reference.functional.clone();
                            if ui
                                .selectable_value(&mut chosen, entry.cli.to_string(), entry.label)
                                .clicked_once()
                            {
                                state.reference.functional = entry.cli.to_string();
                            }
                        }
                    });
            });
        });
    }

    if fields.basis {
        ui.horizontal_wrapped(|ui| {
            ui.label("Basis set");
            ui.add_enabled_ui(!running, |ui| {
                egui::ComboBox::from_id_salt("uvvis_basis")
                    .selected_text(basis_label(&state.reference.basis))
                    .show_ui(ui, |ui| {
                        for (i, group) in BASIS_GROUPS.iter().enumerate() {
                            if i > 0 {
                                ui.separator();
                            }
                            ui.weak(group.name);
                            for (label, cli) in group.sets {
                                let mut chosen = state.reference.basis.clone();
                                if ui
                                    .selectable_value(&mut chosen, cli.to_string(), *label)
                                    .clicked_once()
                                {
                                    state.reference.basis = cli.to_string();
                                }
                            }
                        }
                    });
            });
        });
    }

    ui.horizontal_wrapped(|ui| {
        ui.label("Roots");
        ui.add_enabled(
            !running,
            egui::DragValue::new(&mut state.run_config.roots).range(1..=200),
        );
        ui.label("Energy window (eV)");
        ui.add_enabled(
            !running,
            egui::DragValue::new(&mut state.run_config.emax_ev)
                .speed(0.5)
                .range(1.0..=100.0),
        );
        if fields.tda {
            ui.add_enabled(
                !running,
                egui::Checkbox::new(&mut state.run_config.tda, "Tamm-Dancoff (TDA)"),
            );
        }
    });

    ui.horizontal_wrapped(|ui| {
        ui.label("Charge");
        ui.add_enabled(
            !running,
            egui::DragValue::new(&mut state.charge).range(-10..=10),
        );
        ui.label("Multiplicity");
        ui.add_enabled(
            !running,
            egui::DragValue::new(&mut state.multiplicity).range(1..=10),
        );
    });

    ui.horizontal_wrapped(|ui| {
        ui.label("Memory (MB)");
        ui.add_enabled(
            !running,
            egui::DragValue::new(&mut state.reference.memory_mb)
                .speed(64.0)
                .range(64..=1_048_576),
        );
        ui.label("CPU cores");
        ui.add_enabled(
            !running,
            egui::DragValue::new(&mut state.reference.nproc).range(1..=4),
        );
    });

    let issues = super::excited_state::validate(
        &state.run_config,
        &state.reference,
        state.multiplicity,
        &mol.atoms,
    );
    for issue in &issues {
        match issue.severity {
            Severity::Block => {
                ui.colored_label(
                    egui::Color32::from_rgb(230, 120, 90),
                    format!("\u{26a0} {}", issue.message),
                );
            }
            Severity::Note => {
                ui.weak(&issue.message);
            }
        }
    }
    let blocked = is_blocked(&issues);

    if animating {
        ui.weak("Playback is running \u{2014} stop it to run a calculation.");
    }

    ui.horizontal_wrapped(|ui| {
        let can_run = !running
            && !mol.atoms.is_empty()
            && !animating
            && !blocked
            && !behemoth_path.trim().is_empty();
        let button = ui.add_enabled(can_run, crate::ui_style::primary("Calculate spectrum"));
        if mol.atoms.is_empty() {
            button
                .clone()
                .on_disabled_hover_text("There is no structure on screen.");
        } else if animating {
            button.clone().on_disabled_hover_text(
                "Stop the animation first: the structure on screen is a frame of it.",
            );
        } else if blocked {
            button.clone().on_disabled_hover_text("See the note above.");
        }
        if button.clicked_once() {
            if let Err(error) = crate::calculation_geometry::prepare_display(ui.ctx(), mol) {
                task.last_message = Some(error);
                task.last_is_error = true;
                return;
            }
            task.start(
                std::path::Path::new(behemoth_path.trim()),
                &mol.atoms,
                &mol.pos,
                state.charge,
                state.multiplicity,
                &state.run_config,
                &state.reference,
            );
        }
        if running {
            if ui.button("Cancel").clicked_once() {
                task.cancel();
            }
            let elapsed = task.elapsed().unwrap_or_default();
            ui.weak(format!("Running\u{2026} {}", format_elapsed(elapsed)));
        }
    });

    if let Some(message) = &task.last_message {
        let color = if task.last_is_error {
            egui::Color32::from_rgb(220, 80, 80)
        } else {
            egui::Color32::from_rgb(80, 180, 100)
        };
        ui.colored_label(color, message);
    }
}

/// Draws the UV-Vis section: run a spectrum, or load one from an existing
/// TD-DFT output, list the roots with the orbital excitations behind each, and
/// open the spectrum plot.
///
/// Note the asymmetry, which the labels have to make plain: a *loaded* file
/// can be full TD-DFT, because ORCA computes it. A spectrum run from here
/// cannot be, because the only excited-state engine Behemoth exposes on its
/// command line is the simplified one.
pub fn uvvis_panel(
    ui: &mut egui::Ui,
    state: &mut UvVisState,
    task: &mut SpectrumTask,
    mol: &mut Molecule,
    behemoth_path: &str,
    animating: bool,
    orbitals: &mut crate::orbitals::OrbitalState,
) {
    ui.scope(|ui| {
        crate::ui_style::modern(ui);
        panel_body(ui, state, task, mol, behemoth_path, animating, orbitals);
    });
}

fn panel_body(
    ui: &mut egui::Ui,
    state: &mut UvVisState,
    task: &mut SpectrumTask,
    mol: &mut Molecule,
    behemoth_path: &str,
    animating: bool,
    orbitals: &mut crate::orbitals::OrbitalState,
) {
    crate::ui_style::group(ui, "Spectrum data", |ui| {
        ui.horizontal_wrapped(|ui| {
            if ui
                .add(crate::ui_style::primary("Load output…"))
                .clicked_once()
            {
                load_from_dialog(state);
            }
            if state.result.is_some() && ui.button("Clear").clicked_once() {
                state.result = None;
                state.orbital_link = Default::default();
                state.load_error = None;
                state.expanded_root = None;
                state.spectrum_window_open = false;
            }
        });
        if ui.button("Vibronic analysis").clicked_once() {
            crate::vibronic::ui::open(ui.ctx());
        }
        ui.small("Existing ORCA TD-DFT output, including full TD-DFT, is supported.");
    });
    crate::ui_style::card(ui).show(ui, |ui| {
        ui.set_min_width(ui.available_width().max(0.0));
        egui::CollapsingHeader::new(egui::RichText::new("Calculate spectrum").strong())
            .default_open(false)
            .open(task.is_running().then_some(true))
            .show(ui, |ui| {
                run_block(ui, state, task, mol, behemoth_path, animating)
            });
    });

    if let Some(err) = &state.load_error {
        ui.add_space(4.0);
        ui.colored_label(egui::Color32::from_rgb(200, 80, 80), err);
    }

    // egui closures capture `state` mutably, so the read-only view of the
    // parsed result and the fields the controls write are split apart by
    // field here rather than borrowed through `state` as a whole.
    let UvVisState {
        result,
        expanded_root,
        spectrum_window_open,
        orbital_link,
        ..
    } = &mut *state;
    let Some(result) = result.as_ref() else {
        return;
    };

    crate::ui_style::group(ui, "Calculation result", |ui| {
        if let Some(name) = result.source.file_name() {
            ui.label(
                egui::RichText::new(name.to_string_lossy().to_string())
                    .strong()
                    .monospace(),
            )
            .on_hover_text(result.source.display().to_string());
        }
        ui.label(format!(
            "{} \u{2022} {} \u{2022} {} root{}",
            result.program,
            result.method,
            result.states.len(),
            if result.states.len() == 1 { "" } else { "s" }
        ));
        if result.unrestricted {
            match result.ground_state_s2 {
                Some(s2) => ui.label(format!(
                    "Unrestricted reference, ground-state <S^2> = {s2:.4}"
                )),
                None => ui.label("Unrestricted reference"),
            };
        }
        for note in &result.notes {
            ui.colored_label(egui::Color32::from_rgb(190, 150, 60), note);
        }
    });
    let has_intensities = result.has_intensities();
    ui.add_space(6.0);
    ui.horizontal(|ui| {
        let label = if *spectrum_window_open {
            "Hide Absorption Spectrum"
        } else {
            "Show Absorption Spectrum"
        };
        ui.add_enabled_ui(has_intensities, |ui| {
            if ui.add(crate::ui_style::primary(label)).clicked_once() {
                *spectrum_window_open = !*spectrum_window_open;
            }
        });
        ui.add_space(56.0);
        table_energy::switcher(ui);
    });
    if !has_intensities {
        ui.weak("(no oscillator strengths in this file)");
    }

    ui.add_space(6.0);
    ui.label(egui::RichText::new("Click a root to see the orbital excitations behind it.").weak());
    ui.add_space(2.0);
    orbital_link.controls(ui, orbitals);
    state_table(ui, result, expanded_root, orbital_link, orbitals);

    // The spectrum lives in its own window, opened from this panel -- the
    // same arrangement the IR spectrum uses.
    let ctx = ui.ctx().clone();
    uvvis_spectrum_window(&ctx, state);
}

fn load_from_dialog(state: &mut UvVisState) {
    let Some(path) = crate::recent_dir::pick_file(
        crate::recent_dir::open()
            .add_filter("Output file", &["out", "log", "dat", "txt"])
            .add_filter("All files", &["*"]),
    ) else {
        return;
    };
    load_tddft_from_path(&path, state);
}

/// Read excited states from an output file we already have the path to.
///
/// Shared by the dialog button and by a filename given on the command line.
/// Returns whether it worked; on failure `state.load_error` says why.
pub(crate) fn load_tddft_from_path(path: &std::path::Path, state: &mut UvVisState) -> bool {
    match std::fs::read_to_string(path) {
        Ok(text) => match super::detect_and_parse(&text, path) {
            Ok(result) => {
                state.orbital_link = Default::default();
                state.result = Some(result);
                state.load_error = None;
                state.expanded_root = None;
                true
            }
            Err(err) => {
                state.load_error = Some(format!("{}: {err}", path.display()));
                false
            }
        },
        Err(err) => {
            state.load_error = Some(format!("cannot read {}: {err}", path.display()));
            false
        }
    }
}

/// The root list.
///
/// Laid out as fixed-width monospace rows rather than an `egui::Grid`: a grid
/// sizes each column to its own contents and then *wraps* anything wider,
/// which split every "orbital pair + percentage" line in two. One preformatted
/// string per row cannot wrap, so a contribution and its percentage always
/// stay on the same line, and the columns line up by construction.
///
/// `<S^2>` and `Mult` appear only for an unrestricted reference -- an empty
/// column for a closed-shell run is just noise.
fn state_table(
    ui: &mut egui::Ui,
    result: &TddftResult,
    expanded: &mut Option<usize>,
    link: &mut super::orbital_link::OrbitalLink,
    orbitals: &mut crate::orbitals::OrbitalState,
) {
    let show_spin = result.unrestricted;
    let unit = table_energy::selected(ui.ctx());
    egui::ScrollArea::both()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.add(
                egui::Label::new(
                    egui::RichText::new(header_text(show_spin, unit))
                        .monospace()
                        .strong(),
                )
                .wrap_mode(egui::TextWrapMode::Extend),
            );
            ui.separator();
            for st in &result.states {
                state_row(ui, st, show_spin, expanded, result, link, orbitals);
            }
        });
}

/// Column headings, spaced to match `state_row_text`.
fn header_text(show_spin: bool, unit: EnergyUnit) -> String {
    let mut text = format!("  {:>3}  {:>8}  {:>8}  {:>10}", "#", unit.header(), "nm", "f");
    if show_spin {
        text.push_str(&format!("  {:>8}  {:>4}", "<S^2>", "Mult"));
    }
    text
}

/// One row of the list, preformatted so every column lands at the same
/// character offset on every row.
fn state_row_text(st: &ExcitedState, show_spin: bool, is_open: bool, unit: EnergyUnit) -> String {
    let marker = if is_open { "\u{25be}" } else { "\u{25b8}" };
    let fosc = match st.oscillator_strength {
        Some(f) => format!("{f:>10.6}"),
        None => format!("{:>10}", "--"),
    };
    let mut text = format!(
        "{marker} {:>3}  {}  {:>8.1}  {fosc}",
        st.root, unit.value(st), st.wavelength_nm
    );
    if show_spin {
        match st.s2 {
            Some(s2) => text.push_str(&format!("  {s2:>8.4}")),
            None => text.push_str(&format!("  {:>8}", "--")),
        }
        match st.multiplicity {
            Some(m) => text.push_str(&format!("  {m:>4}")),
            None => text.push_str(&format!("  {:>4}", "--")),
        }
    }
    text
}

fn state_row(
    ui: &mut egui::Ui,
    st: &ExcitedState,
    show_spin: bool,
    expanded: &mut Option<usize>,
    result: &TddftResult,
    link: &mut super::orbital_link::OrbitalLink,
    orbitals: &mut crate::orbitals::OrbitalState,
) {
    let is_open = *expanded == Some(st.root);
    let row = ui.add(
        egui::Button::new(egui::RichText::new(state_row_text(st, show_spin, is_open, table_energy::selected(ui.ctx()))).monospace())
            .frame(false)
            .selected(is_open)
            .wrap_mode(egui::TextWrapMode::Extend),
    );
    if row.clicked_once() {
        *expanded = if is_open { None } else { Some(st.root) };
    }
    if !is_open {
        return;
    }
    if st.excitations.is_empty() {
        ui.weak("      No excitations printed above the program's threshold.");
        return;
    }
    // The lines are the same shape whichever program produced them, which is
    // the point: a spectrum Beavyr ran reads exactly like one it loaded.
    // Where the program also named the orbitals -- Behemoth gives each a
    // HOMO/LUMO-relative name and a bracketed character -- the name goes in a
    // tooltip, so the extra information is kept without the column layout
    // differing between programs.
    for excitation in st.excitations_by_weight() {
        link.contribution(ui, result, excitation, orbitals);
    }
}

/// One line per contribution: the orbital pair and its percentage, nothing
/// else, indented to sit under the root it belongs to. Padded to a common
/// width so the arrows and the percentages each form a column.
#[cfg(test)]
fn excitation_lines(st: &ExcitedState) -> Vec<String> {
    let ranked = st.excitations_by_weight();
    let widest = ranked.iter().map(|e| e.label().len()).max().unwrap_or(0);
    ranked
        .iter()
        .map(|e| format!("      {:<widest$}   {:>5.1} %", e.label(), e.percent()))
        .collect()
}

/// The absorption-spectrum window: the same controls as the IR spectrum, plus
/// a choice of wavelength or energy axis.
pub fn uvvis_spectrum_window(ctx: &egui::Context, state: &mut UvVisState) {
    if !state.spectrum_window_open {
        return;
    }
    if state.result.is_none() {
        state.spectrum_window_open = false;
        return;
    }
    let UvVisState {
        result,
        spectrum_window_open,
        unit,
        broadening,
        width_nm,
        width_ev,
        ..
    } = &mut *state;
    let result = result.as_ref().expect("checked just above");
    let mut open = *spectrum_window_open;
    egui::Window::new("UV-Vis Absorption Spectrum")
        .frame(crate::ui_style::window_frame(ctx))
        .open(&mut open)
        .resizable(true)
        .default_size([560.0, 360.0])
        .show(ctx, |ui| {
            crate::ui_style::modern(ui);
            ui.horizontal_wrapped(|ui| {
                ui.label("Line shape");
                for kind in BroadeningKind::ALL {
                    ui.selectable_value(broadening, kind, kind.label());
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.label("Axis");
                ui.selectable_value(unit, SpectrumUnit::Nanometres, "nm");
                ui.selectable_value(unit, SpectrumUnit::ElectronVolts, "eV");
                ui.separator();
                // A stick spectrum has no width -- it is drawn (and exported)
                // at the exact predicted positions.
                let sticks = broadening.is_sticks();
                let chosen = *unit;
                // Each axis keeps its own width, so changing units preserves
                // the user's settings in both nm and eV.
                let (range, speed) = match chosen {
                    SpectrumUnit::Nanometres => (0.5..=200.0, 0.5),
                    SpectrumUnit::ElectronVolts => (0.005..=2.0, 0.01),
                };
                let width = chosen.width_of_mut(width_nm, width_ev);
                ui.add_enabled_ui(!sticks, |ui| {
                    ui.label(format!("Width ({})", chosen.label()));
                    ui.add(egui::DragValue::new(width).range(range).speed(speed));
                });
            });
            ui.weak(
                "Visualization only: broadened y values are peak heights, not area-normalized \
                 densities; sticks are raw oscillator-strength weights. No nm/eV density Jacobian \
                 is applied.",
            );

            let chosen = *unit;
            let current_width = chosen.width_of(*width_nm, *width_ev);
            let peaks = match chosen {
                SpectrumUnit::Nanometres => result.peaks_nm(),
                SpectrumUnit::ElectronVolts => result.peaks_ev(),
            };
            if peaks.is_empty() {
                ui.weak("This file has no oscillator strengths to plot.");
                return;
            }
            let states = result.states_with_intensity();
            let (x_min, x_max) = match axis_range(&peaks, chosen) {
                Ok(range) => range,
                Err(error) => {
                    ui.colored_label(egui::Color32::from_rgb(220, 80, 80), error);
                    return;
                }
            };

            if ui.button("Export .dat\u{2026}").clicked_once() {
                export_dialog(*broadening, chosen, current_width, &peaks, x_min, x_max);
            }

            let axis = SpectrumAxis {
                x_min,
                x_max,
                tick_step: None,
                tick_decimals: chosen.tick_decimals(),
                title: chosen.axis_title(),
            };
            draw_spectrum(ui, &peaks, *broadening, current_width, &axis, &|i| {
                hover_label(states[i])
            });
        });
    *spectrum_window_open = open;
}

/// What the plot shows when the pointer is on a peak. Both units are given
/// whichever axis is displayed, since a chemist reading one usually wants the
/// other, plus the dominant orbital pair -- the state's character in one line.
fn hover_label(st: &ExcitedState) -> String {
    let mut text = format!(
        "S{}  {:.1} nm  {:.3} eV\nf = {:.6}",
        st.root,
        st.wavelength_nm,
        st.energy_ev,
        st.oscillator_strength.unwrap_or(0.0)
    );
    if let Some(e) = st.dominant_excitation() {
        text.push_str(&format!("\n{}  ({:.0}%)", e.label(), e.weight * 100.0));
    }
    if let Some(s2) = st.s2 {
        text.push_str(&format!("\n<S^2> = {s2:.3}"));
    }
    text
}

/// The plotted range: the peaks plus a margin, never crossing zero. Unlike an
/// IR spectrum there is no reason to force the axis down to zero -- a UV-Vis
/// plot starting at 0 nm would waste almost all of its width.
pub fn axis_range(peaks: &[(f64, f64)], unit: SpectrumUnit) -> Result<(f64, f64), String> {
    let margin = unit.axis_margin();
    if !margin.is_finite() || margin <= 0.0 {
        return Err("Spectrum axis margin must be finite and positive".into());
    }
    if peaks.is_empty() {
        return Ok((0.0, margin));
    }
    if peaks
        .iter()
        .any(|&(x, y)| !x.is_finite() || !y.is_finite() || x <= 0.0)
    {
        return Err(
            "Spectrum peaks must have finite, positive positions and finite intensities".into(),
        );
    }
    let lo = peaks.iter().map(|&(x, _)| x).fold(f64::INFINITY, f64::min);
    let hi = peaks
        .iter()
        .map(|&(x, _)| x)
        .fold(f64::NEG_INFINITY, f64::max);
    let lower = (lo - margin).max(0.0);
    let upper = hi + margin;
    if !lower.is_finite() || !upper.is_finite() || !(upper > lower) {
        return Err("Spectrum axis range is non-finite or degenerate".into());
    }
    Ok((lower, upper))
}

fn export_dialog(
    broadening: BroadeningKind,
    unit: SpectrumUnit,
    width: f64,
    peaks: &[(f64, f64)],
    x_min: f64,
    x_max: f64,
) {
    let text = match format_spectrum_export(
        peaks,
        broadening,
        width,
        x_min,
        x_max,
        unit.export_resolution(),
        unit.label(),
        "oscillator strength",
    ) {
        Ok(text) => text,
        Err(error) => {
            eprintln!("Failed to format the UV-Vis spectrum: {error}");
            return;
        }
    };
    let name = format!("uv_vis_spectrum_{}.dat", unit.label());
    if let Some(path) = crate::recent_dir::save_file(
        crate::recent_dir::save(&name).add_filter("Data file", &["dat", "txt"]),
    ) {
        if let Err(err) = std::fs::write(&path, text) {
            eprintln!("Failed to write {}: {err}", path.display());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::uvvis::types::{ev_to_nm, TddftResult};
    use std::path::Path;

    /// The same spectrum, run by Beavyr rather than loaded from a file.
    fn behemoth_parsed() -> TddftResult {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join("behemoth_ch2o_stddft.log");
        let text = std::fs::read_to_string(&path).unwrap();
        crate::uvvis::behemoth::parse_behemoth_spectrum(&text, &path, Some(6)).unwrap()
    }

    /// The requirement: a spectrum Beavyr computed has to read exactly like
    /// one it loaded from an ORCA output -- same columns, same widths, same
    /// character offsets -- because it goes through the same renderer with the
    /// same program-independent structures behind it.
    #[test]
    fn a_computed_spectrum_renders_in_the_same_format_as_a_loaded_one() {
        let orca = parsed();
        let behemoth = behemoth_parsed();

        // Every column lands at the same offset, for a restricted reference
        // in both cases (no spin columns).
        let orca_row = state_row_text(&orca.states[0], false, false, EnergyUnit::ElectronVolts);
        let behemoth_row = state_row_text(&behemoth.states[0], false, false, EnergyUnit::ElectronVolts);
        assert_eq!(
            orca_row.len(),
            behemoth_row.len(),
            "row widths differ:\n{orca_row}\n{behemoth_row}"
        );

        // And with the spin columns, which an unrestricted ORCA run shows.
        assert_eq!(
            state_row_text(&orca.states[0], true, false, EnergyUnit::ElectronVolts).len(),
            state_row_text(&behemoth.states[0], true, false, EnergyUnit::ElectronVolts).len()
        );

        // The contribution lines are the same shape too: an orbital pair and
        // a percentage, nothing else.
        for line in excitation_lines(&behemoth.states[0]) {
            assert!(line.contains("-->"), "{line}");
            assert!(line.trim_end().ends_with('%'), "{line}");
        }
    }

    /// Everything the ORCA reader shows per root, the Behemoth reader fills
    /// too -- bar the two things Behemoth does not print, which it says so.
    #[test]
    fn a_computed_spectrum_carries_the_same_per_root_information() {
        let behemoth = behemoth_parsed();
        for state in &behemoth.states {
            assert!(state.energy_ev > 0.0);
            assert!(state.energy_au > 0.0, "root {}", state.root);
            assert!(state.energy_cm1 > 0.0, "root {}", state.root);
            assert!(state.wavelength_nm > 0.0);
            assert!(state.oscillator_strength.is_some());
            assert!(state.multiplicity.is_some(), "root {}", state.root);
            assert!(!state.excitations.is_empty(), "root {}", state.root);
        }
        // The absences are declared rather than silent.
        assert!(behemoth
            .notes
            .iter()
            .any(|n| n.contains("transition-dipole")));
    }

    /// The orbital names Behemoth adds must not change the printed line --
    /// they belong in the tooltip, so the two programs stay column-identical.
    #[test]
    fn behemoths_orbital_names_do_not_widen_the_printed_line() {
        let behemoth = behemoth_parsed();
        let excitation = &behemoth.states[0].excitations[0];
        assert!(
            excitation.from_label.is_some(),
            "Behemoth names its orbitals"
        );
        // The line uses the bare pair, as ORCA's does.
        let line = &excitation_lines(&behemoth.states[0])[0];
        assert!(line.contains(&excitation.label()), "{line}");
        assert!(
            !line.contains("HOMO"),
            "the name belongs in the tooltip: {line}"
        );
        // And the tooltip has it.
        assert!(excitation.described().contains("HOMO"));
    }

    fn parsed() -> TddftResult {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples")
            .join("AbsorptionSpectrum")
            .join("Exc_TPSSh-D4-def2-TZVP_SCMwater_16.out");
        let text = std::fs::read_to_string(&path).unwrap();
        crate::uvvis::orca::parse_orca_tddft(&text, &path).unwrap()
    }

    #[test]
    fn the_nanometre_axis_brackets_every_peak() {
        let result = parsed();
        let peaks = result.peaks_nm();
        let (lo, hi) = axis_range(&peaks, SpectrumUnit::Nanometres).unwrap();
        // The example spans 242.4 to 640.8 nm.
        assert!((lo - 192.4).abs() < 1e-6, "got {lo}");
        assert!((hi - 690.8).abs() < 1e-6, "got {hi}");
        assert!(peaks.iter().all(|&(x, _)| x > lo && x < hi));
    }

    #[test]
    fn the_energy_axis_brackets_every_peak() {
        let result = parsed();
        let peaks = result.peaks_ev();
        let (lo, hi) = axis_range(&peaks, SpectrumUnit::ElectronVolts).unwrap();
        assert!((lo - (1.934849 - 0.5)).abs() < 1e-3, "got {lo}");
        assert!((hi - (5.115694 + 0.5)).abs() < 1e-3, "got {hi}");
    }

    /// A peak closer to zero than the margin must not push the axis negative,
    /// which would put a nonsensical wavelength on the plot.
    #[test]
    fn the_axis_never_crosses_zero() {
        let (lo, _) = axis_range(&[(10.0, 1.0)], SpectrumUnit::Nanometres).unwrap();
        assert_eq!(lo, 0.0);
    }

    #[test]
    fn an_empty_peak_list_still_gives_a_usable_range() {
        let (lo, hi) = axis_range(&[], SpectrumUnit::Nanometres).unwrap();
        assert!(lo.is_finite() && hi.is_finite());
        assert!(
            hi > lo,
            "a degenerate axis would divide by zero when scaling"
        );
    }

    #[test]
    fn nonfinite_or_degenerate_axis_data_are_errors() {
        for peaks in [
            vec![(f64::NAN, 1.0)],
            vec![(f64::INFINITY, 1.0)],
            vec![(f64::NEG_INFINITY, 1.0)],
            vec![(1.0, f64::NAN)],
            vec![(f64::MAX, 1.0)],
            vec![(0.0, 1.0)],
            vec![(-10.0, 1.0)],
            vec![(-100.0, 1.0)],
        ] {
            assert!(
                axis_range(&peaks, SpectrumUnit::Nanometres).is_err(),
                "{peaks:?} was accepted"
            );
        }
        assert!(axis_range(&[(-0.1, 1.0)], SpectrumUnit::ElectronVolts).is_err());
        assert!(axis_range(&[(0.0, 1.0)], SpectrumUnit::ElectronVolts).is_err());
    }

    /// The hover text is what identifies a band, so it must carry the root,
    /// both units, the intensity and the state's character.
    #[test]
    fn the_hover_readout_names_the_root_and_its_dominant_excitation() {
        let result = parsed();
        let label = hover_label(&result.states[0]);
        assert!(label.starts_with("S1 "), "{label}");
        assert!(label.contains("640.8 nm"), "{label}");
        assert!(label.contains("1.935 eV"), "{label}");
        assert!(label.contains("0.002236"), "{label}");
        assert!(label.contains("b89 --> b90"), "{label}");
        assert!(label.contains("99%"), "{label}");
        assert!(label.contains("<S^2> = 8.871"), "{label}");
    }

    /// Every column must land at the same character offset on every row --
    /// that is the whole reason the rows are preformatted strings.
    #[test]
    fn every_row_is_the_same_width() {
        let result = parsed();
        let widths: Vec<usize> = result
            .states
            .iter()
            .map(|st| state_row_text(st, true, false, EnergyUnit::ElectronVolts).chars().count())
            .collect();
        let first = widths[0];
        assert!(
            widths.iter().all(|&w| w == first),
            "ragged rows would misalign every column: {widths:?}"
        );
        // ...and the heading lines up with them.
        assert_eq!(header_text(true, EnergyUnit::ElectronVolts).chars().count(), first);
    }

    #[test]
    fn a_row_carries_its_root_energy_wavelength_and_intensity() {
        let result = parsed();
        let row = state_row_text(&result.states[0], true, false, EnergyUnit::ElectronVolts);
        assert!(row.contains("1.935"), "{row}");
        assert!(row.contains("640.8"), "{row}");
        assert!(row.contains("0.002236"), "{row}");
        assert!(row.contains("8.8709"), "{row}");
        assert!(row.trim_end().ends_with('6'), "multiplicity 6: {row}");
    }

    /// A closed-shell run drops the two spin columns from both the heading and
    /// the rows, so they stay the same width as each other.
    #[test]
    fn a_restricted_run_drops_the_spin_columns_from_row_and_heading() {
        let result = parsed();
        let row = state_row_text(&result.states[0], false, false, EnergyUnit::ElectronVolts);
        assert!(!row.contains("8.8709"), "{row}");
        assert_eq!(header_text(false, EnergyUnit::ElectronVolts).chars().count(), row.chars().count());
        assert!(!header_text(false, EnergyUnit::ElectronVolts).contains("S^2"));
    }

    #[test]
    fn the_expansion_marker_does_not_change_the_row_width() {
        let result = parsed();
        let closed = state_row_text(&result.states[0], true, false, EnergyUnit::ElectronVolts);
        let open = state_row_text(&result.states[0], true, true, EnergyUnit::ElectronVolts);
        assert_eq!(closed.chars().count(), open.chars().count());
        assert_ne!(closed, open, "an expanded row must look expanded");
    }

    /// The bug this layout replaced: a contribution and its percentage were
    /// wrapped onto separate lines by the grid cell they sat in. One string
    /// per contribution cannot be split.
    #[test]
    fn each_contribution_and_its_percentage_share_one_line() {
        let result = parsed();
        for st in &result.states {
            for line in excitation_lines(st) {
                assert!(!line.contains('\n'), "{line:?}");
                assert!(line.contains("-->"), "{line:?}");
                assert!(line.trim_end().ends_with('%'), "{line:?}");
            }
        }
    }

    /// The expanded block is meant to be exactly the orbital pairs and their
    /// percentages -- no coefficients, energies or dipoles crowding them out.
    #[test]
    fn the_expanded_block_lists_only_orbital_pairs_and_percentages() {
        let result = parsed();
        let lines = excitation_lines(&result.states[0]);
        assert_eq!(lines.len(), 1);
        assert_eq!(lines[0].trim(), "b89 --> b90    98.8 %");
    }

    /// Ranked by weight, and padded so the percentages form a column even when
    /// the orbital indices differ in width.
    #[test]
    fn the_expanded_block_is_ranked_and_column_aligned() {
        let result = parsed();
        // Root 10 mixes five contributions with three- and two-digit indices.
        let lines = excitation_lines(&result.states[9]);
        assert_eq!(lines.len(), 5);
        assert!(
            lines[0].trim_start().starts_with("b87 --> b92"),
            "{:?}",
            lines[0]
        );
        assert!(lines[0].contains("53.8 %"), "{:?}", lines[0]);
        let percent_column = |l: &String| l.rfind('%').unwrap();
        let first = percent_column(&lines[0]);
        assert!(
            lines.iter().all(|l| percent_column(l) == first),
            "percentages must line up: {lines:?}"
        );
        // Descending, so the dominant configuration reads first.
        let percents: Vec<f64> = result.states[9]
            .excitations_by_weight()
            .iter()
            .map(|e| e.percent())
            .collect();
        assert!(percents.windows(2).all(|w| w[0] >= w[1]), "{percents:?}");
    }

    #[test]
    fn a_restricted_state_shows_bare_orbital_indices() {
        let text = "TD-DFT/TDA EXCITED STATES\n\nSTATE  1:  E= 0.1 au 2.721 eV\n    45 ->  47  :  0.9\n\nend\n";
        let r = crate::uvvis::orca::parse_orca_tddft(text, Path::new("t.out")).unwrap();
        assert_eq!(
            excitation_lines(&r.states[0])[0].trim(),
            "45 --> 47    90.0 %"
        );
    }

    /// Peak index must address the same state the plot drew, or every hover
    /// would name the wrong root.
    #[test]
    fn peak_order_matches_the_state_order_behind_it() {
        let result = parsed();
        let peaks = result.peaks_nm();
        let states = result.states_with_intensity();
        assert_eq!(peaks.len(), states.len());
        for (i, &(x, y)) in peaks.iter().enumerate() {
            assert_eq!(x, states[i].wavelength_nm);
            assert_eq!(Some(y), states[i].oscillator_strength);
        }
    }

    /// Switching axes reorders nothing: state 1 is the lowest energy but the
    /// *longest* wavelength, so the nm peak list runs the opposite way.
    #[test]
    fn the_energy_and_wavelength_peak_lists_stay_state_aligned() {
        let result = parsed();
        let nm = result.peaks_nm();
        let ev = result.peaks_ev();
        let states = result.states_with_intensity();
        for i in 0..states.len() {
            // The nm positions come from the absorption table, printed to a
            // tenth of a nanometre; the eV ones are derived from hartree. They
            // must agree to within that printed precision.
            assert!((nm[i].0 - ev_to_nm(ev[i].0)).abs() < 0.06, "state {i}");
        }
        assert!(nm[0].0 > nm[79].0, "wavelength descends with root number");
        assert!(ev[0].0 < ev[79].0, "energy ascends with root number");
    }

    #[test]
    fn table_unit_switching_changes_only_energy_and_preserves_column_alignment() {
        let result = parsed();
        for show_spin in [false, true] {
            for st in &result.states {
                let ev = state_row_text(st, show_spin, false, EnergyUnit::ElectronVolts);
                let cm = state_row_text(st, show_spin, false, EnergyUnit::Wavenumbers);
                let ev_parts: Vec<_> = ev.split_whitespace().collect();
                let cm_parts: Vec<_> = cm.split_whitespace().collect();
                assert_eq!(&ev_parts[..2], &cm_parts[..2]);
                assert_eq!(&ev_parts[3..], &cm_parts[3..], "Wavelength, f, and spin columns must stay unchanged");
                assert_eq!(cm_parts[2], format!("{:.1}", st.energy_cm1));
                assert_eq!(header_text(show_spin, EnergyUnit::ElectronVolts).chars().count(), ev.chars().count());
                assert_eq!(header_text(show_spin, EnergyUnit::Wavenumbers).chars().count(), cm.chars().count());
            }
        }
    }

    #[test]
    fn the_energy_selector_defaults_to_ev_and_switches_beside_the_spectrum_button() {
        fn frame(ctx: &egui::Context, state: &mut UvVisState, events: Vec<egui::Event>) -> egui::FullOutput {
            let mut output = ctx.run_ui(egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1200.0, 900.0))),
                events,
                ..Default::default()
            }, |ui| {
                crate::ui_style::modern(ui);
                panel_body(ui, state, &mut SpectrumTask::default(), &mut Molecule::empty(), "", false,
                    &mut crate::orbitals::OrbitalState::default());
            });
            output.textures_delta.clear();
            output
        }
        fn text_rect(output: &egui::FullOutput, label: &str) -> egui::Rect {
            output.shapes.iter().find_map(|shape| match &shape.shape {
                egui::Shape::Text(text) if text.galley.text() == label =>
                    Some(egui::Rect::from_min_size(text.pos, text.galley.size())),
                _ => None,
            }).unwrap_or_else(|| panic!("Missing {label}"))
        }

        let ctx = egui::Context::default();
        let mut state = UvVisState { result: Some(parsed()), ..Default::default() };
        assert!(table_energy::selected(&ctx) == EnergyUnit::ElectronVolts);
        frame(&ctx, &mut state, vec![]);
        let output = frame(&ctx, &mut state, vec![]);
        let spectrum = text_rect(&output, "Show Absorption Spectrum");
        let ev = text_rect(&output, "eV");
        assert!(ev.left() - spectrum.right() >= 48.0);
        assert!((ev.center().y - spectrum.center().y).abs() < 2.0);
        let position = text_rect(&output, "cm-1").center();
        for pressed in [true, false] {
            frame(&ctx, &mut state, vec![egui::Event::PointerMoved(position), egui::Event::PointerButton {
                pos: position, button: egui::PointerButton::Primary, pressed, modifiers: egui::Modifiers::NONE,
            }]);
        }
        assert!(table_energy::selected(&ctx) == EnergyUnit::Wavenumbers);
        assert_eq!(state.unit, SpectrumUnit::Nanometres, "The spectrum axis must remain independent");
        let output = frame(&ctx, &mut state, vec![]);
        assert!(output.shapes.iter().any(|shape| matches!(&shape.shape,
            egui::Shape::Text(text) if text.galley.text().contains("E(cm-1)"))));
    }
}
