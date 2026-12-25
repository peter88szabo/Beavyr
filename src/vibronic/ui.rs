//! UV-Vis opens this independent, horizontally and vertically resizable window.
use super::{
    analysis::{self, AnalysisData},
    input::HessianSource,
    plot,
    state::*,
    HARTREE_TO_EV,
};
use crate::ui_style::{self, ResponseExt};
use bevy::tasks::{block_on, futures_lite::future, AsyncComputeTaskPool};
use bevy_egui::egui;

const OPEN_ID: &str = "open_vibronic_analysis";

pub fn open(ctx: &egui::Context) {
    ctx.data_mut(|d| d.insert_temp(egui::Id::new(OPEN_ID), true));
}

/// One row in an input-file grid. Keeping the label and editor in separate
/// grid cells aligns all Browse buttons instead of letting each row choose its
/// own layout.
fn file(ui: &mut egui::Ui, label: &str, path: &mut String) {
    ui.label(label);
    ui.horizontal(|ui| {
        let editor_width = (ui.available_width() - 92.0).clamp(140.0, 560.0);
        ui.add(egui::TextEdit::singleline(path).desired_width(editor_width));
        if ui.button("Browse…").clicked_once() {
            if let Some(p) = rfd::FileDialog::new().set_title(label).pick_file() {
                *path = p.display().to_string();
            }
        }
    });
    ui.end_row();
}

fn source(ui: &mut egui::Ui, label: &str, s: &mut HessianSource) {
    ui.push_id(label, |ui| {
        egui::Grid::new("hessian_files")
            .num_columns(2)
            .spacing(egui::vec2(12.0, 8.0))
            .show(ui, |ui| {
                file(ui, label, &mut s.path);
                file(ui, "XYZ (if Hessian lacks geometry)", &mut s.xyz);
            });
    });
}

pub(super) fn tab(
    ui: &mut egui::Ui,
    selected: bool,
    label: &str,
    width: f32,
) -> egui::Response {
    let (text_color, fill) = if selected {
        (egui::Color32::WHITE, egui::Color32::from_rgb(38, 96, 159))
    } else {
        (
            ui.visuals().text_color(),
            ui.visuals().widgets.inactive.bg_fill,
        )
    };
    ui.add(
        egui::Button::new(egui::RichText::new(label).strong().color(text_color))
            .fill(fill)
            .min_size(egui::vec2(width, 34.0)),
    )
}

fn analysis_selector(ui: &mut egui::Ui, kind: &mut AnalysisKind) {
    let width = ((ui.available_width() - 16.0) / 3.0).max(120.0);
    let mut selected = *kind;
    ui.horizontal_wrapped(|ui| {
        for (value, label) in [
            (AnalysisKind::FranckCondon, "Franck–Condon / Raman"),
            (AnalysisKind::Duschinsky, "Duschinsky rotation"),
            (AnalysisKind::Spectrum, "Vibronic spectra"),
        ] {
            if tab(ui, selected == value, label, width).clicked_once() {
                selected = value;
            }
        }
    });
    *kind = selected;
    ui.add_space(4.0);
    ui.weak(match selected {
        AnalysisKind::FranckCondon => {
            "Mode displacements, Huang–Rhys factors, resonance-Raman intensities, and an optional absorption band."
        }
        AnalysisKind::Duschinsky => {
            "Normal-mode mixing and displacement between the ground and excited states."
        }
        AnalysisKind::Spectrum => {
            "Absorption, fluorescence, and resonance-Raman profiles from pairs of Hessians."
        }
    });
}

fn metric(ui: &mut egui::Ui, value: String, label: &str) {
    ui_style::card(ui).show(ui, |ui| {
        ui.set_min_width(210.0);
        ui.label(
            egui::RichText::new(value)
                .size(17.0)
                .strong()
                .color(ui_style::ACCENT),
        );
        ui.label(egui::RichText::new(label).small().weak());
    });
}

pub fn poll(ctx: &egui::Context, state: &mut VibronicState) {
    if let Some(task) = &mut state.task {
        if let Some(result) = block_on(future::poll_once(task)) {
            state.task = None;
            ctx.request_repaint();
            state.open = true;
            match result {
                Ok(_) if state.cancel.load(std::sync::atomic::Ordering::Relaxed) => {}
                Ok(result) => {
                    if !result.notices.is_empty() {
                        crate::runtime_warning::push(
                            ctx,
                            "Vibronic analysis — warnings",
                            &result.notices.join("\n\n"),
                        );
                    }
                    state.heatmap = if let AnalysisData::Duschinsky(d) = &result.data {
                        Some(plot::texture(ctx, d))
                    } else {
                        None
                    };
                    state.plot = 0;
                    state.view.initialise(
                        result.settings.spectrum.process == super::optical_spectrum::Process::Raman,
                    );
                    state.result = Some(result);
                }
                Err(e) => {
                    if !e.starts_with("Cancelled.") {
                        crate::runtime_warning::push(ctx, "Vibronic analysis", &e);
                    }
                    state.error = Some(e);
                }
            }
        } else {
            ctx.request_repaint_after(std::time::Duration::from_millis(100));
        }
    }
}

pub fn window(
    ctx: &egui::Context,
    state: &mut VibronicState,
    uvvis: &crate::uvvis::UvVisState,
) -> Option<egui::Rect> {
    poll(ctx, state);
    if ctx
        .data_mut(|d| d.remove_temp::<bool>(egui::Id::new(OPEN_ID)))
        .unwrap_or(false)
    {
        state.open = true;
    }
    if !state.open {
        return None;
    }
    let mut open = true;
    let response = egui::Window::new("Photochemistry & Vibronic Analysis")
        .id(egui::Id::new("vibronic_analysis_window"))
        .frame(ui_style::window_frame(ctx))
        .open(&mut open)
        .resizable(true)
        .default_size([720.0, 700.0])
        .min_size([560.0, 420.0])
        .show(ctx, |ui| {
            ui_style::modern(ui);
            egui::ScrollArea::vertical()
                .auto_shrink([false, false])
                .show(ui, |ui| body(ui, state, uvvis));
        });
    state.open = open;
    response.map(|r| r.response.rect)
}

fn body(ui: &mut egui::Ui, state: &mut VibronicState, uvvis: &crate::uvvis::UvVisState) {
    let ctx = ui.ctx().clone();

    ui_style::heading(
        ui,
        "Photochemistry toolbox",
        "Franck–Condon activity, resonance Raman, Duschinsky rotation, and optical spectra.",
    );
    ui.add_space(8.0);
    controls(ui, state, uvvis);

    if state.task.is_some() {
        ui.add_space(8.0);
        ui_style::group(ui, "", |ui| {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(format!(
                    "Analyzing… {}%",
                    state.progress.load(std::sync::atomic::Ordering::Relaxed)
                ));
                if ui.button("Cancel").clicked_once() {
                    state
                        .cancel
                        .store(true, std::sync::atomic::Ordering::Relaxed);
                }
            });
        });
    }
    if let Some(error) = &state.error {
        ui.add_space(8.0);
        ui.horizontal(|ui| {
            ui.colored_label(ui.visuals().warn_fg_color, "The last analysis failed.");
            if ui.button("Show error").clicked_once() {
                crate::runtime_warning::push(&ctx, "Vibronic analysis", error);
            }
        });
    }
    ui.add_space(10.0);
    results(ui, state);
}

fn controls(ui: &mut egui::Ui, state: &mut VibronicState, uvvis: &crate::uvvis::UvVisState) {
    let ctx = ui.ctx().clone();
    ui.add_enabled_ui(state.task.is_none(), |ui| {
        let s = &mut state.settings;

        ui_style::group(ui, "1. Analysis type", |ui| {
            analysis_selector(ui, &mut s.kind);
        });
        ui.add_space(8.0);

        ui_style::group(ui, "2. Input files", |ui| {
            source(ui, "Ground-state Hessian", &mut s.ground);
            if matches!(s.kind, AnalysisKind::Duschinsky | AnalysisKind::Spectrum) {
                ui.add_space(6.0);
                source(ui, "Excited-state Hessian", &mut s.excited);
            } else {
                egui::Grid::new("excited_gradient_file")
                    .num_columns(2)
                    .spacing(egui::vec2(12.0, 8.0))
                    .show(ui, |ui| {
                        file(ui, "Excited-state gradient", &mut s.gradient);
                    });
                ui.weak(
                    "Gradient at the ground-state geometry: ORCA .engrad or Turbomole $grad, in Hartree/bohr.",
                );
            }
        });
        ui.add_space(8.0);

        match s.kind {
            AnalysisKind::FranckCondon => {
                ui_style::group(ui, "3. Franck–Condon settings", |ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Minimum frequency");
                        ui.add(
                            egui::DragValue::new(&mut s.cutoff)
                                .range(0.0..=10000.0)
                                .suffix(" cm^-1"),
                        );
                    });
                    ui.checkbox(&mut s.make_band, "Calculate absorption band");
                    if s.make_band {
                        ui.separator();
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Vertical energy");
                            ui.add(
                                egui::DragValue::new(&mut s.energy_ev)
                                    .speed(0.01)
                                    .range(0.0001..=1000.0)
                                    .suffix(" eV"),
                            );
                            if let Some(results) = &uvvis.result {
                                egui::ComboBox::from_id_salt("vibronic_uvvis_root")
                                    .selected_text("Use UV-Vis state…")
                                    .show_ui(ui, |ui| {
                                        for root in &results.states {
                                            if ui
                                                .selectable_label(
                                                    false,
                                                    format!("State {} · {:.4} eV", root.root, root.energy_ev),
                                                )
                                                .clicked_once()
                                            {
                                                s.energy_ev = root.energy_ev;
                                            }
                                        }
                                    });
                            }
                        });
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Grid spacing");
                            ui.add(
                                egui::DragValue::new(&mut s.resolution)
                                    .range(0.1..=1000.0)
                                    .suffix(" cm^-1"),
                            );
                            ui.add_space(18.0);
                            ui.label("Max. quanta per mode");
                            ui.add(egui::DragValue::new(&mut s.quanta).range(1..=1000));
                        });
                        ui.weak("Zero-temperature band in the displaced harmonic approximation.");
                    }
                });
            }
            AnalysisKind::Duschinsky => {
                ui_style::group(ui, "3. Duschinsky settings", |ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Minimum frequency");
                        ui.add(
                            egui::DragValue::new(&mut s.cutoff)
                                .range(0.0..=10000.0)
                                .suffix(" cm^-1"),
                        );
                    });
                });
            }
            AnalysisKind::Spectrum => {
                super::spectral_controls::controls(ui, &mut s.spectrum, &s.ground);
            }
        }

        ui.add_space(10.0);
        ui.horizontal(|ui| {
            if ui
                .add(
                    ui_style::primary("Run analysis")
                        .min_size(egui::vec2(170.0, 36.0)),
                )
                .clicked_once()
            {
                let settings = state.settings.clone();
                state.error = None;
                state.animation.stop = true;
                state.cancel = Default::default();
                state.progress = Default::default();
                let cancel = state.cancel.clone();
                let progress = state.progress.clone();
                state.task = Some(AsyncComputeTaskPool::get().spawn(async move {
                    analysis::run_with_control(settings, &cancel, &progress)
                }));
                ctx.request_repaint();
            }
            if state.result.is_some() {
                ui.weak("A new run replaces the displayed result when it completes.");
            }
        });
    });
}

fn results(ui: &mut egui::Ui, state: &mut VibronicState) {
    let ctx = ui.ctx().clone();
    if let Some(result) = &state.result {
        ui_style::heading(ui, "Results", "Interactive plots and exportable numerical data");
        ui.add_space(6.0);
        ui.horizontal_wrapped(|ui| {
            if ui.button("Copy data").clicked_once() {
                ctx.copy_text(result.csv());
            }
            if ui.button("Save data…").clicked_once() {
                if let Some(path) = rfd::FileDialog::new()
                    .add_filter("CSV", &["csv"])
                    .set_file_name("vibronic_analysis.csv")
                    .save_file()
                {
                    if let Err(e) = std::fs::write(&path, result.csv()) {
                        crate::runtime_warning::push(&ctx, "Save vibronic data", &e.to_string());
                    }
                }
            }
        });
        ui.weak(format!("Calculated from: {}", result.settings.ground.path));
        if state.error.is_some() || state.task.is_some() {
            ui.label("Showing the previous completed analysis.");
        }
        for note in &result.notices {
            ui.colored_label(ui.visuals().warn_fg_color, note);
        }
        ui.add_space(6.0);

        match &result.data {
            AnalysisData::Spectrum(output) => {
                super::spectrum_view::results(ui, &mut state.view, &output.spectra);
                ui.add_space(8.0);
                ui_style::group(ui, "Normal-mode animation", |ui| {
                    super::mode_animation::controls(
                        ui,
                        &mut state.animation,
                        &output.ground,
                        &output.excited,
                    );
                });
                super::spectral_controls::results(ui, output);
            }
            AnalysisData::FranckCondon { activity, band } => {
                ui.horizontal_wrapped(|ui| {
                    metric(
                        ui,
                        format!("{:.2} cm^-1", activity.reorganisation_cm1),
                        "Total reorganisation energy",
                    );
                    metric(
                        ui,
                        format!("{:.2}%", 100.0 * activity.unaccounted_fraction),
                        "Unaccounted gradient",
                    );
                });
                ui.weak(
                    "Displaced harmonic approximation; Raman intensities are relative (short-time limit).",
                );
                ui.add_space(8.0);

                ui.horizontal_wrapped(|ui| {
                    if tab(ui, state.plot == 0, "Resonance Raman", 170.0).clicked_once() {
                        state.plot = 0;
                    }
                    if tab(ui, state.plot == 1, "Huang–Rhys factors", 170.0).clicked_once() {
                        state.plot = 1;
                    }
                    if band.is_some()
                        && tab(ui, state.plot == 2, "Absorption band", 170.0).clicked_once()
                    {
                        state.plot = 2;
                    }
                });
                ui.add_space(6.0);
                ui_style::group(ui, "", |ui| match state.plot {
                    2 if band.is_some() => {
                        let b = band.as_ref().unwrap();
                        ui.weak(format!(
                            "0 K · no Duschinsky mixing · 0–0: {:.4} eV",
                            b.zero_zero_energy * HARTREE_TO_EV
                        ));
                        plot::curve(ui, &b.profile_ev(), "Energy (eV)", "Bin probability", false);
                    }
                    1 => plot::curve(
                        ui,
                        &activity
                            .modes
                            .iter()
                            .map(|m| (m.frequency_cm1, m.huang_rhys))
                            .collect::<Vec<_>>(),
                        "Frequency (cm^-1)",
                        "Huang–Rhys factor",
                        true,
                    ),
                    _ => plot::curve(
                        ui,
                        &activity.normalised_resonance_raman(),
                        "Frequency (cm^-1)",
                        "Relative intensity",
                        true,
                    ),
                });

                egui::CollapsingHeader::new(
                    egui::RichText::new(format!("Mode-by-mode data ({} modes)", activity.modes.len()))
                        .strong(),
                )
                .default_open(true)
                .show(ui, |ui| {
                    egui::ScrollArea::both().max_height(280.0).show(ui, |ui| {
                        egui::Grid::new("fc_modes").striped(true).show(ui, |ui| {
                            for h in [
                                "Mode",
                                "cm^-1",
                                "Displacement",
                                "S",
                                "λ (cm^-1)",
                                "Raman (rel.)",
                            ] {
                                ui.strong(h);
                            }
                            ui.end_row();
                            for (m, (_, rr)) in activity
                                .modes
                                .iter()
                                .zip(activity.normalised_resonance_raman())
                            {
                                for v in [
                                    format!("{}", m.index + 1),
                                    format!("{:.2}", m.frequency_cm1),
                                    format!("{:.5}", m.displacement),
                                    format!("{:.5}", m.huang_rhys),
                                    format!("{:.3}", m.reorganisation_cm1),
                                    format!("{rr:.6}"),
                                ] {
                                    ui.monospace(v);
                                }
                                ui.end_row();
                            }
                        });
                    });
                });
            }
            AnalysisData::Duschinsky(d) => {
                ui.horizontal_wrapped(|ui| {
                    metric(
                        ui,
                        format!("{:.3}", d.mean_participation()),
                        "Mean participation",
                    );
                    metric(
                        ui,
                        format!("{:.5}", d.total_huang_rhys()),
                        "Σ K²/2",
                    );
                });
                ui.add_space(8.0);
                if let Some(texture) = &state.heatmap {
                    ui_style::group(ui, "Duschinsky overlap matrix", |ui| {
                        plot::matrix(ui, d, texture);
                    });
                }
                egui::CollapsingHeader::new(egui::RichText::new("Mode correspondence").strong())
                    .default_open(true)
                    .show(ui, |ui| {
                        egui::ScrollArea::both().max_height(260.0).show(ui, |ui| {
                            egui::Grid::new("duschinsky_correspondence")
                                .striped(true)
                                .show(ui, |ui| {
                                    for h in [
                                        "Excited",
                                        "cm^-1",
                                        "Ground",
                                        "cm^-1",
                                        "Overlap",
                                        "Participation",
                                    ] {
                                        ui.strong(h);
                                    }
                                    ui.end_row();
                                    for c in d.correspondence() {
                                        for v in [
                                            format!("{}", c.column_index + 1),
                                            format!("{:.2}", c.column_frequency_cm1),
                                            format!("{}", c.row_index + 1),
                                            format!("{:.2}", c.row_frequency_cm1),
                                            format!("{:.5}", c.overlap),
                                            format!("{:.3}", c.participation),
                                        ] {
                                            ui.monospace(v);
                                        }
                                        ui.end_row();
                                    }
                                });
                        });
                    });
                ui.add_space(6.0);
                egui::CollapsingHeader::new(egui::RichText::new("Ground-mode displacements").strong())
                    .default_open(false)
                    .show(ui, |ui| {
                        egui::ScrollArea::both().max_height(260.0).show(ui, |ui| {
                            egui::Grid::new("duschinsky_displacements")
                                .striped(true)
                                .show(ui, |ui| {
                                    for h in ["Ground mode", "cm^-1", "K", "K²/2"] {
                                        ui.strong(h);
                                    }
                                    ui.end_row();
                                    for (i, mode) in d.rows.iter().enumerate() {
                                        let k = d.displacement[i];
                                        for v in [
                                            format!("{}", mode + 1),
                                            format!("{:.2}", d.row_frequencies_cm1[i]),
                                            format!("{k:.6}"),
                                            format!("{:.6}", 0.5 * k * k),
                                        ] {
                                            ui.monospace(v);
                                        }
                                        ui.end_row();
                                    }
                                });
                        });
                    });
            }
        }
    }
}

#[cfg(test)]
#[path = "ui_tests.rs"]
mod tests;
