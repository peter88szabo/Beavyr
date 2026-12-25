use super::spectral_job::{Controls, Engine, Output};
use crate::{
    qchem_interfaces::{job::QcMethod, program::QcProgram},
    ui_style::{self, ResponseExt},
};
use bevy_egui::egui;

pub fn controls(ui: &mut egui::Ui, c: &mut Controls, ground: &super::input::HessianSource) {
    ui_style::group(ui, "3. Spectrum type", |ui| {
        ui.label(egui::RichText::new("Process").small().strong());
        ui.horizontal_wrapped(|ui| {
            for (process, label, width) in [
                (super::optical_spectrum::Process::Absorption, "Absorption", 130.0),
                (
                    super::optical_spectrum::Process::Fluorescence,
                    "Fluorescence",
                    130.0,
                ),
                (
                    super::optical_spectrum::Process::Raman,
                    "Resonance Raman",
                    170.0,
                ),
            ] {
                if super::ui::tab(ui, c.process == process, label, width).clicked() {
                    c.process = process;
                    if process == super::optical_spectrum::Process::Raman {
                        c.grid.temperature = 0.0;
                    }
                }
            }
        });
        ui.add_space(6.0);
        ui.horizontal_wrapped(|ui| {
            ui.label("Engine");
            for (engine, label) in [(Engine::Internal, "Beavyr"), (Engine::Orca, "ORCA ESD")] {
                if super::ui::tab(ui, c.engine == engine, label, 120.0).clicked_once() {
                    c.engine = engine;
                }
            }
        });
        ui.add_space(6.0);
        ui.horizontal_wrapped(|ui| {
            ui.label("Electronic gap (ES minimum − GS minimum)");
            ui.add(
                egui::DragValue::new(&mut c.gap_ev)
                    .speed(0.01)
                    .range(0.00001..=1000.0)
                    .suffix(" eV"),
            );
        });
        ui.weak("Electronic energies only; the Hessians supply the zero-point correction.");
    });
    ui.add_space(8.0);

    ui_style::group(ui, "Grid & line shape", |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label("Temperature");
            ui.add(
                egui::DragValue::new(&mut c.grid.temperature)
                    .range(0.0..=10000.0)
                    .suffix(" K"),
            );
            ui.add_space(16.0);
            ui.label("Grid spacing");
            ui.add(
                egui::DragValue::new(&mut c.grid.spacing_cm1)
                    .range(0.01..=1000.0)
                    .suffix(" cm^-1"),
            );
        });
        ui.horizontal_wrapped(|ui| {
            ui.label("Lorentzian FWHM");
            ui.add(
                egui::DragValue::new(&mut c.grid.lorentz_fwhm_cm1)
                    .range(0.0..=10000.0)
                    .suffix(" cm^-1"),
            );
            ui.add_space(16.0);
            ui.label("Gaussian FWHM");
            ui.add(
                egui::DragValue::new(&mut c.grid.gaussian_fwhm_cm1)
                    .range(0.0..=10000.0)
                    .suffix(" cm^-1"),
            );
        });
    });

    if c.process == super::optical_spectrum::Process::Raman {
        ui.add_space(8.0);
        ui_style::group(ui, "Resonance Raman", |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label("Laser wavelengths (nm)");
                ui.add(egui::TextEdit::singleline(&mut c.raman.lasers).desired_width(240.0));
            });
            ui.weak("One or more exciting wavelengths in nm.");
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.label("Bands");
                for (order, label, width) in [
                    (1, "Fundamentals", 130.0),
                    (2, "Overtones / combinations", 210.0),
                ] {
                    if super::ui::tab(ui, c.raman.order == order, label, width).clicked_once() {
                        c.raman.order = order;
                    }
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.label("Raman FWHM");
                ui.add(
                    egui::DragValue::new(&mut c.raman.line_fwhm)
                        .range(0.01..=1000.0)
                        .suffix(" cm^-1"),
                );
            });
            if c.engine == Engine::Internal {
                if c.properties.source
                    == super::transition_properties::PropertySource::Manual
                {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Transition dipole (a.u.), x / y / z");
                        for v in &mut c.raman.dipole {
                            ui.add(egui::DragValue::new(v).speed(0.01));
                        }
                    });
                }
                ui.checkbox(
                    &mut c.raman.photon_factor,
                    "Scattered-photon frequency⁴ factor",
                );
            }
        });
    }

    property_controls(ui, c, ground);

    let external = c.engine == Engine::Orca
        || matches!(
            c.properties.source,
            super::transition_properties::PropertySource::PyScf
                | super::transition_properties::PropertySource::Psi4
        );
    if c.engine == Engine::Internal || external {
        ui.add_space(8.0);
        let default_open = external
            || (c.engine == Engine::Internal
                && c.process != super::optical_spectrum::Process::Raman);
        ui_style::collapsible_group(ui, "Backend & resources", default_open, |ui| {
            if c.engine == Engine::Internal {
                if c.process != super::optical_spectrum::Process::Raman {
                    ui.checkbox(&mut c.frequency_factor, "Optical photon-energy prefactor");
                }
                ui.horizontal_wrapped(|ui| {
                    ui.label("Maximum time-grid points");
                    egui::ComboBox::from_id_salt("harmonic_time_points")
                        .selected_text(c.grid.max_points.to_string())
                        .show_ui(ui, |ui| {
                            for p in [4096, 8192, 16384, 32768, 65536, 131072, 262144] {
                                ui.selectable_value(&mut c.grid.max_points, p, p.to_string());
                            }
                        });
                });
            }

            if external {
                if c.engine == Engine::Orca {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("ORCA executable");
                        ui.add(
                            egui::TextEdit::singleline(&mut c.orca_path).desired_width(260.0),
                        );
                        if ui.button("Browse…").clicked_once() {
                            if let Some(p) = rfd::FileDialog::new().pick_file() {
                                c.orca_path = p.display().to_string();
                                crate::qchem_interfaces::config::save_path(
                                    QcProgram::Orca,
                                    &c.orca_path,
                                );
                            }
                        }
                    });
                }
                ui.horizontal_wrapped(|ui| {
                    ui.label("Charge");
                    ui.add(egui::DragValue::new(&mut c.charge));
                    ui.label("Multiplicity");
                    ui.add(egui::DragValue::new(&mut c.multiplicity).range(1..=99));
                    ui.label("Root");
                    ui.add(egui::DragValue::new(&mut c.root).range(1..=1000));
                    ui.label("Roots");
                    ui.add(egui::DragValue::new(&mut c.roots).range(1..=1000));
                    ui.checkbox(&mut c.tda, "TDA");
                });
                ui.horizontal_wrapped(|ui| {
                    ui.selectable_value(&mut c.qc_method, QcMethod::Hf, "HF");
                    ui.selectable_value(&mut c.qc_method, QcMethod::Dft, "DFT");
                    if c.qc_method == QcMethod::Dft {
                        ui.label("Functional");
                        ui.add(
                            egui::TextEdit::singleline(&mut c.method.functional)
                                .desired_width(140.0),
                        );
                    }
                    ui.label("Basis");
                    ui.add(
                        egui::TextEdit::singleline(&mut c.method.basis).desired_width(140.0),
                    );
                });
                ui.horizontal_wrapped(|ui| {
                    ui.label("Cores");
                    ui.add(egui::DragValue::new(&mut c.method.nproc).range(1..=4));
                    ui.label("Memory");
                    ui.add(
                        egui::DragValue::new(&mut c.method.memory_mb)
                            .range(256..=1000000)
                            .suffix(" MB"),
                    );
                });
                if c.engine == Engine::Orca {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Extra keywords");
                        ui.add(
                            egui::TextEdit::singleline(&mut c.method.orca_extra)
                                .desired_width(300.0),
                        );
                    });
                }
            }
        });
    }
}

pub fn results(ui: &mut egui::Ui, output: &Output) {
    if output.notes.is_empty() && output.workdir.is_none() {
        return;
    }
    ui.add_space(8.0);
    ui_style::group(ui, "Calculation details", |ui| {
        for note in &output.notes {
            ui.weak(note);
        }
        if let Some(dir) = &output.workdir {
            ui.horizontal_wrapped(|ui| {
                ui.label("Calculation files retained");
                if ui.button("Copy directory").clicked_once() {
                    ui.ctx().copy_text(dir.clone());
                }
            });
            ui.weak(dir);
        }
    });
}

fn property_controls(ui: &mut egui::Ui, c: &mut Controls, ground: &super::input::HessianSource) {
    use super::transition_properties::PropertySource;

    ui.add_space(8.0);
    ui_style::collapsible_group(ui, "Transition properties", true, |ui| {
        ui.checkbox(
            &mut c.properties.ht,
            "Herzberg–Teller (transition-dipole derivatives)",
        );
        if c.engine == Engine::Orca {
            return;
        }
        if c.properties.ht || c.process == super::optical_spectrum::Process::Raman {
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.label("Source");
                for (source, label, width) in [
                    (PropertySource::Manual, "Manual dipole", 130.0),
                    (PropertySource::File, "File", 80.0),
                    (PropertySource::PyScf, "PySCF", 90.0),
                    (PropertySource::Psi4, "Psi4", 80.0),
                ] {
                    if super::ui::tab(ui, c.properties.source == source, label, width)
                        .clicked_once()
                    {
                        c.properties.source = source;
                    }
                }
            });
            if c.properties.source == PropertySource::File {
                ui.horizontal_wrapped(|ui| {
                    ui.add(
                        egui::TextEdit::singleline(&mut c.properties.path).desired_width(280.0),
                    );
                    if ui.button("Browse…").clicked_once() {
                        if let Some(p) = rfd::FileDialog::new().pick_file() {
                            c.properties.path = p.display().to_string();
                        }
                    }
                    if ui.button("Save template…").clicked_once() {
                        let result = super::input::load(ground, 0.0);
                        match result {
                            Ok(a) => {
                                if let Some(path) = rfd::FileDialog::new()
                                    .set_file_name("transition.properties")
                                    .save_file()
                                {
                                    if let Err(e) = std::fs::write(
                                        path,
                                        super::transition_properties::template(&a),
                                    ) {
                                        crate::runtime_warning::push(
                                            ui.ctx(),
                                            "Transition properties",
                                            &e.to_string(),
                                        );
                                    }
                                }
                            }
                            Err(e) => {
                                crate::runtime_warning::push(ui.ctx(), "Transition properties", &e)
                            }
                        }
                    }
                });
            }
            if matches!(
                c.properties.source,
                PropertySource::PyScf | PropertySource::Psi4
            ) {
                let module = if c.properties.source == PropertySource::PyScf {
                    "pyscf"
                } else {
                    "psi4"
                };
                crate::qchem_interfaces::python_env::environment_row(ui, module, false);
                if c.properties.ht {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Central-difference step");
                        ui.add(
                            egui::DragValue::new(&mut c.properties.step)
                                .range(0.00001..=0.1)
                                .speed(0.0001)
                                .suffix(" bohr"),
                        );
                    });
                }
                ui.weak(
                    "State overlap and phase are checked at each displacement; ambiguous matches stop the job.",
                );
            }
        }
    });
}
