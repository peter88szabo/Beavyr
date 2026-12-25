use super::*;
use crate::vibronic::{
    complex_math::C,
    optical_spectrum::Process,
    spectral_job::Engine,
    spectrum_view::{correlation_details, csv, svg, Axis},
    thermal_spectrum::HarmonicSpectrum,
};

fn raw_input(width: f32, height: f32) -> egui::RawInput {
    egui::RawInput {
        screen_rect: Some(egui::Rect::from_min_size(
            egui::Pos2::ZERO,
            egui::vec2(width, height),
        )),
        ..Default::default()
    }
}

fn finish(mut output: egui::FullOutput) -> egui::FullOutput {
    output.textures_delta.clear();
    output
}

/// Render all controls without a scroll viewport so below-the-fold widgets are
/// tested too. The separate shell test below exercises the real window.
fn frame(
    ctx: &egui::Context,
    state: &mut VibronicState,
    uvvis: &crate::uvvis::UvVisState,
) -> egui::FullOutput {
    finish(ctx.run_ui(raw_input(720.0, 4000.0), |ui| {
        crate::ui_style::modern(ui);
        body(ui, state, uvvis);
    }))
}

fn shell_frame(
    ctx: &egui::Context,
    state: &mut VibronicState,
    uvvis: &crate::uvvis::UvVisState,
) -> (egui::FullOutput, Option<egui::Rect>) {
    let mut rect = None;
    let output = ctx.run_ui(raw_input(1280.0, 800.0), |ui| {
        rect = window(ui.ctx(), state, uvvis);
    });
    (finish(output), rect)
}

fn rendered_text(output: &egui::FullOutput) -> String {
    output
        .shapes
        .iter()
        .filter_map(|shape| match &shape.shape {
            egui::Shape::Text(text) => Some(text.galley.text().to_owned()),
            _ => None,
        })
        .collect::<Vec<_>>()
        .join("\n")
}

fn render_twice(state: &mut VibronicState) -> String {
    let ctx = egui::Context::default();
    // Expand collapsed sections in this headless control-coverage harness only.
    // The separate shell test retains the real default window behavior.
    ctx.memory_mut(|memory| memory.set_everything_is_visible(true));
    let uvvis = crate::uvvis::UvVisState::default();
    let _ = frame(&ctx, state, &uvvis);
    rendered_text(&frame(&ctx, state, &uvvis))
}

#[test]
fn photochemistry_body_renders_every_analysis_type() {
    for (kind, expected) in [
        (AnalysisKind::FranckCondon, "Franck–Condon settings"),
        (AnalysisKind::Duschinsky, "Duschinsky settings"),
        (AnalysisKind::Spectrum, "Spectrum type"),
    ] {
        let mut state = VibronicState::default();
        state.open = true;
        state.settings.kind = kind;
        let text = render_twice(&mut state);
        assert!(text.contains("Photochemistry toolbox"), "{expected}");
        assert!(text.contains("Input files"), "{expected}");
        assert!(text.contains(expected), "{expected}");
        assert!(text.contains("Run analysis"), "{expected}");
        assert!(!text.contains("cm⁻¹"), "missing-glyph unit in {expected}");
    }
}

#[test]
fn photochemistry_window_shell_renders() {
    let ctx = egui::Context::default();
    let uvvis = crate::uvvis::UvVisState::default();
    let mut state = VibronicState::default();
    state.open = true;
    let _ = shell_frame(&ctx, &mut state, &uvvis);
    let (output, rect) = shell_frame(&ctx, &mut state, &uvvis);
    let rect = rect.expect("the open window returns its rectangle");
    assert!(
        (rect.width() - 720.0).abs() < 0.5,
        "unexpected default width: {rect:?}"
    );
    let text = rendered_text(&output);
    for expected in [
        "Photochemistry & Vibronic Analysis",
        "Photochemistry toolbox",
        "1. Analysis type",
        "2. Input files",
    ] {
        assert!(text.contains(expected), "missing {expected:?}");
    }
}

#[test]
fn resonance_raman_has_dedicated_controls() {
    let mut state = VibronicState::default();
    state.open = true;
    state.settings.kind = AnalysisKind::Spectrum;
    state.settings.spectrum.process = Process::Raman;
    let text = render_twice(&mut state);
    for expected in [
        "Resonance Raman",
        "Laser wavelengths (nm)",
        "Overtones / combinations",
        "Transition dipole (a.u.), x / y / z",
        "Transition properties",
        "Backend & resources",
        "Maximum time-grid points",
    ] {
        assert!(text.contains(expected), "missing {expected:?}");
    }
    assert!(!text.contains("cm⁻¹"));
}

#[test]
fn internal_optical_backend_keeps_time_grid_controls() {
    let mut state = VibronicState::default();
    state.open = true;
    state.settings.kind = AnalysisKind::Spectrum;
    state.settings.spectrum.process = Process::Absorption;
    state.settings.spectrum.engine = Engine::Internal;
    let text = render_twice(&mut state);
    for expected in ["Maximum time-grid points", "Optical photon-energy prefactor"] {
        assert!(text.contains(expected), "missing {expected:?}");
    }
}

#[test]
fn orca_raman_exposes_backend_resources() {
    let mut state = VibronicState::default();
    state.open = true;
    state.settings.kind = AnalysisKind::Spectrum;
    state.settings.spectrum.process = Process::Raman;
    state.settings.spectrum.engine = Engine::Orca;
    let text = render_twice(&mut state);
    for expected in ["ORCA executable", "Multiplicity", "Functional", "Memory"] {
        assert!(text.contains(expected), "missing {expected:?}");
    }
}

#[test]
fn screen_unit_cleanup_does_not_change_export_headers() {
    assert_eq!(Axis::Wavenumber.label(), "cm⁻¹");
    assert_eq!(Axis::Wavenumber.display_label(), "cm^-1");
    let curves = vec![("calculated", vec![(1000.0, 1.0), (1100.0, 0.5)])];
    let exported_csv = csv(&curves, Axis::Wavenumber, 0.0, false);
    assert!(exported_csv.contains("# Display axis: cm⁻¹\n"));
    let exported_svg = svg(&curves, Axis::Wavenumber, "test").expect("valid test curve");
    assert!(exported_svg.contains(">cm⁻¹</text>"));
    assert!(!exported_svg.contains(">cm^-1</text>"));
}

#[test]
fn unavailable_correlation_metadata_is_not_displayed() {
    let mut spectrum = HarmonicSpectrum {
        profile: vec![],
        correlation: vec![],
        zero_zero_ev: 3.0,
        spacing_ev: 0.01,
        temperature: 0.0,
        integral: f64::NAN,
        notes: vec![],
    };
    assert!(correlation_details(&spectrum).is_empty());

    spectrum.correlation.push((0.0, C::ZERO));
    spectrum.integral = 1.25;
    let details = correlation_details(&spectrum);
    assert_eq!(details.len(), 2);
    assert_eq!(details[0], "Stored correlation samples: 1");
    assert_eq!(details[1], "Correlation weight: 1.250000");

    spectrum.integral = f64::NAN;
    let details = correlation_details(&spectrum);
    assert_eq!(details.len(), 1);
    assert!(!details[0].contains("NaN"));
}
