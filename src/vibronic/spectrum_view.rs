//! Display transformations leave computed spectra unchanged and exportable.
//!
//! These views preserve sampled y values under axis conversion; optional peak
//! normalization rescales y and destroys integrated-area information. They do
//! not apply a density Jacobian or area normalization. Calculated
//! optical profiles, Raman profiles, native ORCA data, and experimental overlays
//! do not share one universal y convention, so the UI, CSV, and SVG label the
//! result as visualization-only. For a true density, `D_u = D_E / |du/dE|`;
//! applying that blindly here would be incorrect.
use super::{thermal_spectrum::HarmonicSpectrum, CM1_TO_AU, HARTREE_TO_EV};
use bevy_egui::egui;
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Axis {
    #[default]
    Ev,
    Wavenumber,
    Wavelength,
}
impl Axis {
    pub fn label(self) -> &'static str {
        match self {
            Self::Ev => "eV",
            Self::Wavenumber => "cm⁻¹",
            Self::Wavelength => "nm",
        }
    }
    /// Screen labels avoid a superscript-minus glyph missing from egui's
    /// bundled font. Export headers retain `label()` for compatibility.
    pub fn display_label(self) -> &'static str {
        match self {
            Self::Wavenumber => "cm^-1",
            _ => self.label(),
        }
    }
    pub fn from_ev(self, x: f64) -> f64 {
        match self {
            Self::Ev => x,
            Self::Wavenumber => x / (CM1_TO_AU * HARTREE_TO_EV),
            Self::Wavelength => 1239.841984332 / x,
        }
    }
    pub fn to_ev(self, x: f64) -> f64 {
        match self {
            Self::Ev => x,
            Self::Wavenumber => x * CM1_TO_AU * HARTREE_TO_EV,
            Self::Wavelength => 1239.841984332 / x,
        }
    }
}
#[derive(Default)]
pub struct View {
    pub axis: Axis,
    pub experimental_axis: Axis,
    pub shift_ev: f64,
    pub experimental: Vec<(f64, f64)>,
    pub experimental_name: String,
    pub normalise: bool,
    pub selected: usize,
    pub is_raman: bool,
    pub initialised: bool,
}
impl View {
    pub fn initialise(&mut self, raman: bool) {
        if self.initialised && self.is_raman != raman {
            self.experimental.clear();
        }
        self.is_raman = raman;
        self.experimental_axis = if raman { Axis::Wavenumber } else { Axis::Ev };
        self.axis = if raman { Axis::Wavenumber } else { Axis::Ev };
        self.shift_ev = 0.;
        self.selected = 0;
        self.normalise = true;
        self.initialised = true;
    }
}
pub fn parse_experimental(text: &str, axis: Axis) -> Result<Vec<(f64, f64)>, String> {
    let mut rows = vec![];
    let mut header = false;
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line
            .split(|c: char| c == ',' || c == ';' || c.is_whitespace())
            .filter(|s| !s.is_empty())
            .collect();
        if fields.len() != 2 {
            return Err(format!(
                "Experimental spectrum line {} needs two columns",
                i + 1
            ));
        }
        let (x, y) = match (fields[0].parse::<f64>(), fields[1].parse::<f64>()) {
            (Ok(x), Ok(y)) => (x, y),
            _ if rows.is_empty() && !header => {
                header = true;
                continue;
            }
            _ => return Err(format!("Invalid experimental spectrum line {}", i + 1)),
        };
        if !x.is_finite() || !y.is_finite() || x < 0. || (axis == Axis::Wavelength && x == 0.) {
            return Err(format!(
                "Invalid experimental spectrum values on line {}",
                i + 1
            ));
        }
        let energy = axis.to_ev(x);
        if !energy.is_finite() {
            return Err(format!(
                "Experimental axis value on line {} is outside the finite eV range",
                i + 1
            ));
        }
        rows.push((energy, y));
    }
    if rows.len() < 2 {
        return Err("Experimental spectrum needs at least two numeric rows".into());
    }
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(rows)
}
pub fn displayed(
    points: &[(f64, f64)],
    axis: Axis,
    shift: f64,
    normalise: bool,
) -> Result<Vec<(f64, f64)>, String> {
    if !shift.is_finite() {
        return Err("Display energy shift must be finite".into());
    }
    if points
        .iter()
        .any(|&(x, y)| !x.is_finite() || !y.is_finite())
    {
        return Err("Display points must have finite axes and intensities".into());
    }
    let scale = if normalise {
        points
            .iter()
            .map(|p| p.1.abs())
            .fold(0_f64, f64::max)
            .max(1e-300)
    } else {
        1.
    };
    if !scale.is_finite() || scale <= 0.0 {
        return Err("Display normalization scale must be finite and positive".into());
    }
    let mut out = Vec::with_capacity(points.len());
    for &(x, y) in points {
        let shifted = x + shift;
        if !shifted.is_finite() {
            return Err("Display energy shift produced a non-finite axis".into());
        }
        if axis == Axis::Wavelength && shifted <= 0.0 {
            continue;
        }
        let converted = axis.from_ev(shifted);
        let intensity = y / scale;
        if !converted.is_finite() || !intensity.is_finite() {
            return Err("Display axis conversion produced non-finite data".into());
        }
        out.push((converted, intensity));
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    if out.is_empty() {
        return Err("Display axis conversion produced no plottable points".into());
    }
    Ok(out)
}
fn visible(points: &[(f64, f64)]) -> &[(f64, f64)] {
    let peak = points.iter().map(|p| p.1.abs()).fold(0_f64, f64::max);
    let first = points
        .iter()
        .position(|p| p.1.abs() > peak * 1e-5)
        .unwrap_or(0);
    let last = points
        .iter()
        .rposition(|p| p.1.abs() > peak * 1e-5)
        .map(|n| n + 1)
        .unwrap_or(points.len());
    &points[first.saturating_sub(5)..(last + 5).min(points.len())]
}
pub fn csv(curves: &[(&str, Vec<(f64, f64)>)], axis: Axis, shift: f64, normalised: bool) -> String {
    use std::fmt::Write;
    let mut out = format!(
        "# Display axis: {}\n# Calculated energy shift_eV: {shift:.10}\n# Peak-normalised: {normalised}\n# Visualization only: axis conversion leaves sampled y values unchanged; optional peak normalization rescales y and destroys integrated-area information; no density Jacobian or area normalization is applied.\n",
        axis.label()
    );
    for (label, points) in curves {
        let _ = writeln!(out, "# {label}\nx,intensity");
        for (x, y) in points {
            let _ = writeln!(out, "{x:.10},{y:.12e}");
        }
    }
    out
}
fn bounds(
    curves: &[(&str, Vec<(f64, f64)>)],
) -> Result<(f64, f64, f64, f64), String> {
    let mut b = (f64::INFINITY, f64::NEG_INFINITY, 0_f64, 0_f64);
    let mut has_points = false;
    for (_, points) in curves {
        for &(x, y) in points {
            if !x.is_finite() || !y.is_finite() {
                return Err("Spectrum display bounds require finite points".into());
            }
            has_points = true;
            b.0 = b.0.min(x);
            b.1 = b.1.max(x);
            b.2 = b.2.min(y);
            b.3 = b.3.max(y);
        }
    }
    if !has_points {
        return Err("Spectrum display has no points to plot or export".into());
    }
    b.1 = b.1.max(b.0 + 1e-9);
    b.3 = b.3.max(b.2 + 1e-12);
    let x_span = b.1 - b.0;
    let y_span = b.3 - b.2;
    if !x_span.is_finite()
        || x_span <= 0.0
        || !y_span.is_finite()
        || y_span <= 0.0
    {
        return Err("Spectrum display bounds must have finite, positive axis spans".into());
    }
    Ok(b)
}
fn interpolate(lo: f64, hi: f64, fraction: f64) -> Result<f64, String> {
    if fraction <= 0.0 {
        return Ok(lo);
    }
    if fraction >= 1.0 {
        return Ok(hi);
    }
    // Multiply by a fraction in [0, 1] before adding the lower endpoint.
    // This avoids the overflow in `(hi - lo) * k / n` for large finite spans.
    let value = lo + (hi - lo) * fraction;
    if value.is_finite() {
        Ok(value)
    } else {
        Err("Spectrum display tick interpolation produced non-finite data".into())
    }
}
fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
pub fn svg(
    curves: &[(&str, Vec<(f64, f64)>)],
    axis: Axis,
    title: &str,
) -> Result<String, String> {
    use std::fmt::Write;
    let (lo, hi, bottom, top) = bounds(curves)?;
    let mut s=format!("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1000\" height=\"640\" viewBox=\"0 0 1000 640\"><rect width=\"1000\" height=\"640\" fill=\"white\"/><g font-family=\"sans-serif\" font-size=\"16\" fill=\"black\"><text x=\"80\" y=\"30\">{}</text><path d=\"M80 65V565H960\" fill=\"none\" stroke=\"black\"/>",escape(title));
    for k in 0..=5 {
        let fraction = k as f64 / 5.;
        let x = interpolate(lo, hi, fraction)?;
        let y = interpolate(bottom, top, fraction)?;
        let _=write!(s,"<text x=\"{}\" y=\"590\" text-anchor=\"middle\">{x:.3}</text><text x=\"72\" y=\"{}\" text-anchor=\"end\">{y:.3}</text>",80+176*k,570-100*k);
    }
    for (k, (label, points)) in curves.iter().enumerate() {
        let color = if k == 0 { "#1261a0" } else { "#c33d22" };
        let data = points
            .iter()
            .map(|(x, y)| {
                format!(
                    "{:.3},{:.3}",
                    80. + (x - lo) / (hi - lo) * 880.,
                    565. - (y - bottom) / (top - bottom) * 500.
                )
            })
            .collect::<Vec<_>>()
            .join(" ");
        let _=write!(s,"<polyline fill=\"none\" stroke=\"{color}\" stroke-width=\"1.5\" points=\"{data}\"/><text x=\"{}\" y=\"54\" fill=\"{color}\">{}</text>",80+k*440,escape(label));
    }
    let _ = write!(
        s,
        "<text x=\"520\" y=\"625\" text-anchor=\"middle\">{}</text><text x=\"960\" y=\"625\" text-anchor=\"end\" font-size=\"12\">visualization only; no density Jacobian</text><text x=\"960\" y=\"610\" text-anchor=\"end\" font-size=\"12\">optional peak normalization destroys integrated area</text></g></svg>",
        axis.label()
    );
    Ok(s)
}
pub fn plot(ui: &mut egui::Ui, curves: &[(&str, Vec<(f64, f64)>)], axis: Axis) {
    let (lo, hi, bottom, top) = match bounds(curves) {
        Ok(bounds) => bounds,
        Err(error) => {
            ui.colored_label(egui::Color32::from_rgb(220, 80, 80), error);
            return;
        }
    };
    let ticks = (0..=4)
        .map(|k| interpolate(lo, hi, k as f64 / 4.0))
        .collect::<Result<Vec<_>, _>>();
    let ticks = match ticks {
        Ok(ticks) => ticks,
        Err(error) => {
            ui.colored_label(egui::Color32::from_rgb(220, 80, 80), error);
            return;
        }
    };
    let y_ticks = (0..=4)
        .map(|k| interpolate(bottom, top, k as f64 / 4.0))
        .collect::<Result<Vec<_>, _>>();
    let y_ticks = match y_ticks {
        Ok(ticks) => ticks,
        Err(error) => {
            ui.colored_label(egui::Color32::from_rgb(220, 80, 80), error);
            return;
        }
    };
    let whole_width = ui.available_width().max(320.0);
    let font = egui::FontId::proportional(12.0);
    let legend_width = (whole_width - 58.0).max(80.0);
    let legends = curves
        .iter()
        .enumerate()
        .map(|(k, (label, _))| {
            let color = super::plot::series_color(k);
            let galley = ui.painter().layout(
                (*label).to_owned(),
                font.clone(),
                color,
                legend_width,
            );
            (color, galley)
        })
        .collect::<Vec<_>>();
    let legend_height = legends
        .iter()
        .map(|(_, galley)| galley.size().y + 4.0)
        .sum::<f32>();
    let whole_height = 340.0 + (legend_height - 18.0).max(0.0);
    let (whole, response) = ui.allocate_exact_size(
        egui::vec2(whole_width, whole_height),
        egui::Sense::hover(),
    );
    let painter = ui.painter_at(whole);
    let text = ui.visuals().text_color();
    let grid = text.gamma_multiply(0.16);
    painter.rect_filled(
        whole,
        egui::CornerRadius::same(8),
        ui.visuals().faint_bg_color,
    );
    let mut legend_y = whole.top() + 8.0;
    for (color, galley) in legends {
        let height = galley.size().y;
        let legend = egui::pos2(whole.left() + 12.0, legend_y);
        painter.line_segment(
            [legend + egui::vec2(0.0, 6.0), legend + egui::vec2(20.0, 6.0)],
            egui::Stroke::new(2.0, color),
        );
        painter.galley(legend + egui::vec2(26.0, 0.0), galley, color);
        legend_y += height + 4.0;
    }
    let rect = egui::Rect::from_min_max(
        whole.min + egui::vec2(70.0, 20.0 + legend_height),
        whole.max - egui::vec2(20.0, 52.0),
    );
    let tick_font = egui::FontId::monospace(11.0);
    let position = |x: f64, y: f64| {
        egui::pos2(
            rect.left() + ((x - lo) / (hi - lo)) as f32 * rect.width(),
            rect.bottom() - ((y - bottom) / (top - bottom)) as f32 * rect.height(),
        )
    };

    for x in ticks {
        let px = position(x, bottom).x;
        painter.line_segment(
            [egui::pos2(px, rect.top()), egui::pos2(px, rect.bottom())],
            egui::Stroke::new(1.0, grid),
        );
        painter.text(
            egui::pos2(px, rect.bottom() + 6.0),
            egui::Align2::CENTER_TOP,
            super::plot::tick_label(x, hi - lo),
            tick_font.clone(),
            text,
        );
    }
    for y in y_ticks {
        let py = position(lo, y).y;
        painter.line_segment(
            [egui::pos2(rect.left(), py), egui::pos2(rect.right(), py)],
            egui::Stroke::new(1.0, grid),
        );
        painter.text(
            egui::pos2(rect.left() - 7.0, py),
            egui::Align2::RIGHT_CENTER,
            super::plot::tick_label(y, top - bottom),
            tick_font.clone(),
            text,
        );
    }
    painter.rect_stroke(
        rect,
        0.0,
        egui::Stroke::new(1.0, text.gamma_multiply(0.55)),
        egui::StrokeKind::Outside,
    );
    painter.text(
        egui::pos2(rect.center().x, whole.bottom() - 5.0),
        egui::Align2::CENTER_BOTTOM,
        axis.display_label(),
        font.clone(),
        text,
    );
    let mut hover = String::new();
    for (k, (label, points)) in curves.iter().enumerate() {
        let color = super::plot::series_color(k);
        // Retain each pixel column's extrema to preserve narrow peaks.
        let cols = rect.width().ceil() as usize;
        let mut bins = vec![None::<(f64, f64, f64)>; cols + 1];
        for &(x, y) in points {
            let at = (((x - lo) / (hi - lo)) * cols as f64).round() as usize;
            let b = &mut bins[at.min(cols)];
            *b = Some(match *b {
                Some((x, a, b)) => (x, a.min(y), b.max(y)),
                None => (x, y, y),
            });
        }
        let vertices = bins
            .into_iter()
            .flatten()
            .flat_map(|(x, a, b)| [position(x, a), position(x, b)])
            .collect();
        painter.add(egui::Shape::line(vertices, egui::Stroke::new(2.0, color)));
        if let Some(pos) = response.hover_pos().filter(|p| rect.contains(*p)) {
            let x = lo + (pos.x - rect.left()) as f64 / rect.width() as f64 * (hi - lo);
            if let Some(&(x, y)) = points
                .iter()
                .min_by(|a, b| (a.0 - x).abs().total_cmp(&(b.0 - x).abs()))
            {
                let point = position(x, y);
                painter.circle_filled(point, 3.5, color);
                painter.circle_stroke(point, 6.0, egui::Stroke::new(1.5, text));
                hover.push_str(&format!(
                    "{label}: {x:.6} {} · {y:.8}\n",
                    axis.display_label()
                ));
            }
        }
    }
    if !hover.is_empty() {
        response.on_hover_text(hover);
    }
}

pub(super) fn correlation_details(spectrum: &HarmonicSpectrum) -> Vec<String> {
    let mut details = Vec::new();
    if !spectrum.correlation.is_empty() {
        details.push(format!(
            "Stored correlation samples: {}",
            spectrum.correlation.len()
        ));
    }
    if spectrum.integral.is_finite() {
        details.push(format!("Correlation weight: {:.6}", spectrum.integral));
    }
    details
}

pub fn results(ui: &mut egui::Ui, view: &mut View, spectra: &[(String, HarmonicSpectrum)]) {
    use crate::ui_style::{self, ResponseExt};
    if spectra.is_empty() {
        return;
    }
    view.selected = view.selected.min(spectra.len() - 1);

    ui_style::group(ui, "Spectrum display", |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label("Series");
            egui::ComboBox::from_id_salt("vibronic_plot_series")
                .selected_text(&spectra[view.selected].0)
                .show_ui(ui, |ui| {
                    for (i, (name, _)) in spectra.iter().enumerate() {
                        ui.selectable_value(&mut view.selected, i, name);
                    }
                });
            ui.separator();
            ui.label("Axis");
            for axis in [Axis::Ev, Axis::Wavenumber, Axis::Wavelength] {
                if view.is_raman && axis == Axis::Wavelength {
                    continue;
                }
                if super::ui::tab(ui, view.axis == axis, axis.display_label(), 76.0).clicked_once() {
                    view.axis = axis;
                }
            }
        });
        ui.horizontal_wrapped(|ui| {
            ui.checkbox(&mut view.normalise, "Normalize peaks");
            ui.separator();
            ui.label("Calculated shift");
            if view.is_raman {
                let mut shift = Axis::Wavenumber.from_ev(view.shift_ev);
                if ui
                    .add(egui::DragValue::new(&mut shift).speed(1.0).suffix(" cm^-1"))
                    .changed()
                {
                    view.shift_ev = Axis::Wavenumber.to_ev(shift);
                }
            } else {
                ui.add(
                    egui::DragValue::new(&mut view.shift_ev)
                        .speed(0.001)
                        .suffix(" eV"),
                );
            }
            if ui.button("Reset shift").clicked_once() {
                view.shift_ev = 0.0;
            }
        });
    });
    ui.add_space(8.0);
    ui_style::collapsible_group(
        ui,
        "Experimental overlay",
        !view.experimental.is_empty(),
        |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label("Input axis");
                for axis in [Axis::Ev, Axis::Wavenumber, Axis::Wavelength] {
                    if view.is_raman && axis == Axis::Wavelength {
                        continue;
                    }
                    if super::ui::tab(ui, view.experimental_axis == axis, axis.display_label(), 76.0)
                        .clicked_once()
                    {
                        view.experimental_axis = axis;
                    }
                }
            });
            ui.horizontal_wrapped(|ui| {
                if ui.button("Load spectrum…").clicked_once() {
                    if let Some(path) = rfd::FileDialog::new().pick_file() {
                        match std::fs::read_to_string(&path)
                            .map_err(|e| e.to_string())
                            .and_then(|text| parse_experimental(&text, view.experimental_axis))
                        {
                            Ok(data) => {
                                view.experimental = data;
                                view.experimental_name = path
                                    .file_name()
                                    .unwrap_or_default()
                                    .to_string_lossy()
                                    .into_owned();
                            }
                            Err(e) => {
                                crate::runtime_warning::push(ui.ctx(), "Experimental spectrum", &e)
                            }
                        }
                    }
                }
                if !view.experimental.is_empty() && ui.button("Remove overlay").clicked_once() {
                    view.experimental.clear();
                }
                if !view.experimental_name.is_empty() && !view.experimental.is_empty() {
                    ui.weak(&view.experimental_name);
                }
            });
            ui.weak("Two numeric columns: axis value and intensity. Comma, semicolon, and whitespace separators are accepted.");
        },
    );

    let (label, spectrum) = &spectra[view.selected];
    let calculated = match displayed(&spectrum.profile, view.axis, view.shift_ev, view.normalise) {
        Ok(points) => points,
        Err(error) => {
            crate::runtime_warning::push(ui.ctx(), "Spectrum display", &error);
            return;
        }
    };
    let mut curves = vec![(label.as_str(), visible(&calculated).to_vec())];
    if !view.experimental.is_empty() {
        match displayed(&view.experimental, view.axis, 0.0, view.normalise) {
            Ok(points) => curves.push((view.experimental_name.as_str(), points)),
            Err(error) => {
                crate::runtime_warning::push(ui.ctx(), "Experimental spectrum display", &error);
                return;
            }
        }
    }
    ui.add_space(8.0);
    ui.weak(
        "Display only: axis conversion preserves sampled y values; optional peak normalization rescales intensity.",
    );
    ui_style::group(ui, "", |ui| {
        plot(ui, &curves, view.axis);
    });
    ui.add_space(6.0);
    ui.horizontal_wrapped(|ui| {
        if ui
            .add(ui_style::primary("Save figure…"))
            .clicked_once()
        {
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name("vibronic_spectrum.svg")
                .add_filter("SVG", &["svg"])
                .save_file()
            {
                match svg(&curves, view.axis, label) {
                    Ok(figure) => {
                        if let Err(e) = std::fs::write(path, figure) {
                            crate::runtime_warning::push(ui.ctx(), "Save figure", &e.to_string());
                        }
                    }
                    Err(error) => {
                        crate::runtime_warning::push(ui.ctx(), "Save figure", &error);
                    }
                }
            }
        }
        if ui.button("Copy displayed data").clicked_once() {
            ui.ctx()
                .copy_text(csv(&curves, view.axis, view.shift_ev, view.normalise));
        }
        if ui.button("Save displayed data…").clicked_once() {
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name("vibronic_display.csv")
                .save_file()
            {
                if let Err(e) =
                    std::fs::write(path, csv(&curves, view.axis, view.shift_ev, view.normalise))
                {
                    crate::runtime_warning::push(ui.ctx(), "Save displayed data", &e.to_string());
                }
            }
        }
    });
    egui::CollapsingHeader::new(egui::RichText::new("Calculation & normalization details").strong())
        .default_open(false)
        .show(ui, |ui| {
            ui.label(format!(
                "0–0: {:.6} eV · {:.2} K",
                spectrum.zero_zero_ev, spectrum.temperature
            ));
            for detail in correlation_details(spectrum) {
                ui.label(detail);
            }
            for note in &spectrum.notes {
                ui.label(note);
            }
            ui.weak("Visualization only: axis conversion leaves sampled y values unchanged; optional peak normalization rescales y and destroys integrated-area information; no density Jacobian or area normalization is applied. Raw computed data remain unchanged.");
        });
}
