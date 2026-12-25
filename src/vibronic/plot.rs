//! Small interactive plots with numerical hover readouts.
use super::Duschinsky;
use bevy_egui::egui;

pub(super) fn series_color(index: usize) -> egui::Color32 {
    match index % 4 {
        0 => egui::Color32::from_rgb(104, 174, 255),
        1 => egui::Color32::from_rgb(240, 125, 80),
        2 => egui::Color32::from_rgb(80, 195, 130),
        _ => egui::Color32::from_rgb(190, 140, 240),
    }
}

pub(super) fn tick_label(value: f64, span: f64) -> String {
    let precision = if span >= 100.0 {
        0
    } else if span >= 10.0 {
        1
    } else {
        2
    };
    format!("{value:.precision$}")
}

pub fn curve(ui: &mut egui::Ui, points: &[(f64, f64)], x_label: &str, y_label: &str, sticks: bool) {
    if points.is_empty() {
        return;
    }
    let (whole, response) = ui.allocate_exact_size(
        egui::vec2(ui.available_width().max(320.0), 300.0),
        egui::Sense::hover(),
    );
    let painter = ui.painter_at(whole);
    let text = ui.visuals().text_color();
    let grid = text.gamma_multiply(0.16);
    let border = text.gamma_multiply(0.55);
    painter.rect_filled(whole, egui::CornerRadius::same(8), ui.visuals().faint_bg_color);

    let rect = egui::Rect::from_min_max(
        whole.min + egui::vec2(66.0, 42.0),
        whole.max - egui::vec2(20.0, 48.0),
    );
    let font = egui::FontId::proportional(12.0);
    let tick_font = egui::FontId::monospace(11.0);
    let xmin = points.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
    let xmax = points
        .iter()
        .map(|p| p.0)
        .fold(f64::NEG_INFINITY, f64::max)
        .max(xmin + 1e-9);
    let ymax = points.iter().map(|p| p.1).fold(0_f64, f64::max).max(1e-12);
    let x_span = xmax - xmin;
    let pos = |x: f64, y: f64| {
        egui::pos2(
            rect.left() + ((x - xmin) / x_span) as f32 * rect.width(),
            rect.bottom() - (y / ymax) as f32 * rect.height(),
        )
    };

    painter.text(
        whole.left_top() + egui::vec2(12.0, 10.0),
        egui::Align2::LEFT_TOP,
        y_label,
        egui::FontId::proportional(13.0).clone(),
        text,
    );
    for k in 0..=4 {
        let fraction = k as f64 / 4.0;
        let x = xmin + x_span * fraction;
        let y = ymax * fraction;
        let px = pos(x, 0.0).x;
        let py = pos(xmin, y).y;
        painter.line_segment(
            [egui::pos2(px, rect.top()), egui::pos2(px, rect.bottom())],
            egui::Stroke::new(1.0, grid),
        );
        painter.line_segment(
            [egui::pos2(rect.left(), py), egui::pos2(rect.right(), py)],
            egui::Stroke::new(1.0, grid),
        );
        painter.text(
            egui::pos2(px, rect.bottom() + 6.0),
            egui::Align2::CENTER_TOP,
            tick_label(x, x_span),
            tick_font.clone(),
            text,
        );
        painter.text(
            egui::pos2(rect.left() - 7.0, py),
            egui::Align2::RIGHT_CENTER,
            tick_label(y, ymax),
            tick_font.clone(),
            text,
        );
    }
    painter.rect_stroke(
        rect,
        0.0,
        egui::Stroke::new(1.0, border),
        egui::StrokeKind::Outside,
    );
    painter.text(
        egui::pos2(rect.center().x, whole.bottom() - 5.0),
        egui::Align2::CENTER_BOTTOM,
        x_label,
        font,
        text,
    );

    let stroke = egui::Stroke::new(1.8, series_color(0));
    if sticks {
        for &(x, y) in points {
            let top = pos(x, y);
            painter.line_segment([pos(x, 0.0), top], stroke);
            if points.len() <= 300 {
                painter.circle_filled(top, 2.2, stroke.color);
            }
        }
    } else {
        // Preserve extrema per screen column, avoiding hundreds of thousands
        // of vertices while retaining narrow spectral peaks.
        let columns = rect.width().ceil().max(1.0) as usize;
        let mut bins = vec![None::<(f64, f64, f64)>; columns + 1];
        for &(x, y) in points {
            let i = (((x - xmin) / x_span) * columns as f64).round() as usize;
            let b = &mut bins[i.min(columns)];
            *b = Some(match *b {
                Some((x, lo, hi)) => (x, lo.min(y), hi.max(y)),
                None => (x, y, y),
            });
        }
        let vertices = bins
            .into_iter()
            .flatten()
            .flat_map(|(x, lo, hi)| [pos(x, lo), pos(x, hi)])
            .collect::<Vec<_>>();
        painter.add(egui::Shape::line(vertices, egui::Stroke::new(2.0, stroke.color)));
    }
    if let Some(p) = response.hover_pos().filter(|p| rect.contains(*p)) {
        let x = xmin + (p.x - rect.left()) as f64 / rect.width() as f64 * x_span;
        if let Some(&(px, py)) = points
            .iter()
            .min_by(|a, b| (a.0 - x).abs().total_cmp(&(b.0 - x).abs()))
        {
            let point = pos(px, py);
            painter.circle_filled(point, 3.5, stroke.color);
            painter.circle_stroke(
                point,
                6.0,
                egui::Stroke::new(1.5, ui.visuals().text_color()),
            );
            response.on_hover_text(format!("{x_label}: {px:.6}\n{y_label}: {py:.8}"));
        }
    }
}

pub fn texture(ctx: &egui::Context, d: &Duschinsky) -> egui::TextureHandle {
    let (rows, cols) = d.rotation.dim();
    let pixels = d
        .rotation
        .iter()
        .map(|v| {
            let t = (v * v).clamp(0.0, 1.0) as f32;
            egui::Color32::from_rgb(
                (15.0 + 240.0 * t) as u8,
                (25.0 + 165.0 * t) as u8,
                (55.0 + 15.0 * t) as u8,
            )
        })
        .collect();
    ctx.load_texture(
        "duschinsky_overlap",
        egui::ColorImage::new([cols, rows], pixels),
        egui::TextureOptions::NEAREST,
    )
}

pub fn matrix(ui: &mut egui::Ui, d: &Duschinsky, texture: &egui::TextureHandle) {
    ui.strong("Duschinsky overlap · J²");
    ui.weak("Rows: ground modes · columns: excited modes · dark 0 → bright 1");
    ui.add_space(4.0);
    let side = ui.available_width().clamp(240.0, 520.0);
    let response = ui.add(
        egui::Image::new(texture)
            .fit_to_exact_size(egui::vec2(side, side))
            .sense(egui::Sense::hover()),
    );
    ui.painter().rect_stroke(
        response.rect,
        0.0,
        egui::Stroke::new(1.0, ui.visuals().text_color().gamma_multiply(0.55)),
        egui::StrokeKind::Outside,
    );
    if let Some(p) = response.hover_pos() {
        let row = (((p.y - response.rect.top()) / response.rect.height() * d.rows.len() as f32)
            as usize)
            .min(d.rows.len() - 1);
        let col = (((p.x - response.rect.left()) / response.rect.width() * d.columns.len() as f32)
            as usize)
            .min(d.columns.len() - 1);
        let j = d.rotation[(row, col)];
        response.on_hover_text(format!(
            "Ground mode {}: {:.2} cm^-1\nExcited mode {}: {:.2} cm^-1\nJ = {j:.8}\nJ² = {:.8}",
            d.rows[row] + 1,
            d.row_frequencies_cm1[row],
            d.columns[col] + 1,
            d.column_frequencies_cm1[col],
            j * j
        ));
    }
}
