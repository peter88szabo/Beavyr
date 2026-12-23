//! Search a complete calculation output without laying out the whole document.
use crate::ui_style::{self, ResponseExt};
use bevy_egui::egui;
use std::path::PathBuf;

#[cfg(test)]
#[path = "output_view_tests.rs"]
mod tests;

pub(crate) struct OutputView {
    pub path: PathBuf,
    text: String,
    // One byte offset per source line, shared by the full and filtered views.
    starts: Vec<usize>,
    columns: usize,
    query: String,
    matches: Vec<usize>,
    current: usize,
    diagnostic: Option<usize>,
    matching_only: bool,
    open: bool,
    focus: bool,
    jump: Option<usize>,
}

impl OutputView {
    pub fn new(path: PathBuf, text: String) -> Self {
        Self {
            path,
            text,
            starts: Vec::new(),
            columns: 0,
            query: String::new(),
            matches: Vec::new(),
            current: 0,
            diagnostic: None,
            matching_only: false,
            open: false,
            focus: false,
            jump: Some(0),
        }
    }

    pub fn show(&mut self) {
        self.open = true;
        self.focus = true;
    }

    pub fn reload(&mut self, text: String) {
        self.text = text;
        self.starts.clear();
        self.columns = 0;
        let line = self.matches.get(self.current).copied();
        self.search();
        if let Some(line) = line {
            self.current = self
                .matches
                .partition_point(|&n| n < line)
                .min(self.matches.len().saturating_sub(1));
            self.reveal();
        }
    }

    pub fn is_open(&self) -> bool {
        self.open
    }

    fn index(&mut self) {
        if self.starts.is_empty() {
            let mut start = 0;
            for line in self.text.split_inclusive('\n') {
                self.starts.push(start);
                start += line.len();
                self.columns = self.columns.max(line.trim_end_matches(['\r', '\n']).len());
            }
        }
    }

    fn line(&self, index: usize) -> &str {
        let end = self
            .starts
            .get(index + 1)
            .copied()
            .unwrap_or(self.text.len());
        self.text[self.starts[index]..end].trim_end_matches(['\r', '\n'])
    }

    fn filtered(&self) -> bool {
        self.matching_only && !self.query.is_empty()
    }

    fn source_line(&self, row: usize) -> usize {
        if self.filtered() {
            self.matches[row]
        } else {
            row
        }
    }

    fn search(&mut self) {
        self.diagnostic = None;
        self.matches.clear();
        let needle = self.query.to_ascii_lowercase();
        if !needle.is_empty() {
            let mut buffer = String::new();
            for (index, line) in self.text.lines().enumerate() {
                buffer.clear();
                buffer.push_str(line);
                buffer.make_ascii_lowercase();
                if buffer.contains(&needle) {
                    self.matches.push(index);
                }
            }
        }
        self.current = 0;
        self.reveal();
    }

    fn reveal(&mut self) {
        self.jump = Some(if self.filtered() {
            self.current
        } else {
            self.matches.get(self.current).copied().unwrap_or(0)
        });
    }

    fn navigate(&mut self, previous: bool) {
        let count = self.matches.len();
        if count > 0 {
            self.current = (self.current + if previous { count - 1 } else { 1 }) % count;
            self.reveal();
        }
    }

    pub fn show_line(&mut self, number: usize) {
        self.show();
        self.matching_only = false;
        self.query.clear();
        self.search();
        self.diagnostic = Some(number.saturating_sub(1));
        self.jump = self.diagnostic;
    }

    pub fn window(&mut self, ctx: &egui::Context) -> Option<egui::Rect> {
        if !self.open {
            return None;
        }
        let mut open = true;
        let focus = self.focus;
        let viewport = ctx.viewport_rect();
        let size = egui::vec2(
            (viewport.width() - 560.).clamp(480., 960.),
            (viewport.height() - 140.).clamp(260., 680.),
        );
        let window = egui::Window::new("Search output")
            .id(egui::Id::new("calculation_file_viewer"))
            .frame(ui_style::window_frame(ctx))
            .open(&mut open)
            .collapsible(false)
            .default_pos([62., 18.])
            .default_size(size)
            .min_size([320., 210.])
            .resizable(true)
            .show(ctx, |ui| {
                ui_style::modern(ui);
                self.index();
                self.controls(ui);
                self.document(ui);
            });
        self.open = open;
        window.map(|w| {
            if focus {
                ctx.move_to_top(w.response.layer_id);
            }
            w.response.rect
        })
    }

    fn controls(&mut self, ui: &mut egui::Ui) {
        let filename = self.path.file_name().unwrap_or_default().to_string_lossy();
        ui.add(egui::Label::new(egui::RichText::new(filename).strong()).truncate())
            .on_hover_text(self.path.display().to_string());
        ui.horizontal_wrapped(|ui| {
            let id = ui.make_persistent_id("find_in_output");
            let mut previous = false;
            let mut next = false;
            if ui.memory(|m| m.has_focus(id)) {
                previous =
                    ui.input_mut(|i| i.consume_key(egui::Modifiers::SHIFT, egui::Key::Enter));
                next = ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Enter));
            }
            let edit = ui.add(
                egui::TextEdit::singleline(&mut self.query)
                    .id(id)
                    .hint_text("Find in output")
                    .desired_width((ui.available_width() - 250.).clamp(150., 380.)),
            );
            if std::mem::take(&mut self.focus) {
                edit.request_focus();
            }
            if edit.changed() {
                self.search();
            }
            let found = !self.matches.is_empty();
            previous |= ui
                .add_enabled(found, egui::Button::new("Previous"))
                .on_hover_text("Previous matching line (Shift+Enter)")
                .clicked_once();
            next |= ui
                .add_enabled(found, egui::Button::new("Next"))
                .on_hover_text("Next matching line (Enter)")
                .clicked_once();
            if previous || next {
                self.navigate(previous);
                edit.request_focus();
            }
            if ui
                .add_enabled(!self.query.is_empty(), egui::Button::new("Clear"))
                .clicked_once()
            {
                self.query.clear();
                self.search();
                edit.request_focus();
            }
        });
        ui.horizontal_wrapped(|ui| {
            if ui
                .checkbox(&mut self.matching_only, "Matching lines only")
                .changed()
            {
                self.reveal();
            }
            if self.query.is_empty() {
                ui.weak(format!("{} lines", self.starts.len()));
            } else if let Some(line) = self.matches.get(self.current) {
                ui.label(format!(
                    "{} of {} · Line {}",
                    self.current + 1,
                    self.matches.len(),
                    line + 1
                ));
            } else {
                ui.weak("No matches");
            }
        });
    }

    fn document(&mut self, ui: &mut egui::Ui) {
        ui.spacing_mut().item_spacing.y = 2.;
        let height = ui.text_style_height(&egui::TextStyle::Monospace);
        let font = egui::TextStyle::Monospace.resolve(ui.style());
        let cell = ui.fonts_mut(|f| f.glyph_width(&font, '0'));
        let digits = self.starts.len().to_string().len().max(3);
        let rows = if self.filtered() {
            self.matches.len()
        } else {
            self.starts.len()
        };
        let mut area = egui::ScrollArea::both()
            .id_salt("output_file_text")
            .auto_shrink([false; 2]);
        let needle = self.query.to_ascii_lowercase();
        if let Some(row) = self.jump.take() {
            let row = row.min(rows.saturating_sub(1));
            let column = self
                .matches
                .get(self.current)
                .and_then(|&line| {
                    let text = self.line(line);
                    text.to_ascii_lowercase()
                        .find(&needle)
                        .map(|p| text[..p].chars().count())
                })
                .unwrap_or(0);
            let x = ((column + digits + 4) as f32 * cell - ui.available_width() * 0.6).max(0.);
            let y = row.saturating_sub(3) as f32 * (height + ui.spacing().item_spacing.y);
            area = area.scroll_offset(egui::vec2(x, y));
        }
        area.show_rows(ui, height, rows, |ui, range| {
            // Keep the horizontal range stable as wide tables leave the viewport.
            ui.set_min_width((digits + 3 + self.columns) as f32 * cell);
            for row in range {
                let line = self.source_line(row);
                let mut text =
                    egui::RichText::new(format!("{:>digits$}   {}", line + 1, self.line(line)))
                        .monospace();
                if self.matches.get(self.current) == Some(&line) || self.diagnostic == Some(line) {
                    text = text
                        .background_color(ui.visuals().selection.bg_fill)
                        .strong();
                } else if !self.filtered() && self.matches.binary_search(&line).is_ok() {
                    text = text.background_color(ui.visuals().widgets.hovered.bg_fill);
                }
                ui.add(
                    egui::Label::new(text)
                        .wrap_mode(egui::TextWrapMode::Extend)
                        .selectable(true),
                );
            }
        });
    }
}
