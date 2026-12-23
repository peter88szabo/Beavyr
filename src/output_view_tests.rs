use super::*;

fn output(text: &str) -> OutputView {
    let mut view = OutputView::new("test.out".into(), text.into());
    view.index();
    view
}

#[test]
fn full_text_and_filtered_matches_share_original_line_numbers() {
    let mut view = output("Title\r\n\r\nSCF started\r\nΔE = 1\r\n  scf converged");
    assert_eq!(view.starts.len(), 5);
    assert_eq!(view.line(1), "");
    assert_eq!(view.line(3), "ΔE = 1");
    assert_eq!(view.line(4), "  scf converged");
    view.query = "sCf".into();
    view.search();
    assert_eq!(view.matches, [2, 4]);
    assert_eq!(view.jump, Some(2));
    view.navigate(false);
    assert_eq!(view.jump, Some(4));
    view.navigate(false);
    assert_eq!(view.jump, Some(2));
    view.navigate(true);
    assert_eq!(view.jump, Some(4));
    view.matching_only = true;
    view.reveal();
    assert_eq!(view.jump, Some(1));
    assert_eq!(view.source_line(1), 4);
    view.show_line(4);
    assert_eq!(view.jump, Some(3));
    assert_eq!(view.diagnostic, Some(3));
    assert!(!view.filtered());
    assert!(view.is_open());
}

#[test]
fn reload_reindexes_and_clearing_an_empty_result_restores_the_document() {
    let mut view = output("a\nb\nc\n");
    view.query = "ef".into();
    view.matching_only = true;
    view.search();
    view.navigate(true);
    assert!(view.matches.is_empty());
    assert_eq!(view.starts.len(), 3);
    view.reload("a\nb\nc\nd\neF\n".into());
    view.index();
    assert_eq!(view.source_line(0), 4);
    view.reload("one line".into());
    view.index();
    assert!(view.matches.is_empty());
    view.query.clear();
    view.search();
    assert_eq!(view.source_line(0), 0);
    assert_eq!(view.line(0), "one line");
    assert!(!view.filtered());
}

#[test]
fn window_opens_separately_and_enter_moves_through_a_large_file() {
    let mut view = OutputView::new(
        "job.out".into(),
        format!(
            "first SCF\n{}final SCF\n",
            "a long calculation\n".repeat(12_000)
        ),
    );
    let ctx = egui::Context::default();
    let frame = |view: &mut OutputView, events| {
        let mut rect = None;
        let mut output = ctx.run_ui(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1280., 720.),
                )),
                events,
                ..Default::default()
            },
            |ui| rect = view.window(ui.ctx()),
        );
        output.textures_delta.clear();
        rect
    };
    assert!(frame(&mut view, vec![]).is_none());
    assert!(view.starts.is_empty());
    view.show();
    frame(&mut view, vec![]);
    let rect = frame(&mut view, vec![egui::Event::Text("scf".into())]).unwrap();
    assert!(rect.width() > 400. && rect.height() > 300.);
    assert_eq!(view.matches, [0, 12_001]);
    let enter = |modifiers| egui::Event::Key {
        key: egui::Key::Enter,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers,
    };
    frame(&mut view, vec![enter(egui::Modifiers::NONE)]);
    assert_eq!(view.current, 1);
    frame(&mut view, vec![enter(egui::Modifiers::SHIFT)]);
    assert_eq!(view.current, 0);
    view.open = false;
    assert!(frame(&mut view, vec![]).is_none());
    view.show();
    assert!(frame(&mut view, vec![]).is_some());
    assert_eq!(view.query, "scf");
}
