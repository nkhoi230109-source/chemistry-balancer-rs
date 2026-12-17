//! Cầu nối giữa giao diện Slint và lõi hoá học.
//!
//! Toàn bộ trạng thái nghiệp vụ nằm ở Rust; giao diện chỉ hiển thị các thuộc
//! tính được đẩy sang và gửi sự kiện người dùng trở lại.

use std::cell::{Cell, RefCell};
use std::rc::Rc;
use std::time::Duration;

use slint::{ComponentHandle, ModelRc, SharedString, StyledText, VecModel};

use crate::chemistry::balance::{BalancedEquation, balance};
use crate::chemistry::display::{
    MarkdownColors, format_balanced_markdown_with, format_balanced_plain,
    format_parsed_equation_markdown_with, prettify_raw,
};
use crate::chemistry::parser::parse_equation;

slint::include_modules!();

const PARSE_HINT: &str = "Gợi ý: nguyên tố viết hoa chữ cái đầu (Fe, Cl, Na), dùng → hoặc dấu = giữa hai vế, các chất ngăn cách bằng dấu +.";
const BALANCE_HINT: &str = "Gợi ý: kiểm tra mỗi nguyên tố có mặt ở cả hai vế, công thức viết đúng và tổng điện tích hai vế phù hợp.";

const COPIED_RESET: Duration = Duration::from_millis(1800);
const COPY_FAILED_RESET: Duration = Duration::from_millis(2600);

/// Trạng thái nội bộ của cửa sổ, tách khỏi phần hiển thị.
struct UiState {
    /// Phương trình đã cân bằng dạng văn bản thuần để sao chép.
    balanced_plain: RefCell<Option<String>>,
    /// Tăng mỗi lần sao chép/xoá để vô hiệu hoá bộ hẹn giờ cũ.
    copy_token: Cell<u32>,
}

impl UiState {
    fn new() -> Rc<Self> {
        Rc::new(Self {
            balanced_plain: RefCell::new(None),
            copy_token: Cell::new(0),
        })
    }

    fn next_token(&self) -> u32 {
        let token = self.copy_token.get().wrapping_add(1);
        self.copy_token.set(token);
        token
    }
}

/// Khởi chạy ứng dụng đồ hoạ.
pub fn run() -> Result<(), slint::PlatformError> {
    let ui = AppWindow::new()?;
    let state = UiState::new();

    ui.set_preview(StyledText::from_plain_text(""));
    ui.set_balanced_equation(StyledText::from_plain_text(""));
    ui.set_error_title(SharedString::from(""));
    ui.set_error_message(SharedString::from(""));
    ui.set_error_hint(SharedString::from(""));
    ui.set_balance_rows(empty_rows());

    // Người dùng gõ trong ô nhập: cập nhật xem trước và xoá kết quả cũ.
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_input_edited(move || {
            if let Some(ui) = weak.upgrade() {
                let text = ui.get_input_text().to_string();
                update_preview(&ui, &text);
                clear_feedback(&ui, &state);
            }
        });
    }

    // Nút "Cân bằng" hoặc phím Enter.
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_submit_requested(move || {
            if let Some(ui) = weak.upgrade() {
                perform_balance(&ui, &state);
            }
        });
    }

    // Nút "Xoá".
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_clear_requested(move || {
            if let Some(ui) = weak.upgrade() {
                ui.set_input_text(SharedString::from(""));
                update_preview(&ui, "");
                clear_feedback(&ui, &state);
            }
        });
    }

    // Bấm chip ví dụ: điền phương trình và cân bằng ngay.
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_example_requested(move |raw| {
            if let Some(ui) = weak.upgrade() {
                ui.set_input_text(raw.clone());
                update_preview(&ui, raw.as_str());
                perform_balance(&ui, &state);
            }
        });
    }

    // Nút "Sao chép".
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_copy_requested(move || {
            let Some(ui) = weak.upgrade() else {
                return;
            };
            let Some(text) = state.balanced_plain.borrow().clone() else {
                return;
            };

            let token = state.next_token();
            ui.set_copied(false);
            ui.set_copy_failed(false);

            if copy_to_clipboard(&text) {
                ui.set_copied(true);
                // Tự trở về trạng thái "Sao chép" sau ít lâu.
                let weak_reset = ui.as_weak();
                let state_reset = Rc::clone(&state);
                slint::Timer::single_shot(COPIED_RESET, move || {
                    if state_reset.copy_token.get() == token
                        && let Some(ui) = weak_reset.upgrade()
                    {
                        ui.set_copied(false);
                    }
                });
            } else {
                ui.set_copy_failed(true);
                // Báo lỗi ngay trên nút rồi tự trở lại bình thường.
                let weak_reset = ui.as_weak();
                let state_reset = Rc::clone(&state);
                slint::Timer::single_shot(COPY_FAILED_RESET, move || {
                    if state_reset.copy_token.get() == token
                        && let Some(ui) = weak_reset.upgrade()
                    {
                        ui.set_copy_failed(false);
                    }
                });
            }
        });
    }

    // Hệ điều hành đổi giao diện sáng/tối: vẽ lại công thức với bảng màu mới.
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_theme_changed(move || {
            if let Some(ui) = weak.upgrade() {
                if ui.get_has_result() {
                    perform_balance(&ui, &state);
                } else {
                    let text = ui.get_input_text().to_string();
                    update_preview(&ui, &text);
                }
            }
        });
    }

    ui.show()?;
    slint::run_event_loop()?;
    Ok(())
}

fn empty_rows() -> ModelRc<BalanceRow> {
    ModelRc::new(VecModel::from(Vec::<BalanceRow>::new()))
}

fn styled_markdown_or_plain(markdown: &str) -> StyledText {
    match StyledText::from_markdown(markdown) {
        Ok(styled) => styled,
        Err(_) => StyledText::from_plain_text(markdown),
    }
}

/// Cập nhật dải xem trước công thức đẹp theo nội dung đang gõ.
fn update_preview(ui: &AppWindow, text: &str) {
    if text.trim().is_empty() {
        ui.set_preview(StyledText::from_plain_text(""));
        return;
    }

    let colors = current_markdown_colors(ui);
    let preview = match parse_equation(text) {
        Ok(equation) => styled_markdown_or_plain(&format_parsed_equation_markdown_with(
            &equation, colors,
        )),
        Err(_) => StyledText::from_plain_text(&prettify_raw(text)),
    };
    ui.set_preview(preview);
}

fn current_markdown_colors(ui: &AppWindow) -> MarkdownColors {
    MarkdownColors::for_dark_mode(ui.get_dark_mode())
}

fn clear_feedback(ui: &AppWindow, state: &UiState) {
    state.next_token();
    ui.set_has_result(false);
    ui.set_has_error(false);
    ui.set_copied(false);
    ui.set_copy_failed(false);
    ui.set_balance_rows(empty_rows());
    *state.balanced_plain.borrow_mut() = None;
}

fn show_error(ui: &AppWindow, title: &str, message: &str, hint: &str, state: &UiState) {
    state.next_token();
    ui.set_has_result(false);
    ui.set_has_error(true);
    ui.set_copied(false);
    ui.set_copy_failed(false);
    ui.set_error_title(SharedString::from(title));
    ui.set_error_message(SharedString::from(message));
    ui.set_error_hint(SharedString::from(hint));
    ui.set_balance_rows(empty_rows());
    *state.balanced_plain.borrow_mut() = None;
}

fn perform_balance(ui: &AppWindow, state: &UiState) {
    let text = ui.get_input_text().to_string();
    if text.trim().is_empty() {
        show_error(
            ui,
            "Chưa có phương trình",
            "Hãy nhập một phương trình hoá học, ví dụ: Fe + O2 -> Fe2O3.",
            "",
            state,
        );
        return;
    }

    let equation = match parse_equation(&text) {
        Ok(equation) => equation,
        Err(error) => {
            show_error(
                ui,
                "Chưa đọc được phương trình",
                &error.message,
                PARSE_HINT,
                state,
            );
            return;
        }
    };

    let colors = current_markdown_colors(ui);
    ui.set_preview(styled_markdown_or_plain(
        &format_parsed_equation_markdown_with(&equation, colors),
    ));

    match balance(&equation) {
        Ok(balanced) => {
            let markdown = format_balanced_markdown_with(&equation, &balanced, colors);
            let plain = format_balanced_plain(&equation, &balanced);
            let rows = build_rows(&balanced);

            state.next_token();
            ui.set_balanced_equation(styled_markdown_or_plain(&markdown));
            ui.set_balance_rows(ModelRc::new(VecModel::from(rows)));
            ui.set_has_error(false);
            ui.set_has_result(true);
            ui.set_copied(false);
            ui.set_copy_failed(false);
            *state.balanced_plain.borrow_mut() = Some(plain);
        }
        Err(error) => {
            show_error(
                ui,
                "Chưa thể cân bằng phương trình",
                &error.to_string(),
                BALANCE_HINT,
                state,
            );
        }
    }
}

/// Dựng các dòng bảng kiểm chứng: số nguyên tử từng nguyên tố, kèm dòng
/// tổng điện tích nếu phương trình có ion.
fn build_rows(balanced: &BalancedEquation) -> Vec<BalanceRow> {
    let mut rows: Vec<BalanceRow> = balanced
        .element_balances
        .iter()
        .map(|entry| BalanceRow {
            label: entry.element.clone().into(),
            left: entry.left.to_string().into(),
            right: entry.right.to_string().into(),
        })
        .collect();

    if let Some(charge) = &balanced.charge_balance {
        rows.push(BalanceRow {
            label: SharedString::from("Điện tích"),
            left: format_signed(charge.left).into(),
            right: format_signed(charge.right).into(),
        });
    }
    rows
}

fn format_signed(value: i128) -> String {
    if value > 0 {
        format!("+{value}")
    } else {
        value.to_string()
    }
}

fn copy_to_clipboard(text: &str) -> bool {
    arboard::Clipboard::new()
        .and_then(|mut clipboard| clipboard.set_text(text.to_owned()))
        .is_ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemistry::display::{DARK_MARKDOWN_COLORS, LIGHT_MARKDOWN_COLORS};

    fn rows_for(input: &str) -> Vec<BalanceRow> {
        let equation = parse_equation(input).expect("phương trình phải đọc được");
        let balanced = balance(&equation).expect("phương trình phải cân bằng được");
        build_rows(&balanced)
    }

    fn cells(rows: &[BalanceRow]) -> Vec<(String, String, String)> {
        rows.iter()
            .map(|row| {
                (
                    row.label.to_string(),
                    row.left.to_string(),
                    row.right.to_string(),
                )
            })
            .collect()
    }

    #[test]
    fn bang_kiem_chung_cho_phan_ung_chay() {
        let rows = rows_for("CH4 + O2 -> CO2 + H2O");
        assert_eq!(
            cells(&rows),
            vec![
                ("H".into(), "4".into(), "4".into()),
                ("C".into(), "1".into(), "1".into()),
                ("O".into(), "4".into(), "4".into()),
            ]
        );
    }

    #[test]
    fn bang_kiem_chung_co_dong_dien_tich() {
        let rows = rows_for("MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O");
        let cells = cells(&rows);
        assert!(cells.iter().all(|(_, left, right)| left == right));
        let labels: Vec<&str> = cells.iter().map(|(label, _, _)| label.as_str()).collect();
        assert_eq!(labels, vec!["H", "O", "Mn", "Fe", "Điện tích"]);
        assert_eq!(
            cells.last().unwrap(),
            &("Điện tích".into(), "+17".into(), "+17".into())
        );
    }

    #[test]
    fn cac_vi_du_nhanh_deu_can_bang_duoc() {
        let examples = [
            "CH4 + O2 -> CO2 + H2O",
            "Fe + O2 -> Fe2O3",
            "KClO3 -> KCl + O2",
            "Fe^3+ + e^- -> Fe^2+",
            "CuSO4·5H2O -> CuSO4 + H2O",
        ];
        for raw in examples {
            let equation = parse_equation(raw).unwrap_or_else(|e| panic!("{raw}: {e}"));
            let balanced = balance(&equation).unwrap_or_else(|e| panic!("{raw}: {e}"));
            assert!(
                balanced
                    .element_balances
                    .iter()
                    .all(|row| row.left == row.right),
                "{raw}: số nguyên tử hai vế phải khớp"
            );
        }
    }

    #[test]
    fn dinh_dang_dien_tich_co_dau() {
        assert_eq!(format_signed(17), "+17");
        assert_eq!(format_signed(0), "0");
        assert_eq!(format_signed(-2), "-2");
    }

    #[test]
    fn markdown_can_bang_hop_le_voi_slint() {
        for colors in [LIGHT_MARKDOWN_COLORS, DARK_MARKDOWN_COLORS] {
            let equation = parse_equation("CH4 + O2 -> CO2 + H2O").unwrap();
            let balanced = balance(&equation).unwrap();
            let markdown = format_balanced_markdown_with(&equation, &balanced, colors);
            assert!(
                StyledText::from_markdown(&markdown).is_ok(),
                "markdown kết quả phải hợp lệ: {markdown}"
            );

            let equation =
                parse_equation("MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O").unwrap();
            let balanced = balance(&equation).unwrap();
            let markdown = format_balanced_markdown_with(&equation, &balanced, colors);
            assert!(
                StyledText::from_markdown(&markdown).is_ok(),
                "markdown kết quả phải hợp lệ: {markdown}"
            );
        }
    }

    #[test]
    fn phuong_trinh_phuc_tap_kiem_chung_day_du() {
        let raw = "K₄[Fe(CN)₆] + KMnO₄ + H₂SO₄ → K₂SO₄ + MnSO₄ + Fe₂(SO₄)₃ + HNO₃ + CO₂ + H₂O";
        let rows = rows_for(raw);
        let cells = cells(&rows);
        assert_eq!(cells.len(), 8);
        assert!(cells.iter().all(|(_, left, right)| left == right));
        let labels: Vec<&str> = cells.iter().map(|(label, _, _)| label.as_str()).collect();
        assert_eq!(labels, vec!["H", "C", "N", "O", "S", "K", "Mn", "Fe"]);

        let equation = parse_equation(raw).unwrap();
        let balanced = balance(&equation).unwrap();
        assert_eq!(
            balanced.coefficients,
            vec![10, 122, 218, 81, 122, 5, 60, 60, 188]
        );
        for colors in [LIGHT_MARKDOWN_COLORS, DARK_MARKDOWN_COLORS] {
            let markdown = format_balanced_markdown_with(&equation, &balanced, colors);
            assert!(StyledText::from_markdown(&markdown).is_ok());
        }
    }

    #[test]
    fn cuon_duoc_khi_phuong_trinh_qua_dai() {
        use std::cell::RefCell;
        use slint::LogicalPosition;
        use slint::platform::software_renderer::{MinimalSoftwareWindow, RepaintBufferType};
        use slint::platform::{Platform, PlatformError, WindowAdapter, WindowEvent};

        thread_local! {
            static TEST_WINDOW: RefCell<Option<Rc<MinimalSoftwareWindow>>> = const { RefCell::new(None) };
        }

        struct TestPlatform;
        impl Platform for TestPlatform {
            fn create_window_adapter(&self) -> Result<Rc<dyn WindowAdapter>, PlatformError> {
                let win = MinimalSoftwareWindow::new(RepaintBufferType::NewBuffer);
                win.set_size(slint::PhysicalSize::new(1120, 820));
                TEST_WINDOW.with(|slot| *slot.borrow_mut() = Some(win.clone()));
                Ok(win)
            }
        }

        let _ = slint::platform::set_platform(Box::new(TestPlatform));

        let ui = AppWindow::new().expect("khởi tạo cửa sổ test");
        let state = UiState::new();
        let raw_win = TEST_WINDOW.with(|slot| slot.borrow().clone().unwrap());

        let render_once = || {
            let mut buf = vec![slint::Rgb8Pixel::new(0, 0, 0); 1120 * 820];
            raw_win.request_redraw();
            raw_win.draw_if_needed(|renderer| {
                renderer.render(&mut buf, 1120);
            });
        };

        // 1) Phương trình ngắn: vừa khung cửa sổ, không tràn.
        ui.set_input_text(SharedString::from("CH4 + O2 -> CO2 + H2O"));
        perform_balance(&ui, &state);
        render_once();
        assert!(
            ui.get_page_content_height() <= ui.get_page_visible_height() + 1.0,
            "phương trình ngắn phải vừa trong cửa sổ: content={} visible={}",
            ui.get_page_content_height(),
            ui.get_page_visible_height()
        );

        // 2) Phương trình phức tạp dài: nội dung cao hơn khung nhìn và cuộn được bằng chuột.
        ui.set_input_text(SharedString::from(
            "K₄[Fe(CN)₆] + KMnO₄ + H₂SO₄ → K₂SO₄ + MnSO₄ + Fe₂(SO₄)₃ + HNO₃ + CO₂ + H₂O",
        ));
        perform_balance(&ui, &state);
        render_once();

        let content_h = ui.get_page_content_height();
        let visible_h = ui.get_page_visible_height();
        assert!(
            content_h > visible_h,
            "phương trình dài phải kích hoạt vùng cuộn: content={content_h}, visible={visible_h}"
        );
        assert_eq!(ui.get_page_content_y(), 0.0);

        raw_win.dispatch_event(WindowEvent::PointerScrolled {
            position: LogicalPosition::new(560.0, 760.0),
            delta_x: 0.0,
            delta_y: -1000.0,
        });
        render_once();

        assert!(
            ui.get_page_content_y() < 0.0,
            "lăn chuột trên bảng nguyên tố phải cuộn được xuống dưới (content_y={})",
            ui.get_page_content_y()
        );
        assert!(
            (ui.get_page_content_y() - (visible_h - content_h)).abs() < 1.0,
            "phải cuộn tới hết dòng cuối cùng của bảng: content_y={}, expected={}",
            ui.get_page_content_y(),
            visible_h - content_h
        );

        // 3) Khi xoá phương trình, vùng cuộn quay lại trạng thái ban đầu.
        clear_feedback(&ui, &state);
        render_once();
        assert_eq!(ui.get_page_content_y(), 0.0);
    }
}
