//! Cầu nối giữa giao diện Slint và lõi hoá học.
//!
//! Toàn bộ trạng thái nghiệp vụ nằm ở Rust; giao diện chỉ hiển thị các thuộc
//! tính được đẩy sang và gửi sự kiện người dùng trở lại.

use std::cell::{Cell, RefCell};
use std::collections::HashSet;
use std::rc::Rc;
use std::time::Duration;

use slint::{ComponentHandle, ModelRc, SharedString, StyledText, VecModel};

use crate::chemistry::balance::{BalancedEquation, balance};
use crate::chemistry::display::{
    MarkdownColors, format_balanced_markdown_with, format_balanced_plain,
    format_parsed_equation_markdown_with, prettify_raw,
};
use crate::chemistry::elements::{ElementInfo, element_by_number, element_info, elements_in_table};
use crate::chemistry::parser::parse_equation;
use crate::chemistry::rational::Rational;
use crate::chemistry::steps::{
    BalanceExplanation, basis_vector_label, format_basis_combination, format_rational_vector,
    row_label,
};

slint::include_modules!();

const PARSE_HINT: &str = "Gợi ý: ký hiệu nguyên tố viết hoa chữ cái đầu (Fe, Cl, Na); dùng → hoặc dấu = giữa hai vế; các chất ngăn cách bằng dấu +.";
const BALANCE_HINT: &str = "Gợi ý: kiểm tra mỗi nguyên tố có mặt ở cả hai vế, công thức viết đúng và tổng điện tích ở hai vế bằng nhau.";

const COPIED_RESET: Duration = Duration::from_millis(1800);
const COPY_FAILED_RESET: Duration = Duration::from_millis(2600);

/// Trạng thái nội bộ của cửa sổ, tách khỏi phần hiển thị.
struct UiState {
    /// Phương trình đã cân bằng dạng văn bản thuần để sao chép.
    balanced_plain: RefCell<Option<String>>,
    /// Tập ký hiệu nguyên tố có mặt trong phương trình vừa cân bằng.
    equation_elements: RefCell<HashSet<String>>,
    /// Số hiệu nguyên tử đang chọn trong bảng tuần hoàn (1..=118).
    selected_element: Cell<u8>,
    /// Tăng mỗi lần sao chép/xoá để vô hiệu hoá bộ hẹn giờ cũ.
    copy_token: Cell<u32>,
}

impl UiState {
    fn new() -> Rc<Self> {
        Rc::new(Self {
            balanced_plain: RefCell::new(None),
            equation_elements: RefCell::new(HashSet::new()),
            selected_element: Cell::new(1),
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
    ui.set_balance_explanation(empty_explanation());
    refresh_periodic_table(&ui, &state);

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

    // Bấm vào một nguyên tố trong bảng kiểm chứng: mở bảng tuần hoàn tại nguyên tố đó.
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_element_inspected(move |symbol| {
            if let Some(ui) = weak.upgrade() {
                inspect_element_symbol(&ui, &state, symbol.as_str());
            }
        });
    }

    // Chọn một ô trên lưới bảng tuần hoàn.
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_periodic_element_selected(move |number| {
            if let Some(ui) = weak.upgrade()
                && let Ok(number) = u8::try_from(number)
            {
                select_periodic_element(&ui, &state, number);
            }
        });
    }

    // Tìm kiếm trong bảng tuần hoàn.
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_periodic_search_changed(move || {
            if let Some(ui) = weak.upgrade() {
                handle_periodic_search(&ui, &state);
            }
        });
    }

    // Xoá ô tìm kiếm bảng tuần hoàn.
    {
        let weak = ui.as_weak();
        let state = Rc::clone(&state);
        ui.on_periodic_search_cleared(move || {
            if let Some(ui) = weak.upgrade() {
                ui.set_periodic_search(SharedString::from(""));
                refresh_periodic_table(&ui, &state);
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

fn empty_explanation() -> BalanceExplanationData {
    BalanceExplanationData {
        symbolic_equation: SharedString::from(""),
        col_headers: ModelRc::default(),
        conservation_equations: ModelRc::default(),
        initial_rows: ModelRc::default(),
        steps: ModelRc::default(),
        rref_rows: ModelRc::default(),
        pivot_vars: SharedString::from(""),
        free_vars: SharedString::from(""),
        parametric_lines: ModelRc::default(),
        basis_summary: SharedString::from(""),
        scaling_summary: SharedString::from(""),
        final_summary: SharedString::from(""),
    }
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
        Ok(equation) => {
            styled_markdown_or_plain(&format_parsed_equation_markdown_with(&equation, colors))
        }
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
    ui.set_balance_explanation(empty_explanation());
    *state.balanced_plain.borrow_mut() = None;
    state.equation_elements.borrow_mut().clear();
    refresh_periodic_table(ui, state);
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
    ui.set_balance_explanation(empty_explanation());
    *state.balanced_plain.borrow_mut() = None;
    state.equation_elements.borrow_mut().clear();
    refresh_periodic_table(ui, state);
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
            let explanation = build_explanation_data(&balanced.explanation);

            {
                let mut active = state.equation_elements.borrow_mut();
                active.clear();
                for item in &balanced.element_balances {
                    active.insert(item.element.clone());
                }
            }
            if let Some(first) = balanced
                .element_balances
                .first()
                .and_then(|e| element_info(&e.element))
            {
                state.selected_element.set(first.number);
            }

            state.next_token();
            ui.set_balanced_equation(styled_markdown_or_plain(&markdown));
            ui.set_balance_rows(ModelRc::new(VecModel::from(rows)));
            ui.set_balance_explanation(explanation);
            ui.set_has_error(false);
            ui.set_has_result(true);
            ui.set_copied(false);
            ui.set_copy_failed(false);
            *state.balanced_plain.borrow_mut() = Some(plain);
            refresh_periodic_table(ui, state);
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
            is_element: true,
        })
        .collect();

    if let Some(charge) = &balanced.charge_balance {
        rows.push(BalanceRow {
            label: SharedString::from("Điện tích"),
            left: format_signed(charge.left).into(),
            right: format_signed(charge.right).into(),
            is_element: false,
        });
    }
    rows
}

fn build_matrix_rows(labels: &[String], matrix: &[Vec<Rational>]) -> ModelRc<MatrixRowData> {
    let rows: Vec<MatrixRowData> = labels
        .iter()
        .zip(matrix.iter())
        .map(|(label, row)| MatrixRowData {
            label: SharedString::from(label.as_str()),
            cells: ModelRc::new(VecModel::from(
                row.iter()
                    .map(|val| SharedString::from(val.to_string()))
                    .collect::<Vec<_>>(),
            )),
        })
        .collect();
    ModelRc::new(VecModel::from(rows))
}

fn build_explanation_data(exp: &BalanceExplanation) -> BalanceExplanationData {
    let col_headers: Vec<MatrixColumnHeader> = exp
        .species
        .iter()
        .map(|sp| MatrixColumnHeader {
            var_name: SharedString::from(sp.var_name.as_str()),
            formula: SharedString::from(sp.formula.as_str()),
        })
        .collect();

    let conservation_equations: Vec<SharedString> = exp
        .conservation_equations
        .iter()
        .map(|line| SharedString::from(line.as_str()))
        .collect();

    // Trong các bước biến đổi hàng, tên hàng R1, R2, ... là vị trí hàng
    // (khớp với phép biến đổi được ghi), không còn là tên nguyên tố ban đầu.
    let row_positions: Vec<String> = (0..exp.row_labels.len()).map(row_label).collect();

    let steps: Vec<BalanceStepData> = exp
        .steps
        .iter()
        .map(|step| BalanceStepData {
            title: SharedString::from(step.title.as_str()),
            operations: SharedString::from(step.operations.join("  •  ")),
            pivot_row: step.pivot_row.map(|r| r as i32).unwrap_or(-1),
            pivot_col: step.pivot_col.map(|c| c as i32).unwrap_or(-1),
            rows: build_matrix_rows(&row_positions, &step.matrix),
        })
        .collect();

    let deriv = &exp.derivation;
    let join_vars = |indices: &[usize]| -> String {
        if indices.is_empty() {
            String::from("(không có)")
        } else {
            indices
                .iter()
                .map(|&idx| {
                    let sp = &exp.species[idx];
                    format!("{} ({})", sp.var_name, sp.formula)
                })
                .collect::<Vec<_>>()
                .join(", ")
        }
    };

    let parametric_lines: Vec<SharedString> = deriv
        .parametric_lines
        .iter()
        .map(|line| SharedString::from(line.as_str()))
        .collect();

    let basis_summary = if let Some(chosen) = &deriv.chosen_combination {
        let basis_list = deriv
            .basis_vectors
            .iter()
            .enumerate()
            .map(|(i, vector)| {
                format!(
                    "{} = {}",
                    basis_vector_label(i),
                    format_rational_vector(vector)
                )
            })
            .collect::<Vec<_>>()
            .join("; ");
        format!(
            "Hệ có {} bậc tự do. Các vector cơ sở: {}. Tổ hợp {} cho nghiệm hữu tỉ dương {}.",
            deriv.free_columns.len(),
            basis_list,
            format_basis_combination(chosen),
            format_rational_vector(&deriv.rational_solution)
        )
    } else {
        format!(
            "Vector nghiệm cơ sở (ứng với t = 1): {}.",
            format_rational_vector(&deriv.rational_solution)
        )
    };

    let scaling_summary = if deriv.denominator_lcm > 1 && deriv.gcd_divisor > 1 {
        format!(
            "Nhân tất cả thành phần với BCNN của các mẫu số = {} rồi chia cho ƯCLN = {} để thu được bộ hệ số nguyên dương nhỏ nhất.",
            deriv.denominator_lcm, deriv.gcd_divisor
        )
    } else if deriv.denominator_lcm > 1 {
        format!(
            "Nhân tất cả thành phần với BCNN của các mẫu số = {} để khử phân số.",
            deriv.denominator_lcm
        )
    } else if deriv.gcd_divisor > 1 {
        format!(
            "Chia tất cả thành phần cho ƯCLN = {} để rút gọn về dạng tối giản.",
            deriv.gcd_divisor
        )
    } else {
        String::from(
            "Các thành phần đã là số nguyên dương nguyên tố cùng nhau (BCNN = 1, ƯCLN = 1).",
        )
    };

    let final_summary = exp
        .species
        .iter()
        .zip(deriv.final_coefficients.iter())
        .map(|(sp, coeff)| format!("{coeff}·{}", sp.formula))
        .collect::<Vec<_>>()
        .join(", ");

    BalanceExplanationData {
        symbolic_equation: SharedString::from(exp.symbolic_equation.as_str()),
        col_headers: ModelRc::new(VecModel::from(col_headers)),
        conservation_equations: ModelRc::new(VecModel::from(conservation_equations)),
        initial_rows: build_matrix_rows(&exp.row_labels, &exp.initial_matrix),
        steps: ModelRc::new(VecModel::from(steps)),
        rref_rows: build_matrix_rows(&row_positions, &exp.rref_matrix),
        pivot_vars: SharedString::from(join_vars(&deriv.pivot_columns)),
        free_vars: SharedString::from(join_vars(&deriv.free_columns)),
        parametric_lines: ModelRc::new(VecModel::from(parametric_lines)),
        basis_summary: SharedString::from(basis_summary),
        scaling_summary: SharedString::from(scaling_summary),
        final_summary: SharedString::from(final_summary),
    }
}

fn empty_periodic_cell() -> PeriodicCellData {
    PeriodicCellData {
        number: 0,
        symbol: SharedString::from(""),
        mass: SharedString::from(""),
        category_key: SharedString::from(""),
        placeholder_label: SharedString::from(""),
        matches_search: true,
        in_equation: false,
    }
}

fn element_matches_query(info: &ElementInfo, query: &str) -> bool {
    let q = query.trim();
    if q.is_empty() {
        return true;
    }
    let q_lower = q.to_lowercase();
    info.symbol.to_lowercase().contains(&q_lower)
        || info.name_vi.to_lowercase().contains(&q_lower)
        || info.name_iupac.to_lowercase().contains(&q_lower)
        || info.number.to_string() == q
}

fn build_periodic_rows(query: &str, equation_elements: &HashSet<String>) -> Vec<PeriodicRowData> {
    let mut grid = vec![vec![empty_periodic_cell(); 18]; 9];

    // Ô ghi chú khoảng họ Lantan (57–71) và Actini (89–103) tại cột 3 của chu kì 6 và 7.
    grid[5][2] = PeriodicCellData {
        number: -1,
        symbol: SharedString::from(""),
        mass: SharedString::from(""),
        category_key: SharedString::from("lanthanide"),
        placeholder_label: SharedString::from("57–71"),
        matches_search: true,
        in_equation: false,
    };
    grid[6][2] = PeriodicCellData {
        number: -1,
        symbol: SharedString::from(""),
        mass: SharedString::from(""),
        category_key: SharedString::from("actinide"),
        placeholder_label: SharedString::from("89–103"),
        matches_search: true,
        in_equation: false,
    };

    for info in elements_in_table() {
        grid[info.grid_row as usize][info.grid_col as usize] = PeriodicCellData {
            number: i32::from(info.number),
            symbol: SharedString::from(info.symbol),
            mass: SharedString::from(info.atomic_mass),
            category_key: SharedString::from(info.category.key()),
            placeholder_label: SharedString::from(""),
            matches_search: element_matches_query(info, query),
            in_equation: equation_elements.contains(info.symbol),
        };
    }

    grid.into_iter()
        .map(|row| PeriodicRowData {
            cells: ModelRc::new(VecModel::from(row)),
        })
        .collect()
}

fn build_element_detail(info: &ElementInfo, in_equation: bool) -> ElementDetailData {
    ElementDetailData {
        number: i32::from(info.number),
        symbol: SharedString::from(info.symbol),
        name_vi: SharedString::from(info.name_vi),
        name_iupac: SharedString::from(info.name_iupac),
        atomic_mass: SharedString::from(info.atomic_mass),
        period: SharedString::from(info.period.to_string()),
        group: SharedString::from(info.group.to_string()),
        category_label: SharedString::from(info.category.label()),
        category_key: SharedString::from(info.category.key()),
        state: SharedString::from(info.state),
        electron_config: SharedString::from(info.electron_config),
        electronegativity: SharedString::from(info.electronegativity),
        summary: SharedString::from(info.summary),
        in_equation,
    }
}

fn refresh_periodic_table(ui: &AppWindow, state: &UiState) {
    let query = ui.get_periodic_search().to_string();
    let eq_elements = state.equation_elements.borrow();
    let rows = build_periodic_rows(&query, &eq_elements);
    let selected = element_by_number(state.selected_element.get())
        .unwrap_or_else(|| element_by_number(1).expect("luôn có nguyên tố số 1"));

    ui.set_periodic_rows(ModelRc::new(VecModel::from(rows)));
    ui.set_has_equation_elements(!eq_elements.is_empty());
    ui.set_selected_element_detail(build_element_detail(
        selected,
        eq_elements.contains(selected.symbol),
    ));
}

fn select_periodic_element(ui: &AppWindow, state: &UiState, number: u8) {
    if element_by_number(number).is_some() {
        state.selected_element.set(number);
        refresh_periodic_table(ui, state);
    }
}

fn inspect_element_symbol(ui: &AppWindow, state: &UiState, symbol: &str) {
    if let Some(info) = element_info(symbol) {
        state.selected_element.set(info.number);
        ui.set_periodic_search(SharedString::from(""));
        refresh_periodic_table(ui, state);
        ui.set_active_tab(1);
    }
}

fn handle_periodic_search(ui: &AppWindow, state: &UiState) {
    let query = ui.get_periodic_search().to_string();
    let trimmed = query.trim();
    if !trimmed.is_empty() {
        // Nếu người dùng nhập khớp chính xác số hiệu hoặc ký hiệu, chọn ngay nguyên tố đó.
        if let Ok(num) = trimmed.parse::<u8>()
            && element_by_number(num).is_some()
        {
            state.selected_element.set(num);
        } else if let Some(exact) = elements_in_table()
            .iter()
            .find(|info| info.symbol.eq_ignore_ascii_case(trimmed))
        {
            state.selected_element.set(exact.number);
        } else if let Some(first_match) = elements_in_table()
            .iter()
            .find(|info| element_matches_query(info, trimmed))
        {
            state.selected_element.set(first_match.number);
        }
    }
    refresh_periodic_table(ui, state);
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

            let equation = parse_equation("MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O").unwrap();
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
        use slint::LogicalPosition;
        use slint::platform::software_renderer::{MinimalSoftwareWindow, RepaintBufferType};
        use slint::platform::{Platform, PlatformError, WindowAdapter, WindowEvent};
        use std::cell::RefCell;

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

        // 4) Mở giải thích từng bước Gauss–Jordan cũng kích hoạt vùng cuộn mượt mà.
        ui.set_input_text(SharedString::from("CH4 + O2 -> CO2 + H2O"));
        perform_balance(&ui, &state);
        ui.set_show_steps(true);
        render_once();
        assert!(
            ui.get_page_content_height() > ui.get_page_visible_height(),
            "khi mở giải thích từng bước phải cuộn được để xem hết các ma trận"
        );

        // 5) Chuyển sang bảng tuần hoàn tương tác, tìm và chọn nguyên tố.
        inspect_element_symbol(&ui, &state, "Fe");
        render_once();
        assert_eq!(ui.get_active_tab(), 1);
        assert_eq!(ui.get_selected_element_detail().symbol, "Fe");
        assert_eq!(ui.get_selected_element_detail().number, 26);
        assert!(!ui.get_selected_element_detail().in_equation);

        ui.set_periodic_search(SharedString::from("29"));
        handle_periodic_search(&ui, &state);
        render_once();
        assert_eq!(ui.get_selected_element_detail().symbol, "Cu");
    }

    #[test]
    fn du_lieu_bang_tuan_hoan_va_giai_thich_ui() {
        use slint::Model;
        let eq = parse_equation("Fe + O2 -> Fe2O3").unwrap();
        let balanced = balance(&eq).unwrap();
        let data = build_explanation_data(&balanced.explanation);
        assert_eq!(data.symbolic_equation, "x₁·Fe + x₂·O₂ → x₃·Fe₂O₃");
        assert!(!data.final_summary.is_empty());
        assert!(data.steps.row_count() >= 1);

        let rows = build_periodic_rows("", &HashSet::from([String::from("Fe")]));
        assert_eq!(rows.len(), 9);
        assert_eq!(rows[0].cells.row_count(), 18);
        assert_eq!(
            rows[5].cells.row_data(2).unwrap().placeholder_label,
            "57–71"
        );
        assert_eq!(
            rows[6].cells.row_data(2).unwrap().placeholder_label,
            "89–103"
        );
        // Fe nằm ở hàng 4 (index 3), cột 8 (index 7).
        let fe_cell = rows[3].cells.row_data(7).unwrap();
        assert_eq!(fe_cell.symbol, "Fe");
        assert!(fe_cell.in_equation);

        // Phần giải thích phức tạp: hàng ma trận dùng vị trí R1..R8 (khớp với
        // phép biến đổi), còn hàng ban đầu giữ ký hiệu nguyên tố.
        let raw = "K₄[Fe(CN)₆] + KMnO₄ + H₂SO₄ → K₂SO₄ + MnSO₄ + Fe₂(SO₄)₃ + HNO₃ + CO₂ + H₂O";
        let complex_eq = parse_equation(raw).unwrap();
        let complex = balance(&complex_eq).unwrap();
        let data = build_explanation_data(&complex.explanation);
        assert_eq!(data.col_headers.row_count(), 9);
        assert_eq!(data.initial_rows.row_data(0).unwrap().label, "H");
        assert_eq!(data.initial_rows.row_data(7).unwrap().label, "Fe");
        assert_eq!(data.steps.row_count(), 8);
        let first_step = data.steps.row_data(0).unwrap();
        assert_eq!(first_step.rows.row_data(0).unwrap().label, "R1");
        assert_eq!(first_step.rows.row_data(7).unwrap().label, "R8");
        assert_eq!(data.rref_rows.row_data(0).unwrap().label, "R1");
        assert_eq!(data.rref_rows.row_data(7).unwrap().label, "R8");
        assert!(
            data.basis_summary
                .contains("Vector nghiệm cơ sở (ứng với t = 1): (5/94, 61/94, 109/94, 81/188, 61/94, 5/188, 15/47, 15/47, 1).")
        );
        assert!(data.scaling_summary.contains("188"));
        assert!(data.final_summary.contains("10·K₄[Fe(CN)₆]"));

        // Trường hợp nhiều bậc tự do: mô tả rõ tổ hợp vector cơ sở được chọn.
        let multi_eq = parse_equation("C + O2 -> CO + CO2").unwrap();
        let multi = balance(&multi_eq).unwrap();
        let multi_data = build_explanation_data(&multi.explanation);
        assert!(multi_data.basis_summary.contains("Tổ hợp 2·v₁ + v₂"));
        assert!(multi_data.basis_summary.contains("(3, 2, 2, 1)"));
    }
}
