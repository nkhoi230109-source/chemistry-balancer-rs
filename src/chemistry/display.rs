//! Hiển thị công thức và phương trình hoá học bằng Unicode đẹp mắt.
//!
//! Slint `StyledText` không hỗ trợ thẻ chỉ số trên/dưới, nên ta dùng ký tự
//! Unicode: `₂₃₄…` cho chỉ số nguyên tử và `⁺⁻²³…` cho điện tích.

use crate::chemistry::balance::BalancedEquation;
use crate::chemistry::equation::{Arrow, Equation};
use crate::chemistry::formula::{Formula, FormulaItem};

fn subscript_digit(digit: u32) -> char {
    match digit {
        0 => '₀',
        1 => '₁',
        2 => '₂',
        3 => '₃',
        4 => '₄',
        5 => '₅',
        6 => '₆',
        7 => '₇',
        8 => '₈',
        _ => '₉',
    }
}

fn superscript_digit(digit: u32) -> char {
    match digit {
        0 => '⁰',
        1 => '¹',
        2 => '²',
        3 => '³',
        4 => '⁴',
        5 => '⁵',
        6 => '⁶',
        7 => '⁷',
        8 => '⁸',
        _ => '⁹',
    }
}

fn append_subscript(output: &mut String, count: u32) {
    if count <= 1 {
        return;
    }
    for ch in count.to_string().chars() {
        output.push(subscript_digit(ch.to_digit(10).unwrap_or(0)));
    }
}

fn append_superscript_number(output: &mut String, value: u32) {
    for ch in value.to_string().chars() {
        output.push(superscript_digit(ch.to_digit(10).unwrap_or(0)));
    }
}

/// Chuỗi chỉ số dưới cho số nguyên tử, rỗng nếu `count <= 1`.
pub fn subscript(count: u32) -> String {
    let mut output = String::new();
    append_subscript(&mut output, count);
    output
}

/// Ký hiệu điện tích dạng Unicode, ví dụ `³⁺`, `²⁻`, `⁺`, `⁻`; rỗng nếu 0.
pub fn format_charge(charge: i32) -> String {
    if charge == 0 {
        return String::new();
    }
    let magnitude = charge.unsigned_abs();
    let mut output = String::new();
    if magnitude > 1 {
        append_superscript_number(&mut output, magnitude);
    }
    output.push(if charge > 0 { '⁺' } else { '⁻' });
    output
}

/// Định dạng một công thức hoá học, không kèm hệ số.
pub fn format_formula(formula: &Formula) -> String {
    let mut output = String::new();
    render_items(&formula.items, &mut output);
    output.push_str(&format_charge(formula.charge));
    if let Some(state) = formula.state {
        output.push('(');
        output.push_str(state.keyword());
        output.push(')');
    }
    output
}

fn render_items(items: &[FormulaItem], output: &mut String) {
    for item in items {
        match item {
            FormulaItem::Element { symbol, count } => {
                output.push_str(symbol);
                append_subscript(output, *count);
            }
            FormulaItem::Group {
                open,
                close,
                items,
                count,
            } => {
                output.push(*open);
                render_items(items, output);
                output.push(*close);
                append_subscript(output, *count);
            }
            FormulaItem::Hydrate {
                multiplier,
                items,
            } => {
                output.push('·');
                if *multiplier > 1 {
                    output.push_str(&multiplier.to_string());
                }
                render_items(items, output);
            }
            FormulaItem::Electron => output.push('e'),
        }
    }
}

/// Bảng màu cho các phần được tô màu trong Markdown của Slint.
///
/// Cùng giá trị với các token tương ứng trong `ui/theme.slint` để chữ hệ số và
/// mũi tên luôn đủ tương phản trên cả nền sáng lẫn nền tối.
#[derive(Clone, Copy)]
pub struct MarkdownColors {
    pub coefficient: &'static str,
    pub arrow: &'static str,
}

/// Màu dùng cho giao diện sáng.
pub const LIGHT_MARKDOWN_COLORS: MarkdownColors = MarkdownColors {
    coefficient: "#0B7A6B",
    arrow: "#3B6FE0",
};

/// Màu dùng cho giao diện tối (xanh ngọc và xanh dương sáng hơn).
pub const DARK_MARKDOWN_COLORS: MarkdownColors = MarkdownColors {
    coefficient: "#5FD6C4",
    arrow: "#82A9FF",
};

impl MarkdownColors {
    /// Chọn bảng màu theo chế độ hiển thị hiện tại.
    pub fn for_dark_mode(dark: bool) -> Self {
        if dark {
            DARK_MARKDOWN_COLORS
        } else {
            LIGHT_MARKDOWN_COLORS
        }
    }
}

fn format_species(
    formula: &Formula,
    coefficient: u32,
    markdown: bool,
    colors: MarkdownColors,
) -> String {
    let body = format_formula(formula);
    if coefficient > 1 {
        if markdown {
            format!("<font color=\"{}\">**{coefficient}**</font>{body}", colors.coefficient)
        } else {
            format!("{coefficient}{body}")
        }
    } else {
        body
    }
}

fn arrow_text(arrow: Arrow, markdown: bool, colors: MarkdownColors) -> String {
    if markdown {
        format!("<font color=\"{}\">{}</font>", colors.arrow, arrow.symbol())
    } else {
        arrow.symbol().to_string()
    }
}

/// Phương trình đã phân tích (giữ hệ số người dùng nhập) dạng Unicode thuần.
pub fn format_parsed_equation(equation: &Equation) -> String {
    format_equation_with(
        equation,
        &equation.input_coefficients(),
        false,
        LIGHT_MARKDOWN_COLORS,
    )
}

/// Phương trình đã phân tích (giữ hệ số người dùng nhập) dạng markdown cho
/// `StyledText`: hệ số in đậm (bảng màu sáng).
pub fn format_parsed_equation_markdown(equation: &Equation) -> String {
    format_parsed_equation_markdown_with(equation, LIGHT_MARKDOWN_COLORS)
}

/// Phương trình đã phân tích dạng markdown với bảng màu chỉ định.
pub fn format_parsed_equation_markdown_with(
    equation: &Equation,
    colors: MarkdownColors,
) -> String {
    format_equation_with(equation, &equation.input_coefficients(), true, colors)
}

/// Phương trình đã cân bằng dạng Unicode thuần (dùng để sao chép).
pub fn format_balanced_plain(equation: &Equation, balanced: &BalancedEquation) -> String {
    format_equation_with(
        equation,
        &balanced.coefficients,
        false,
        LIGHT_MARKDOWN_COLORS,
    )
}

/// Phương trình đã cân bằng dạng markdown (hệ số in đậm) cho `StyledText`
/// (bảng màu sáng).
pub fn format_balanced_markdown(equation: &Equation, balanced: &BalancedEquation) -> String {
    format_balanced_markdown_with(equation, balanced, LIGHT_MARKDOWN_COLORS)
}

/// Phương trình đã cân bằng dạng markdown với bảng màu chỉ định.
pub fn format_balanced_markdown_with(
    equation: &Equation,
    balanced: &BalancedEquation,
    colors: MarkdownColors,
) -> String {
    format_equation_with(equation, &balanced.coefficients, true, colors)
}

fn format_equation_with(
    equation: &Equation,
    coefficients: &[u32],
    markdown: bool,
    colors: MarkdownColors,
) -> String {
    let mut output = String::new();
    let left_count = equation.left.len();

    for (index, species) in equation.left.iter().enumerate() {
        if index > 0 {
            output.push_str(" + ");
        }
        let coefficient = coefficients.get(index).copied().unwrap_or(1);
        output.push_str(&format_species(
            &species.formula,
            coefficient,
            markdown,
            colors,
        ));
    }

    output.push(' ');
    output.push_str(&arrow_text(equation.arrow, markdown, colors));
    output.push(' ');

    for (index, species) in equation.right.iter().enumerate() {
        if index > 0 {
            output.push_str(" + ");
        }
        let coefficient = coefficients.get(left_count + index).copied().unwrap_or(1);
        output.push_str(&format_species(
            &species.formula,
            coefficient,
            markdown,
            colors,
        ));
    }

    output
}

/// Làm đẹp một chuỗi phương trình thô ngay cả khi chưa phân tích cú pháp được.
///
/// Hàm này dùng cho phần xem trước trực tiếp khi người dùng đang gõ dở.
pub fn prettify_raw(input: &str) -> String {
    let chars: Vec<char> = input.chars().collect();
    let mut output = String::new();
    let mut mode = RawMode::Start;
    let mut index = 0;

    while index < chars.len() {
        let ch = chars[index];

        // Mũi tên nhiều ký tự (ưu tiên mẫu dài nhất).
        if let Some((symbol, length)) = raw_arrow_at(&chars, index) {
            trim_trailing_space(&mut output);
            if !output.is_empty() {
                output.push(' ');
            }
            output.push_str(symbol);
            output.push(' ');
            index += length;
            mode = RawMode::Start;
            continue;
        }

        if ch.is_whitespace() {
            if !output.is_empty() && !output.ends_with(' ') {
                output.push(' ');
            }
            index += 1;
            // Khoảng trắng sau dấu ngăn cách đưa ta về trạng thái bắt đầu chất mới.
            if matches!(mode, RawMode::Separator) {
                mode = RawMode::Start;
            }
            continue;
        }

        match ch {
            '+' | '-' => {
                if mode == RawMode::Formula && ch == '-' && !output.ends_with(' ') {
                    // Giữ dấu trừ của điện tích dạng "Cl-" nếu đang trong công thức.
                    output.push('−');
                } else {
                    trim_trailing_space(&mut output);
                    if ch == '+' {
                        if !output.is_empty() {
                            output.push(' ');
                        }
                        output.push('+');
                        output.push(' ');
                    } else {
                        output.push('-');
                    }
                }
                mode = RawMode::Separator;
                index += 1;
            }
            '^' => {
                index += 1;
                let mut digits = String::new();
                while index < chars.len() && chars[index].is_ascii_digit() {
                    digits.push(chars[index]);
                    index += 1;
                }
                let sign = match chars.get(index).copied() {
                    Some('+') => {
                        index += 1;
                        Some('⁺')
                    }
                    Some('-') => {
                        index += 1;
                        Some('⁻')
                    }
                    Some('⁺') => {
                        index += 1;
                        Some('⁺')
                    }
                    Some('⁻') => {
                        index += 1;
                        Some('⁻')
                    }
                    _ => None,
                };
                if let Some(sign_char) = sign {
                    let magnitude: Option<u32> = if digits.is_empty() {
                        Some(1)
                    } else {
                        digits.parse().ok()
                    };
                    match magnitude {
                        Some(value) if value > 0 => {
                            if value > 1 {
                                append_superscript_number(&mut output, value);
                            }
                            output.push(sign_char);
                        }
                        _ => {
                            output.push('^');
                            output.push_str(&digits);
                            output.push(sign_char);
                        }
                    }
                } else {
                    output.push('^');
                    output.push_str(&digits);
                }
                mode = RawMode::Formula;
            }
            '·' | '*' | '.' => {
                if mode == RawMode::Formula {
                    output.push('·');
                    mode = RawMode::HydrateStart;
                } else {
                    output.push(ch);
                }
                index += 1;
            }
            '(' | '[' | '{' => {
                output.push(ch);
                mode = RawMode::Formula;
                index += 1;
            }
            ')' | ']' | '}' => {
                output.push(ch);
                mode = RawMode::Formula;
                index += 1;
            }
            _ if ch.is_ascii_digit() => {
                match mode {
                    RawMode::Start | RawMode::HydrateStart => {
                        output.push(ch);
                        if mode == RawMode::Start {
                            mode = RawMode::Coefficient;
                        }
                    }
                    RawMode::Formula | RawMode::Coefficient | RawMode::Separator => {
                        output.push(subscript_digit(ch.to_digit(10).unwrap_or(0)));
                    }
                }
                index += 1;
            }
            _ if ch.is_ascii_alphabetic() => {
                output.push(ch);
                mode = RawMode::Formula;
                index += 1;
            }
            _ => {
                if is_already_superscript(ch) {
                    output.push(ch);
                    mode = RawMode::Formula;
                } else {
                    output.push(ch);
                }
                index += 1;
            }
        }
    }

    let collapsed: Vec<&str> = output.split_whitespace().collect();
    collapsed.join(" ")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RawMode {
    Start,
    Coefficient,
    Formula,
    HydrateStart,
    Separator,
}

fn trim_trailing_space(output: &mut String) {
    while output.ends_with(' ') {
        output.pop();
    }
}

fn raw_arrow_at(chars: &[char], index: usize) -> Option<(&'static str, usize)> {
    const PATTERNS: [(&str, &str); 15] = [
        ("<=>", "⇌"),
        ("<->", "⇌"),
        ("-->", "→"),
        ("==>", "→"),
        ("⇌", "⇌"),
        ("⇄", "⇌"),
        ("↔", "⇌"),
        ("⟷", "⇌"),
        ("⟶", "→"),
        ("⟹", "→"),
        ("→", "→"),
        ("⇒", "→"),
        ("->", "→"),
        ("=>", "→"),
        ("=", "→"),
    ];
    for (pattern, symbol) in PATTERNS {
        let pattern_chars: Vec<char> = pattern.chars().collect();
        if index + pattern_chars.len() <= chars.len()
            && chars[index..index + pattern_chars.len()] == pattern_chars[..]
        {
            return Some((symbol, pattern_chars.len()));
        }
    }
    None
}

fn is_already_superscript(ch: char) -> bool {
    matches!(
        ch,
        '⁰' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹' | '⁺' | '⁻'
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemistry::balance::balance;
    use crate::chemistry::parser::parse_equation;

    #[test]
    fn dinh_dang_cong_thuc_va_dien_tich() {
        let equation = parse_equation("Ca(OH)2 + Fe^3+ + SO4^2- + CuSO4·5H2O -> Fe").unwrap();
        assert_eq!(
            format_formula(&equation.left[0].formula),
            "Ca(OH)₂"
        );
        assert_eq!(format_formula(&equation.left[1].formula), "Fe³⁺");
        assert_eq!(format_formula(&equation.left[2].formula), "SO₄²⁻");
        assert_eq!(
            format_formula(&equation.left[3].formula),
            "CuSO₄·5H₂O"
        );
    }

    #[test]
    fn dinh_dang_electron_va_trang_thai() {
        let equation = parse_equation("Fe^3+(aq) + e^- -> Fe^2+(aq)").unwrap();
        assert_eq!(format_formula(&equation.left[0].formula), "Fe³⁺(aq)");
        assert_eq!(format_formula(&equation.left[1].formula), "e⁻");
        assert_eq!(format_formula(&equation.right[0].formula), "Fe²⁺(aq)");
    }

    #[test]
    fn dinh_dang_phuong_trinh_can_bang() {
        let equation = parse_equation("Fe + O2 -> Fe2O3").unwrap();
        let balanced = balance(&equation).unwrap();
        assert_eq!(
            format_balanced_plain(&equation, &balanced),
            "4Fe + 3O₂ → 2Fe₂O₃"
        );
        assert_eq!(
            format_balanced_markdown(&equation, &balanced),
            "<font color=\"#0B7A6B\">**4**</font>Fe + <font color=\"#0B7A6B\">**3**</font>O₂ <font color=\"#3B6FE0\">→</font> <font color=\"#0B7A6B\">**2**</font>Fe₂O₃"
        );
        // Markdown phải phân tích được bởi Slint StyledText (kể cả thẻ font tô màu).
        let parsed = slint::StyledText::from_markdown(&format_balanced_markdown(
            &equation, &balanced,
        ));
        assert!(parsed.is_ok(), "markdown lỗi: {:?}", parsed.err());
    }

    #[test]
    fn markdown_che_do_toi_dung_mau_tuong_phan() {
        let equation = parse_equation("Fe + O2 -> Fe2O3").unwrap();
        let balanced = balance(&equation).unwrap();
        let markdown =
            format_balanced_markdown_with(&equation, &balanced, DARK_MARKDOWN_COLORS);
        assert_eq!(
            markdown,
            "<font color=\"#5FD6C4\">**4**</font>Fe + <font color=\"#5FD6C4\">**3**</font>O₂ <font color=\"#82A9FF\">→</font> <font color=\"#5FD6C4\">**2**</font>Fe₂O₃"
        );
        let parsed = slint::StyledText::from_markdown(&markdown);
        assert!(parsed.is_ok(), "markdown lỗi: {:?}", parsed.err());

        let preview = format_parsed_equation_markdown_with(&equation, DARK_MARKDOWN_COLORS);
        assert!(preview.contains("#82A9FF"));
        assert!(slint::StyledText::from_markdown(&preview).is_ok());
    }

    #[test]
    fn dinh_dang_xem_truoc_khi_go_do() {
        assert_eq!(prettify_raw("H2 + O2 -> H2O"), "H₂ + O₂ → H₂O");
        assert_eq!(prettify_raw("2Fe + 3Cl2 <=> 2FeCl3"), "2Fe + 3Cl₂ ⇌ 2FeCl₃");
        assert_eq!(prettify_raw("Fe^3+ + e^- ->"), "Fe³⁺ + e⁻ →");
        assert_eq!(
            prettify_raw("CuSO4·5H2O -> CuSO4 +"),
            "CuSO₄·5H₂O → CuSO₄ +"
        );
        assert_eq!(prettify_raw("SO4^2-"), "SO₄²⁻");
        assert_eq!(prettify_raw(""), "");
    }

    #[test]
    fn xem_truoc_giu_he_so_nguoi_dung() {
        let equation = parse_equation("2H2 + O2 -> 2H2O").unwrap();
        assert_eq!(
            format_parsed_equation(&equation),
            "2H₂ + O₂ → 2H₂O"
        );
        assert_eq!(
            format_parsed_equation_markdown(&equation),
            "<font color=\"#0B7A6B\">**2**</font>H₂ + O₂ <font color=\"#3B6FE0\">→</font> <font color=\"#0B7A6B\">**2**</font>H₂O"
        );
        let parsed = slint::StyledText::from_markdown(&format_parsed_equation_markdown(&equation));
        assert!(parsed.is_ok(), "markdown lỗi: {:?}", parsed.err());
    }
}
