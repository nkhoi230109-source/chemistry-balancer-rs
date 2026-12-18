//! Bộ phân tích cú pháp phương trình hoá học.
//!
//! Hỗ trợ cú pháp phổ biến:
//! - `->`, `→`, `=`, `⇌`, `<->`, `<=>` cho mũi tên;
//! - chỉ số dưới dạng ASCII (`H2O`) hoặc Unicode (`H₂O`);
//! - nhóm lồng nhau `Ca(OH)2`, `[Fe(CN)6]`;
//! - tinh thể ngậm nước `CuSO4·5H2O` (cũng nhận `*` hoặc `.`);
//! - điện tích `Fe^3+`, `SO4^2-`, `Cl^-`, hoặc Unicode `Fe³⁺`, `SO₄²⁻`;
//! - trạng thái `(s)`, `(l)`, `(g)`, `(aq)`;
//! - hệ số nhập trước công thức (sẽ được tính lại khi cân bằng).

use crate::chemistry::elements;
use crate::chemistry::equation::{Arrow, Equation, Species};
use crate::chemistry::error::{ParseError, ParseErrorKind};
use crate::chemistry::formula::{Formula, FormulaItem, State};

/// Phân tích một phương trình hoá học từ chuỗi người dùng nhập.
pub fn parse_equation(input: &str) -> Result<Equation, ParseError> {
    Parser::new(input).parse_equation()
}

/// Phân tích riêng một công thức (dùng cho kiểm thử và tiện ích).
#[allow(dead_code)]
pub(crate) fn parse_formula(input: &str) -> Result<Formula, ParseError> {
    let mut parser = Parser::new(input);
    parser.skip_ws();
    let species = parser.parse_species()?;
    parser.skip_ws();
    if !parser.eof() {
        return Err(parser.unexpected_here());
    }
    Ok(species.formula)
}

struct Parser {
    chars: Vec<char>,
    pos: usize,
}

impl Parser {
    fn new(input: &str) -> Self {
        Self {
            chars: input.chars().collect(),
            pos: 0,
        }
    }

    fn eof(&self) -> bool {
        self.pos >= self.chars.len()
    }

    fn peek(&self) -> Option<char> {
        self.chars.get(self.pos).copied()
    }

    fn peek_at(&self, index: usize) -> Option<char> {
        self.chars.get(index).copied()
    }

    fn skip_ws(&mut self) {
        while self.peek().is_some_and(char::is_whitespace) {
            self.pos += 1;
        }
    }

    fn unexpected_here(&self) -> ParseError {
        match self.peek() {
            Some(ch) => ParseError::new(ParseErrorKind::UnexpectedChar(ch), self.pos),
            None => ParseError::new(ParseErrorKind::UnexpectedToken, self.pos),
        }
    }

    // ------------------------------------------------------------------
    // Phương trình
    // ------------------------------------------------------------------

    fn parse_equation(&mut self) -> Result<Equation, ParseError> {
        self.skip_ws();
        if self.eof() {
            return Err(ParseError::new(ParseErrorKind::EmptyInput, 0));
        }

        let mut left = Vec::new();
        let mut right = Vec::new();
        let mut arrow: Option<Arrow> = None;
        let mut on_right = false;
        let mut expecting_species = true;

        loop {
            self.skip_ws();
            if self.eof() {
                break;
            }

            if let Some((kind, length)) = self.arrow_at(self.pos) {
                if arrow.is_some() {
                    return Err(ParseError::new(ParseErrorKind::MultipleArrows, self.pos));
                }
                if expecting_species {
                    let kind = if left.is_empty() {
                        ParseErrorKind::EmptySide
                    } else {
                        ParseErrorKind::EmptySpecies
                    };
                    return Err(ParseError::new(kind, self.pos));
                }
                arrow = Some(kind);
                self.pos += length;
                on_right = true;
                expecting_species = true;
                continue;
            }

            if self.peek() == Some('+') {
                if expecting_species {
                    return Err(ParseError::new(ParseErrorKind::EmptySpecies, self.pos));
                }
                self.pos += 1;
                expecting_species = true;
                continue;
            }

            if !expecting_species {
                return Err(self.unexpected_here());
            }

            let species = self.parse_species()?;
            if on_right {
                right.push(species);
            } else {
                left.push(species);
            }
            expecting_species = false;
        }

        let Some(arrow) = arrow else {
            return Err(ParseError::new(
                ParseErrorKind::MissingArrow,
                self.chars.len(),
            ));
        };
        if left.is_empty() || right.is_empty() {
            return Err(ParseError::new(ParseErrorKind::EmptySide, self.pos));
        }
        if expecting_species {
            return Err(ParseError::new(ParseErrorKind::EmptySpecies, self.pos));
        }

        Ok(Equation { left, right, arrow })
    }

    // ------------------------------------------------------------------
    // Một chất
    // ------------------------------------------------------------------

    fn parse_species(&mut self) -> Result<Species, ParseError> {
        self.skip_ws();
        let species_start = self.pos;

        // Hệ số nhập (không bắt buộc). Chỉ nhận chữ số ASCII để không lẫn với chỉ số dưới.
        let mut coefficient = 1u32;
        let mut explicit_coefficient = false;
        if self.peek().is_some_and(|c| c.is_ascii_digit()) {
            let coefficient_start = self.pos;
            let mut value = 0u32;
            while let Some(c) = self.peek().filter(char::is_ascii_digit) {
                let digit = c as u32 - '0' as u32;
                value = value
                    .checked_mul(10)
                    .and_then(|v| v.checked_add(digit))
                    .ok_or_else(|| {
                        ParseError::new(ParseErrorKind::InvalidCoefficient, coefficient_start)
                    })?;
                self.pos += 1;
            }
            if value == 0 {
                return Err(ParseError::new(
                    ParseErrorKind::InvalidCoefficient,
                    coefficient_start,
                ));
            }
            coefficient = value;
            explicit_coefficient = true;
        }

        let body_start = self.pos;
        let mut items = Vec::new();
        self.parse_items(None, false, &mut items)?;
        if items.is_empty() {
            return Err(ParseError::new(ParseErrorKind::EmptySpecies, species_start));
        }
        let has_electron = items
            .iter()
            .any(|item| matches!(item, FormulaItem::Electron));
        if has_electron && items.len() > 1 {
            return Err(ParseError::new(ParseErrorKind::ElectronMixed, body_start));
        }

        let mut formula = Formula {
            items,
            charge: 0,
            state: None,
        };
        let mut parsed_charge = false;

        // Điện tích và trạng thái có thể xuất hiện theo thứ tự: +(aq), (aq)+, ^2-(aq)...
        loop {
            self.skip_ws();

            if formula.state.is_none() && self.looks_like_state_at(self.pos) {
                formula.state = Some(self.consume_state()?);
                continue;
            }

            if !parsed_charge {
                match self.peek() {
                    Some('^') => {
                        formula.charge = self.parse_caret_charge()?;
                        parsed_charge = true;
                        continue;
                    }
                    Some(c) if is_superscript_char(c) => {
                        formula.charge = self.parse_unicode_charge()?;
                        parsed_charge = true;
                        continue;
                    }
                    Some('+') | Some('-') if self.can_be_bare_charge() => {
                        formula.charge = if self.peek() == Some('+') { 1 } else { -1 };
                        self.pos += 1;
                        parsed_charge = true;
                        continue;
                    }
                    _ => {}
                }
            }

            break;
        }

        // Electron luôn mang điện tích −1; không chấp nhận điện tích khác.
        if has_electron {
            if !parsed_charge {
                formula.charge = -1;
            } else if formula.charge != -1 {
                return Err(ParseError::new(ParseErrorKind::InvalidCharge, body_start));
            }
        }

        Ok(Species {
            coefficient,
            explicit_coefficient,
            formula,
        })
    }

    /// `+`/`-` trần được hiểu là điện tích khi dính liền công thức phía trước
    /// và theo sau là kết thúc chất, dấu `+` phân tách, mũi tên hoặc trạng thái.
    fn can_be_bare_charge(&self) -> bool {
        let Some(sign) = self.peek() else {
            return false;
        };
        if sign != '+' && sign != '-' {
            return false;
        }
        if self.pos == 0 || self.chars[self.pos - 1].is_whitespace() {
            return false;
        }

        let mut index = self.pos + 1;
        while let Some(ch) = self.peek_at(index) {
            if !ch.is_whitespace() {
                break;
            }
            index += 1;
        }

        let Some(next) = self.peek_at(index) else {
            return true;
        };
        if next == '+' {
            return true;
        }
        if self.arrow_at(index).is_some() {
            return true;
        }
        if next == '(' && self.looks_like_state_at(index) {
            return true;
        }
        false
    }

    // ------------------------------------------------------------------
    // Thân công thức
    // ------------------------------------------------------------------

    fn parse_items(
        &mut self,
        closing: Option<char>,
        stop_at_dot: bool,
        items: &mut Vec<FormulaItem>,
    ) -> Result<(), ParseError> {
        loop {
            self.skip_ws();
            let Some(ch) = self.peek() else {
                if let Some(close) = closing {
                    return Err(ParseError::new(
                        ParseErrorKind::UnclosedGroup(matching_open(close)),
                        self.pos,
                    ));
                }
                break;
            };

            if let Some(close) = closing {
                if ch == close {
                    break;
                }
                if is_closing_bracket(ch) {
                    return Err(ParseError::new(
                        ParseErrorKind::MismatchedGroup {
                            open: matching_open(close),
                            close: ch,
                        },
                        self.pos,
                    ));
                }
            } else if is_closing_bracket(ch) {
                return Err(ParseError::new(
                    ParseErrorKind::UnexpectedChar(ch),
                    self.pos,
                ));
            }

            if is_terminator_char(ch) {
                break;
            }
            if self.looks_like_state_at(self.pos) {
                break;
            }

            if ch == '·' || ch == '*' || ch == '.' {
                if stop_at_dot {
                    break;
                }
                let dot_position = self.pos;
                if items.is_empty() {
                    return Err(ParseError::new(
                        ParseErrorKind::InvalidHydrate,
                        dot_position,
                    ));
                }
                self.pos += 1;
                let multiplier = self.parse_count_optional()?.unwrap_or(1);
                let mut hydrate_items = Vec::new();
                self.parse_items(closing, true, &mut hydrate_items)?;
                if hydrate_items.is_empty() {
                    return Err(ParseError::new(
                        ParseErrorKind::InvalidHydrate,
                        dot_position,
                    ));
                }
                items.push(FormulaItem::Hydrate {
                    multiplier,
                    items: hydrate_items,
                });
                continue;
            }

            if let Some(close) = matching_close(ch) {
                let open_position = self.pos;
                self.pos += 1;
                let mut inner = Vec::new();
                self.parse_items(Some(close), false, &mut inner)?;
                if inner.is_empty() {
                    return Err(ParseError::new(ParseErrorKind::EmptyGroup, open_position));
                }
                if self.peek() != Some(close) {
                    return Err(ParseError::new(
                        ParseErrorKind::UnclosedGroup(ch),
                        open_position,
                    ));
                }
                self.pos += 1;
                let count = self.parse_count_optional()?.unwrap_or(1);
                items.push(FormulaItem::Group {
                    open: ch,
                    close,
                    items: inner,
                    count,
                });
                continue;
            }

            if ch.is_ascii_uppercase() {
                let symbol_start = self.pos;
                self.pos += 1;
                while self.peek().is_some_and(|c| c.is_ascii_lowercase()) {
                    self.pos += 1;
                }
                let symbol: String = self.chars[symbol_start..self.pos].iter().collect();
                if !elements::is_element(&symbol) {
                    return Err(ParseError::new(
                        ParseErrorKind::UnknownElement(symbol),
                        symbol_start,
                    ));
                }
                let count = self.parse_count_optional()?.unwrap_or(1);
                items.push(FormulaItem::Element { symbol, count });
                continue;
            }

            if ch == 'e' {
                // Electron chỉ hợp lệ khi đứng riêng ở cấp ngoài cùng.
                if closing.is_some() || stop_at_dot {
                    return Err(ParseError::new(
                        ParseErrorKind::UnexpectedChar(ch),
                        self.pos,
                    ));
                }
                if self
                    .peek_at(self.pos + 1)
                    .is_some_and(|c| c.is_ascii_lowercase())
                {
                    return Err(ParseError::new(
                        ParseErrorKind::UnexpectedChar(ch),
                        self.pos,
                    ));
                }
                self.pos += 1;
                items.push(FormulaItem::Electron);
                continue;
            }

            if ch.is_ascii_digit() || subscript_digit(ch).is_some() {
                return Err(ParseError::new(ParseErrorKind::InvalidCount, self.pos));
            }

            return Err(ParseError::new(
                ParseErrorKind::UnexpectedChar(ch),
                self.pos,
            ));
        }
        Ok(())
    }

    /// Đọc chỉ số nguyên tử (ASCII hoặc Unicode subscript). `None` nếu không có chữ số.
    fn parse_count_optional(&mut self) -> Result<Option<u32>, ParseError> {
        let start = self.pos;
        let mut value = 0u32;
        let mut any = false;
        while let Some(ch) = self.peek() {
            let digit = if ch.is_ascii_digit() {
                ch as u32 - '0' as u32
            } else if let Some(digit) = subscript_digit(ch) {
                digit
            } else {
                break;
            };
            any = true;
            value = value
                .checked_mul(10)
                .and_then(|v| v.checked_add(digit))
                .ok_or_else(|| ParseError::new(ParseErrorKind::InvalidCount, start))?;
            self.pos += 1;
        }
        if !any {
            return Ok(None);
        }
        if value == 0 {
            return Err(ParseError::new(ParseErrorKind::InvalidCount, start));
        }
        Ok(Some(value))
    }

    // ------------------------------------------------------------------
    // Điện tích
    // ------------------------------------------------------------------

    fn parse_caret_charge(&mut self) -> Result<i32, ParseError> {
        let start = self.pos;
        self.pos += 1; // '^'

        let mut magnitude = 0u32;
        let mut any_digit = false;
        while let Some(ch) = self.peek() {
            let digit = if ch.is_ascii_digit() {
                ch as u32 - '0' as u32
            } else if let Some(digit) = superscript_digit(ch) {
                digit
            } else {
                break;
            };
            any_digit = true;
            magnitude = magnitude
                .checked_mul(10)
                .and_then(|v| v.checked_add(digit))
                .ok_or_else(|| ParseError::new(ParseErrorKind::InvalidCharge, start))?;
            self.pos += 1;
        }

        if !any_digit {
            magnitude = 1;
        }
        if magnitude == 0 {
            return Err(ParseError::new(ParseErrorKind::InvalidCharge, start));
        }

        let sign = match self.peek() {
            Some('+') => {
                self.pos += 1;
                1
            }
            Some('-') => {
                self.pos += 1;
                -1
            }
            Some('⁺') => {
                self.pos += 1;
                1
            }
            Some('⁻') => {
                self.pos += 1;
                -1
            }
            _ => return Err(ParseError::new(ParseErrorKind::InvalidCharge, start)),
        };

        i32::try_from(magnitude)
            .map(|value| value * sign)
            .map_err(|_| ParseError::new(ParseErrorKind::InvalidCharge, start))
    }

    fn parse_unicode_charge(&mut self) -> Result<i32, ParseError> {
        let start = self.pos;
        let mut magnitude = 0u32;
        let mut any_digit = false;
        while let Some(digit) = self.peek().and_then(superscript_digit) {
            any_digit = true;
            magnitude = magnitude
                .checked_mul(10)
                .and_then(|v| v.checked_add(digit))
                .ok_or_else(|| ParseError::new(ParseErrorKind::InvalidCharge, start))?;
            self.pos += 1;
        }
        if !any_digit {
            magnitude = 1;
        }
        if magnitude == 0 {
            return Err(ParseError::new(ParseErrorKind::InvalidCharge, start));
        }

        let sign = match self.peek() {
            Some('⁺') | Some('+') => {
                self.pos += 1;
                1
            }
            Some('⁻') | Some('-') => {
                self.pos += 1;
                -1
            }
            _ => return Err(ParseError::new(ParseErrorKind::InvalidCharge, start)),
        };

        i32::try_from(magnitude)
            .map(|value| value * sign)
            .map_err(|_| ParseError::new(ParseErrorKind::InvalidCharge, start))
    }

    // ------------------------------------------------------------------
    // Trạng thái & mũi tên
    // ------------------------------------------------------------------

    fn looks_like_state_at(&self, index: usize) -> bool {
        if self.peek_at(index) != Some('(') {
            return false;
        }
        let mut cursor = index + 1;
        let mut keyword = String::new();
        while let Some(ch) = self.peek_at(cursor) {
            if ch.is_ascii_lowercase() && keyword.len() < 4 {
                keyword.push(ch);
                cursor += 1;
            } else {
                break;
            }
        }
        if self.peek_at(cursor) != Some(')') {
            return false;
        }
        if !matches!(keyword.as_str(), "s" | "l" | "g" | "aq") {
            return false;
        }
        let after = cursor + 1;
        match self.peek_at(after) {
            None => true,
            Some(ch) if ch.is_whitespace() => true,
            Some('+') | Some('-') | Some('^') => true,
            Some(ch) if is_superscript_char(ch) => true,
            Some(_) => self.arrow_at(after).is_some(),
        }
    }

    fn consume_state(&mut self) -> Result<State, ParseError> {
        let start = self.pos;
        if self.peek() != Some('(') {
            return Err(ParseError::new(ParseErrorKind::InvalidState, start));
        }
        self.pos += 1;
        let mut keyword = String::new();
        while let Some(ch) = self.peek() {
            if ch.is_ascii_lowercase() {
                keyword.push(ch);
                self.pos += 1;
            } else {
                break;
            }
        }
        if self.peek() != Some(')') {
            return Err(ParseError::new(ParseErrorKind::InvalidState, start));
        }
        self.pos += 1;
        State::from_keyword(&keyword)
            .ok_or_else(|| ParseError::new(ParseErrorKind::InvalidState, start))
    }

    /// Trả về `(kiểu mũi tên, độ dài ký tự)` nếu vị trí `index` là một mũi tên.
    fn arrow_at(&self, index: usize) -> Option<(Arrow, usize)> {
        const ARROWS: [(&str, Arrow); 15] = [
            ("<=>", Arrow::Reversible),
            ("<->", Arrow::Reversible),
            ("==>", Arrow::Forward),
            ("-->", Arrow::Forward),
            ("⇌", Arrow::Reversible),
            ("⇄", Arrow::Reversible),
            ("↔", Arrow::Reversible),
            ("⟷", Arrow::Reversible),
            ("⟶", Arrow::Forward),
            ("⟹", Arrow::Forward),
            ("→", Arrow::Forward),
            ("⇒", Arrow::Forward),
            ("->", Arrow::Forward),
            ("=>", Arrow::Forward),
            ("=", Arrow::Forward),
        ];

        for (pattern, kind) in ARROWS {
            let pattern_chars: Vec<char> = pattern.chars().collect();
            if index + pattern_chars.len() > self.chars.len() {
                continue;
            }
            if self.chars[index..index + pattern_chars.len()] == pattern_chars[..] {
                return Some((kind, pattern_chars.len()));
            }
        }
        None
    }
}

fn is_closing_bracket(ch: char) -> bool {
    matches!(ch, ')' | ']' | '}')
}

fn matching_close(ch: char) -> Option<char> {
    match ch {
        '(' => Some(')'),
        '[' => Some(']'),
        '{' => Some('}'),
        _ => None,
    }
}

fn matching_open(ch: char) -> char {
    match ch {
        ')' => '(',
        ']' => '[',
        '}' => '{',
        other => other,
    }
}

fn is_terminator_char(ch: char) -> bool {
    matches!(
        ch,
        '+' | '-' | '^' | '=' | '<' | '>' | '→' | '⟶' | '⇌' | '↔' | '⟷' | '⇄' | '⇒' | '⟹'
    ) || is_superscript_char(ch)
}

fn subscript_digit(ch: char) -> Option<u32> {
    match ch {
        '₀'..='₉' => Some(ch as u32 - '₀' as u32),
        _ => None,
    }
}

fn superscript_digit(ch: char) -> Option<u32> {
    match ch {
        '⁰' => Some(0),
        '¹' => Some(1),
        '²' => Some(2),
        '³' => Some(3),
        '⁴'..='⁹' => Some(ch as u32 - '⁰' as u32),
        _ => None,
    }
}

fn is_superscript_char(ch: char) -> bool {
    superscript_digit(ch).is_some() || matches!(ch, '⁺' | '⁻')
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(input: &str) -> Result<Equation, ParseError> {
        parse_equation(input)
    }

    #[test]
    fn phan_tich_phuong_trinh_don_gian() {
        let eq = parse("2H2 + O2 -> 2H2O").unwrap();
        assert_eq!(eq.left.len(), 2);
        assert_eq!(eq.right.len(), 1);
        assert_eq!(eq.arrow, Arrow::Forward);
        assert_eq!(eq.left[0].coefficient, 2);
        assert!(eq.left[0].explicit_coefficient);
        assert_eq!(eq.left[0].formula.composition().get("H"), Some(&2));
        assert_eq!(eq.right[0].formula.composition().get("O"), Some(&1));
        assert_eq!(eq.right[0].formula.composition().get("H"), Some(&2));
    }

    #[test]
    fn nhan_nhieu_kieu_mui_ten() {
        assert_eq!(parse("H2 + O2 → H2O").unwrap().arrow, Arrow::Forward);
        assert_eq!(parse("H2 + O2 = H2O").unwrap().arrow, Arrow::Forward);
        assert_eq!(parse("N2 + 3H2 <=> 2NH3").unwrap().arrow, Arrow::Reversible);
        assert_eq!(parse("N2 + 3H2 ⇌ 2NH3").unwrap().arrow, Arrow::Reversible);
        assert_eq!(parse("H2 + O2 -> H2O").unwrap().arrow, Arrow::Forward);
    }

    #[test]
    fn nhan_chi_so_unicode_va_trang_thai() {
        let eq = parse("H₂ + O₂ → H₂O").unwrap();
        assert_eq!(eq.left[0].formula.composition().get("H"), Some(&2));
        assert_eq!(eq.right[0].formula.composition().get("O"), Some(&1));

        let eq = parse("NaCl(s) -> NaCl(aq)").unwrap();
        assert_eq!(eq.left[0].formula.state, Some(State::Solid));
        assert_eq!(eq.right[0].formula.state, Some(State::Aqueous));
    }

    #[test]
    fn nhan_nhom_long_nhau() {
        let eq = parse("Ca(OH)2 + H3PO4 -> Ca3(PO4)2 + H2O").unwrap();
        assert_eq!(eq.left[0].formula.composition().get("Ca"), Some(&1));
        assert_eq!(eq.left[0].formula.composition().get("O"), Some(&2));
        assert_eq!(eq.left[0].formula.composition().get("H"), Some(&2));
        assert_eq!(eq.right[0].formula.composition().get("P"), Some(&2));
        assert_eq!(eq.right[0].formula.composition().get("O"), Some(&8));

        let complex = parse("[Fe(CN)6]^3- -> Fe^3+ + 6CN^-").unwrap();
        assert_eq!(complex.left[0].formula.composition().get("Fe"), Some(&1));
        assert_eq!(complex.left[0].formula.composition().get("C"), Some(&6));
        assert_eq!(complex.left[0].formula.composition().get("N"), Some(&6));
        assert_eq!(complex.left[0].formula.charge, -3);
    }

    #[test]
    fn nhan_tinh_the_ngam_nuoc() {
        let eq = parse("CuSO4·5H2O -> CuSO4 + 5H2O").unwrap();
        let comp = eq.left[0].formula.composition();
        assert_eq!(comp.get("Cu"), Some(&1));
        assert_eq!(comp.get("S"), Some(&1));
        assert_eq!(comp.get("O"), Some(&9));
        assert_eq!(comp.get("H"), Some(&10));
        assert_eq!(eq.left[0].formula.items.len(), 4);
        assert!(matches!(
            eq.left[0].formula.items[3],
            FormulaItem::Hydrate { multiplier: 5, .. }
        ));
    }

    #[test]
    fn nhan_dien_tich_co_caret_va_unicode() {
        let eq = parse("Fe^3+ + e^- -> Fe^2+").unwrap();
        assert_eq!(eq.left[0].formula.charge, 3);
        assert_eq!(eq.left[1].formula.charge, -1);
        assert_eq!(eq.right[0].formula.charge, 2);

        let eq = parse("SO₄²⁻ + H⁺ -> HSO₄⁻").unwrap();
        assert_eq!(eq.left[0].formula.charge, -2);
        assert_eq!(eq.left[1].formula.charge, 1);
        assert_eq!(eq.right[0].formula.charge, -1);
        assert_eq!(eq.left[0].formula.composition().get("O"), Some(&4));
    }

    #[test]
    fn nhan_dien_tich_tran_khong_co_caret() {
        let eq = parse("Na+ + Cl- -> NaCl").unwrap();
        assert_eq!(eq.left[0].formula.charge, 1);
        assert_eq!(eq.left[1].formula.charge, -1);
        assert_eq!(eq.right[0].formula.charge, 0);

        let eq = parse("NH4+ + OH- -> NH3 + H2O").unwrap();
        assert_eq!(eq.left[0].formula.charge, 1);
        assert_eq!(eq.left[0].formula.composition().get("H"), Some(&4));
        assert_eq!(eq.left[1].formula.charge, -1);
    }

    #[test]
    fn nhan_trang_thai_sau_dien_tich() {
        let eq = parse("Na^+(aq) + Cl^-(aq) -> NaCl(aq)").unwrap();
        assert_eq!(eq.left[0].formula.charge, 1);
        assert_eq!(eq.left[0].formula.state, Some(State::Aqueous));
        assert_eq!(eq.left[1].formula.charge, -1);
        assert_eq!(eq.left[1].formula.state, Some(State::Aqueous));
        assert_eq!(eq.right[0].formula.state, Some(State::Aqueous));
    }

    #[test]
    fn khong_nham_nhom_nguyen_to_voi_trang_thai() {
        let eq = parse("(S)8 -> S8").unwrap();
        assert_eq!(eq.left[0].formula.composition().get("S"), Some(&8));
        assert_eq!(eq.left[0].formula.state, None);
    }

    #[test]
    fn bao_loi_thieu_mui_ten() {
        let err = parse("H2 + O2").unwrap_err();
        assert_eq!(err.kind, ParseErrorKind::MissingArrow);
    }

    #[test]
    fn bao_loi_nguyen_to_khong_hop_le() {
        let err = parse("Xx + O2 -> XxO2").unwrap_err();
        assert_eq!(err.kind, ParseErrorKind::UnknownElement("Xx".to_string()));
    }

    #[test]
    fn bao_loi_ngoac_khong_dong() {
        let err = parse("Ca(OH2 -> CaO").unwrap_err();
        assert!(matches!(err.kind, ParseErrorKind::UnclosedGroup('(')));
    }

    #[test]
    fn bao_loi_ngoac_rong() {
        let err = parse("Ca()2 -> Ca").unwrap_err();
        assert_eq!(err.kind, ParseErrorKind::EmptyGroup);
    }

    #[test]
    fn bao_loi_ve_trong() {
        let err = parse("H2 + O2 ->").unwrap_err();
        assert_eq!(err.kind, ParseErrorKind::EmptySide);
        let err = parse("H2 + -> H2O").unwrap_err();
        assert_eq!(err.kind, ParseErrorKind::EmptySpecies);
        let err = parse("H2 + O2").unwrap_err();
        assert_eq!(err.kind, ParseErrorKind::MissingArrow);
    }

    #[test]
    fn bao_loi_dien_tich_khong_co_dau() {
        let err = parse("Fe^3 -> Fe").unwrap_err();
        assert_eq!(err.kind, ParseErrorKind::InvalidCharge);
    }

    #[test]
    fn electron_phai_dung_rieng() {
        let err = parse("Fe e^- -> Fe").unwrap_err();
        assert_eq!(err.kind, ParseErrorKind::ElectronMixed);
    }
}
