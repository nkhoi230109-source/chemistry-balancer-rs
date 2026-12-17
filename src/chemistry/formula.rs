//! Cây cú pháp công thức hoá học.

use std::collections::BTreeMap;

/// Trạng thái vật lý thường gặp trong phương trình.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum State {
    Solid,
    Liquid,
    Gas,
    Aqueous,
}

impl State {
    pub fn keyword(self) -> &'static str {
        match self {
            State::Solid => "s",
            State::Liquid => "l",
            State::Gas => "g",
            State::Aqueous => "aq",
        }
    }

    pub fn from_keyword(keyword: &str) -> Option<Self> {
        match keyword.to_ascii_lowercase().as_str() {
            "s" => Some(State::Solid),
            "l" => Some(State::Liquid),
            "g" => Some(State::Gas),
            "aq" => Some(State::Aqueous),
            _ => None,
        }
    }
}

/// Một thành phần trong công thức.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FormulaItem {
    Element {
        symbol: String,
        count: u32,
    },
    Group {
        open: char,
        close: char,
        items: Vec<FormulaItem>,
        count: u32,
    },
    /// Tinh thể ngậm nước: `· multiplier (items)`, ví dụ `·5H2O`.
    Hydrate {
        multiplier: u32,
        items: Vec<FormulaItem>,
    },
    /// Electron tự do, ký hiệu `e⁻`.
    Electron,
}

/// Công thức của một chất: phần nguyên tử + điện tích + trạng thái.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Formula {
    pub items: Vec<FormulaItem>,
    /// Điện tích ion (0 nếu trung hoà).
    pub charge: i32,
    pub state: Option<State>,
}

impl Formula {
    /// Thành phần nguyên tố, mỗi nguyên tố chỉ xuất hiện một lần.
    pub fn composition(&self) -> BTreeMap<String, i128> {
        let mut result = BTreeMap::new();
        accumulate_items(&self.items, 1, &mut result);
        result
    }

    /// `true` nếu công thức chứa electron tự do.
    pub fn has_electron(&self) -> bool {
        self.items
            .iter()
            .any(|item| matches!(item, FormulaItem::Electron))
    }

    /// `true` nếu công thức không có nguyên tử nào (ví dụ electron).
    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }
}

fn accumulate_items(
    items: &[FormulaItem],
    multiplier: i128,
    result: &mut BTreeMap<String, i128>,
) {
    for item in items {
        match item {
            FormulaItem::Element { symbol, count } => {
                *result.entry(symbol.clone()).or_default() += multiplier * *count as i128;
            }
            FormulaItem::Group { items, count, .. } => {
                accumulate_items(items, multiplier * *count as i128, result);
            }
            FormulaItem::Hydrate {
                multiplier: hydrate_multiplier,
                items,
            } => {
                accumulate_items(items, multiplier * *hydrate_multiplier as i128, result);
            }
            FormulaItem::Electron => {}
        }
    }
}
