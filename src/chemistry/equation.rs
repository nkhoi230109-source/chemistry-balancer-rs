//! Mô hình phương trình hoá học và các thao tác trên đó.

use crate::chemistry::formula::Formula;

/// Kiểu mũi tên phản ứng.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Arrow {
    /// Phản ứng một chiều: `→`
    Forward,
    /// Phản ứng thuận nghịch: `⇌`
    Reversible,
}

impl Arrow {
    pub fn symbol(self) -> &'static str {
        match self {
            Arrow::Forward => "→",
            Arrow::Reversible => "⇌",
        }
    }
}

/// Một chất trong phương trình, kèm hệ số người dùng đã nhập (nếu có).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Species {
    /// Hệ số nhập vào (mặc định 1).
    pub coefficient: u32,
    /// Người dùng có gõ hệ số `1` hay không (để hiển thị xem trước).
    pub explicit_coefficient: bool,
    pub formula: Formula,
}

impl Species {
    pub fn new(formula: Formula) -> Self {
        Self {
            coefficient: 1,
            explicit_coefficient: false,
            formula,
        }
    }
}

/// Phương trình hoá học đã phân tích cú pháp.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Equation {
    pub left: Vec<Species>,
    pub right: Vec<Species>,
    pub arrow: Arrow,
}

impl Equation {
    /// Tất cả chất theo thứ tự: vế trái rồi vế phải.
    pub fn species(&self) -> impl Iterator<Item = &Species> {
        self.left.iter().chain(self.right.iter())
    }

    pub fn species_count(&self) -> usize {
        self.left.len() + self.right.len()
    }

    /// Hệ số người dùng đã nhập, theo thứ tự `species()`.
    pub fn input_coefficients(&self) -> Vec<u32> {
        self.species().map(|species| species.coefficient).collect()
    }

    /// Tập nguyên tố xuất hiện trong phương trình, sắp theo số hiệu nguyên tử.
    pub fn elements(&self) -> Vec<String> {
        let mut symbols: Vec<String> = self
            .species()
            .flat_map(|species| species.formula.composition().into_keys())
            .collect();
        symbols.sort_by_key(|symbol| {
            crate::chemistry::elements::atomic_number(symbol).unwrap_or(u32::MAX)
        });
        symbols.dedup();
        symbols
    }

    /// `true` nếu có ít nhất một chất mang điện tích khác 0.
    pub fn is_charged(&self) -> bool {
        self.species().any(|species| species.formula.charge != 0)
    }
}
