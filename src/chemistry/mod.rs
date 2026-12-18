//! Lõi cân bằng phương trình hoá học.
//!
//! Module này không phụ thuộc vào giao diện và có thể tái sử dụng cho CLI,
//! web hoặc các bài kiểm thử tự động.

pub mod balance;
pub mod display;
pub mod elements;
pub mod equation;
pub mod error;
pub mod formula;
pub mod parser;
pub mod rational;
pub mod steps;

pub use balance::{BalanceError, BalancedEquation, ChargeBalance, ElementBalance, balance};
pub use elements::{ElementCategory, ElementInfo, element_info, elements_in_table};
pub use equation::{Arrow, Equation, Species};
pub use error::{ParseError, ParseErrorKind};
pub use formula::{Formula, FormulaItem, State};
pub use parser::parse_equation;
pub use steps::{BalanceExplanation, CoefficientDerivation, GaussJordanStep, SpeciesVar};
