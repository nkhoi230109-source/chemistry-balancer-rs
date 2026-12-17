//! Lỗi phân tích cú pháp với thông báo thân thiện bằng tiếng Việt.

use std::fmt;

/// Loại lỗi phân tích cú pháp.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ParseErrorKind {
    EmptyInput,
    MissingArrow,
    EmptySide,
    EmptySpecies,
    MultipleArrows,
    UnexpectedChar(char),
    UnexpectedToken,
    UnknownElement(String),
    UnclosedGroup(char),
    MismatchedGroup { open: char, close: char },
    EmptyGroup,
    InvalidCount,
    InvalidHydrate,
    InvalidCoefficient,
    InvalidCharge,
    InvalidState,
    ElectronMixed,
}

/// Lỗi kèm vị trí ký tự (0-based) trong chuỗi nhập.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseError {
    pub kind: ParseErrorKind,
    /// Vị trí ký tự (không phải byte) trong đầu vào.
    pub position: usize,
    pub message: String,
}

impl ParseError {
    pub fn new(kind: ParseErrorKind, position: usize) -> Self {
        let message = match &kind {
            ParseErrorKind::EmptyInput => {
                "Hãy nhập một phương trình hoá học, ví dụ: Fe + O2 -> Fe2O3.".to_string()
            }
            ParseErrorKind::MissingArrow => {
                "Thiếu mũi tên giữa hai vế. Dùng -> hoặc → để phân tách.".to_string()
            }
            ParseErrorKind::EmptySide => {
                "Mỗi vế của phương trình cần có ít nhất một chất.".to_string()
            }
            ParseErrorKind::EmptySpecies => {
                "Có dấu + hoặc mũi tên bị thiếu chất ở một vế.".to_string()
            }
            ParseErrorKind::MultipleArrows => {
                "Phương trình chỉ được có một mũi tên.".to_string()
            }
            ParseErrorKind::UnexpectedChar(ch) => {
                format!(
                    "Ký tự không hợp lệ '{ch}' tại vị trí {}. Hãy kiểm tra lại công thức.",
                    position + 1
                )
            }
            ParseErrorKind::UnexpectedToken => {
                format!("Không hiểu nội dung tại vị trí {}.", position + 1)
            }
            ParseErrorKind::UnknownElement(symbol) => {
                format!(
                    "Nguyên tố '{symbol}' không có trong bảng tuần hoàn (vị trí {}).",
                    position + 1
                )
            }
            ParseErrorKind::UnclosedGroup(open) => {
                format!(
                    "Thiếu dấu đóng cho nhóm mở bằng '{open}' tại vị trí {}.",
                    position + 1
                )
            }
            ParseErrorKind::MismatchedGroup { open, close } => {
                format!(
                    "Dấu ngoặc không khớp: mở '{open}' nhưng gặp '{close}' tại vị trí {}.",
                    position + 1
                )
            }
            ParseErrorKind::EmptyGroup => {
                "Nhóm trong ngoặc không được để trống.".to_string()
            }
            ParseErrorKind::InvalidCount => {
                format!(
                    "Chỉ số nguyên tử phải là số nguyên dương (vị trí {}).",
                    position + 1
                )
            }
            ParseErrorKind::InvalidHydrate => {
                format!(
                    "Dấu chấm tinh thể '·' cần có công thức ở phía trước (vị trí {}).",
                    position + 1
                )
            }
            ParseErrorKind::InvalidCoefficient => {
                format!(
                    "Hệ số phải là số nguyên dương (vị trí {}).",
                    position + 1
                )
            }
            ParseErrorKind::InvalidCharge => {
                format!(
                    "Điện tích không hợp lệ tại vị trí {}. Ví dụ: Fe^3+, SO4^2- hoặc Cl^-.",
                    position + 1
                )
            }
            ParseErrorKind::InvalidState => {
                format!(
                    "Trạng thái không hợp lệ tại vị trí {}. Chỉ hỗ trợ (s), (l), (g), (aq).",
                    position + 1
                )
            }
            ParseErrorKind::ElectronMixed => {
                "Electron (e⁻) phải đứng riêng, không ghép chung với công thức khác."
                    .to_string()
            }
        };
        Self {
            kind,
            position,
            message,
        }
    }
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for ParseError {}
