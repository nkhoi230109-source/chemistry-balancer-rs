//! Cấu trúc và định dạng giải thích từng bước cân bằng (ma trận nguyên tố,
//! khử Gauss–Jordan và cách suy ra bộ hệ số nguyên dương nhỏ nhất).

use crate::chemistry::display::format_formula;
use crate::chemistry::equation::Equation;
use crate::chemistry::rational::Rational;

/// Một chất tham gia hoặc sản phẩm kèm tên ẩn số (`x₁`, `x₂`, ...).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpeciesVar {
    pub var_name: String,
    pub formula: String,
    pub is_left: bool,
}

/// Một bước biến đổi sơ cấp theo hàng trong quá trình khử Gauss–Jordan.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GaussJordanStep {
    pub title: String,
    pub operations: Vec<String>,
    pub pivot_row: Option<usize>,
    pub pivot_col: Option<usize>,
    pub matrix: Vec<Vec<Rational>>,
}

/// Chi tiết cách đọc nghiệm từ ma trận bậc thang rút gọn (RREF) và chuẩn hoá hệ số.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoefficientDerivation {
    pub pivot_columns: Vec<usize>,
    pub free_columns: Vec<usize>,
    /// Các biểu thức tham số suy ra trực tiếp từ RREF (vd: `x₁ (CH₄) = (1/2)t`).
    pub parametric_lines: Vec<String>,
    /// Các vector cơ sở của không gian nghiệm (nullspace).
    pub basis_vectors: Vec<Vec<Rational>>,
    /// Tổ hợp tuyến tính được chọn khi có nhiều hơn 1 biến tự do (`None` nếu chỉ có 1 biến tự do).
    pub chosen_combination: Option<Vec<i128>>,
    /// Nghiệm hữu tỉ dương trước khi quy đồng mẫu số.
    pub rational_solution: Vec<Rational>,
    /// Bội chung nhỏ nhất của các mẫu số dùng để khử phân số.
    pub denominator_lcm: i128,
    /// Ước chung lớn nhất dùng để rút gọn (1 nếu đã tối giản).
    pub gcd_divisor: i128,
    /// Bộ hệ số nguyên dương cuối cùng.
    pub final_coefficients: Vec<u32>,
}

/// Toàn bộ lời giải từng bước cho một phương trình đã cân bằng.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BalanceExplanation {
    pub species: Vec<SpeciesVar>,
    /// Phương trình với ẩn số hệ số, vd: `x₁CH₄ + x₂O₂ → x₃CO₂ + x₄H₂O`.
    pub symbolic_equation: String,
    /// Tên từng hàng của ma trận (ký hiệu nguyên tố, kèm `Điện tích` nếu có).
    pub row_labels: Vec<String>,
    /// Các phương trình đại số bảo toàn tương ứng từng hàng.
    pub conservation_equations: Vec<String>,
    /// Ma trận bảo toàn ban đầu `A` trong hệ `A·x = 0`.
    pub initial_matrix: Vec<Vec<Rational>>,
    /// Các bước biến đổi Gauss–Jordan từ `A` tới dạng RREF.
    pub steps: Vec<GaussJordanStep>,
    /// Ma trận bậc thang rút gọn cuối cùng (RREF).
    pub rref_matrix: Vec<Vec<Rational>>,
    /// Cách thu được bộ hệ số nguyên dương nhỏ nhất từ RREF.
    pub derivation: CoefficientDerivation,
}

/// Tạo tên ẩn `x₁`, `x₂`, ... (chỉ số dưới Unicode, đánh số từ 1).
pub fn var_label(index: usize) -> String {
    let mut out = String::from("x");
    for ch in (index + 1).to_string().chars() {
        out.push(subscript_char(ch));
    }
    out
}

/// Tạo nhãn hàng `R1`, `R2`, ... cho phép biến đổi sơ cấp theo hàng.
pub fn row_label(index: usize) -> String {
    format!("R{}", index + 1)
}

fn subscript_char(ch: char) -> char {
    match ch {
        '0' => '₀',
        '1' => '₁',
        '2' => '₂',
        '3' => '₃',
        '4' => '₄',
        '5' => '₅',
        '6' => '₆',
        '7' => '₇',
        '8' => '₈',
        '9' => '₉',
        _ => ch,
    }
}

/// Dựng danh sách ẩn số và phương trình tượng trưng `x₁A + x₂B → x₃C`.
pub fn build_species_vars(equation: &Equation) -> (Vec<SpeciesVar>, String) {
    let mut vars = Vec::with_capacity(equation.left.len() + equation.right.len());
    let mut left_parts = Vec::with_capacity(equation.left.len());
    let mut right_parts = Vec::with_capacity(equation.right.len());

    for (idx, species) in equation.species().enumerate() {
        let var_name = var_label(idx);
        let formula = format_formula(&species.formula);
        let is_left = idx < equation.left.len();
        let term = format!("{var_name}·{formula}");
        if is_left {
            left_parts.push(term);
        } else {
            right_parts.push(term);
        }
        vars.push(SpeciesVar {
            var_name,
            formula,
            is_left,
        });
    }

    let symbolic = format!(
        "{} {} {}",
        left_parts.join(" + "),
        equation.arrow.symbol(),
        right_parts.join(" + ")
    );
    (vars, symbolic)
}

/// Chuỗi biểu diễn giá trị tuyệt đối của một số hữu tỉ, không tràn số với `i128::MIN`.
fn format_abs_rational(value: Rational) -> String {
    let numerator = value.numerator().unsigned_abs();
    if value.denominator() == 1 {
        numerator.to_string()
    } else {
        format!("{}/{}", numerator, value.denominator())
    }
}

/// Chuỗi biểu diễn `(giá trị tuyệt đối)` hoặc `giá trị tuyệt đối` khi là số nguyên.
fn format_abs_rational_factor(value: Rational) -> String {
    if value.denominator() == 1 {
        format_abs_rational(value)
    } else {
        format!("({})", format_abs_rational(value))
    }
}

/// Định dạng một hàng ma trận thành phương trình tuyến tính thuần nhất, vd `4x₁ − 2x₄ = 0`.
pub fn format_conservation_equation(row: &[Rational], vars: &[SpeciesVar]) -> String {
    let mut out = String::new();
    let mut first = true;

    for (value, var) in row.iter().zip(vars.iter()) {
        if value.is_zero() {
            continue;
        }
        let is_one = value.numerator().unsigned_abs() == 1 && value.denominator() == 1;
        if first {
            if value.is_negative() {
                out.push('−');
            }
            first = false;
        } else if value.is_negative() {
            out.push_str(" − ");
        } else {
            out.push_str(" + ");
        }

        if !is_one {
            if value.denominator() == 1 {
                out.push_str(&value.numerator().unsigned_abs().to_string());
            } else {
                out.push('(');
                out.push_str(&format_abs_rational(*value));
                out.push(')');
            }
        }
        out.push_str(&var.var_name);
    }

    if first {
        out.push('0');
    }
    out.push_str(" = 0");
    out
}

/// Định dạng phép nhân/chia chuẩn hoá hàng pivot về 1.
pub fn format_scale_op(pivot_row: usize, pivot: Rational) -> String {
    let h = row_label(pivot_row);
    if pivot == Rational::from_integer(-1) {
        format!("{h} ← −{h}")
    } else if pivot.denominator() == 1 {
        if pivot.is_negative() {
            format!("{h} ← {h} / (−{})", pivot.numerator().unsigned_abs())
        } else {
            format!("{h} ← {h} / {}", pivot.numerator())
        }
    } else {
        let numerator = pivot.numerator().unsigned_abs();
        let sign = if pivot.is_negative() { "-" } else { "" };
        if numerator == 1 {
            format!("{h} ← ({sign}{})·{h}", pivot.denominator())
        } else {
            format!("{h} ← ({sign}{}/{numerator})·{h}", pivot.denominator())
        }
    }
}

/// Định dạng phép khử `R_target ← R_target − factor·R_pivot`.
pub fn format_elim_op(target_row: usize, pivot_row: usize, factor: Rational) -> String {
    let ht = row_label(target_row);
    let hp = row_label(pivot_row);
    // Phép biến đổi là trừ `factor`; dấu trong chuỗi là dấu của `−factor`.
    let sign = if factor.is_positive() { "−" } else { "+" };
    let is_one = factor.numerator().unsigned_abs() == 1 && factor.denominator() == 1;

    if is_one {
        format!("{ht} ← {ht} {sign} {hp}")
    } else if factor.denominator() == 1 {
        format!(
            "{ht} ← {ht} {sign} {}·{hp}",
            factor.numerator().unsigned_abs()
        )
    } else {
        format!(
            "{ht} ← {ht} {sign} {}·{hp}",
            format_abs_rational_factor(factor)
        )
    }
}

/// Định dạng tổ hợp tuyến tính biểu diễn biến phụ thuộc theo các biến tự do.
pub fn format_parametric_expr(
    var: &SpeciesVar,
    terms: &[(Rational, usize)],
    single_free: bool,
) -> String {
    let lhs = format!("{} ({})", var.var_name, var.formula);
    if terms.is_empty() {
        return format!("{lhs} = 0");
    }

    let mut rhs = String::new();
    let mut first = true;
    for &(coeff, free_idx) in terms {
        if coeff.is_zero() {
            continue;
        }
        let param = if single_free {
            String::from("t")
        } else {
            let mut p = String::from("t");
            for ch in (free_idx + 1).to_string().chars() {
                p.push(subscript_char(ch));
            }
            p
        };
        let abs_is_one = coeff.numerator().unsigned_abs() == 1 && coeff.denominator() == 1;
        if first {
            if coeff.is_negative() {
                rhs.push('−');
            }
            first = false;
        } else if coeff.is_negative() {
            rhs.push_str(" − ");
        } else {
            rhs.push_str(" + ");
        }

        if !abs_is_one {
            if coeff.denominator() == 1 {
                rhs.push_str(&coeff.numerator().unsigned_abs().to_string());
            } else {
                rhs.push('(');
                rhs.push_str(&format_abs_rational(coeff));
                rhs.push(')');
            }
        }
        rhs.push_str(&param);
    }

    if first {
        rhs.push('0');
    }
    format!("{lhs} = {rhs}")
}

/// Định dạng vector hữu tỉ thành chuỗi dạng `(1/2, 1, 1/2, 1)`.
pub fn format_rational_vector(vector: &[Rational]) -> String {
    let parts: Vec<String> = vector.iter().map(ToString::to_string).collect();
    format!("({})", parts.join(", "))
}

/// Nhãn vector cơ sở `v₁`, `v₂`, ... (chỉ số dưới Unicode).
pub fn basis_vector_label(index: usize) -> String {
    let mut out = String::from("v");
    for ch in (index + 1).to_string().chars() {
        out.push(subscript_char(ch));
    }
    out
}

/// Định dạng tổ hợp tuyến tính của các vector cơ sở, vd `2·v₁ + 1·v₂`.
pub fn format_basis_combination(factors: &[i128]) -> String {
    let mut out = String::new();
    let mut first = true;
    for (index, &factor) in factors.iter().enumerate() {
        if factor == 0 {
            continue;
        }
        let abs = factor.unsigned_abs();
        if first {
            if factor < 0 {
                out.push('−');
            }
            first = false;
        } else if factor < 0 {
            out.push_str(" − ");
        } else {
            out.push_str(" + ");
        }
        if abs != 1 {
            out.push_str(&abs.to_string());
            out.push('·');
        }
        out.push_str(&basis_vector_label(index));
    }
    if first {
        out.push('0');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemistry::parser::parse_equation;

    #[test]
    fn dinh_dang_phuong_trinh_bao_toan_de_doc() {
        let eq = parse_equation("CH4 + O2 -> CO2 + H2O").unwrap();
        let (vars, sym) = build_species_vars(&eq);
        assert_eq!(sym, "x₁·CH₄ + x₂·O₂ → x₃·CO₂ + x₄·H₂O");

        let row = [
            Rational::from_integer(4),
            Rational::ZERO,
            Rational::ZERO,
            Rational::from_integer(-2),
        ];
        assert_eq!(format_conservation_equation(&row, &vars), "4x₁ − 2x₄ = 0");
    }

    #[test]
    fn dinh_dang_phep_bien_doi_hang() {
        assert_eq!(format_scale_op(0, Rational::from_integer(4)), "R1 ← R1 / 4");
        assert_eq!(format_scale_op(1, Rational::from_integer(-1)), "R2 ← −R2");
        assert_eq!(format_scale_op(0, Rational::new(3, 2)), "R1 ← (2/3)·R1");
        assert_eq!(
            format_elim_op(1, 0, Rational::from_integer(2)),
            "R2 ← R2 − 2·R1"
        );
        assert_eq!(
            format_elim_op(2, 0, Rational::new(-1, 2)),
            "R3 ← R3 + (1/2)·R1"
        );
    }

    #[test]
    fn dinh_dang_to_hop_vector_co_so() {
        assert_eq!(basis_vector_label(0), "v₁");
        assert_eq!(basis_vector_label(9), "v₁₀");
        assert_eq!(format_basis_combination(&[2, 1]), "2·v₁ + v₂");
        assert_eq!(format_basis_combination(&[2, 0, -3]), "2·v₁ − 3·v₃");
        assert_eq!(format_basis_combination(&[0, 0]), "0");
    }
}
