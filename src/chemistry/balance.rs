//! Cân bằng phương trình hoá học bằng đại số tuyến tính chính xác.
//!
//! Mỗi chất là một ẩn số. Mỗi nguyên tố (và điện tích, nếu có) tạo thành một
//! phương trình tuyến tính thuần nhất. Ta tìm hạt nhân (nullspace) của ma trận
//! hệ số bằng khử Gauss–Jordan trên số hữu tỉ, rồi chọn nghiệm dương nhỏ nhất.

use std::fmt;

use crate::chemistry::equation::Equation;
use crate::chemistry::rational::{Rational, lcm};
use crate::chemistry::steps::{
    BalanceExplanation, CoefficientDerivation, GaussJordanStep, build_species_vars,
    format_conservation_equation, format_elim_op, format_parametric_expr, format_scale_op,
    row_label,
};

/// Lỗi khi cân bằng.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BalanceError {
    /// Không gian nghiệm chỉ có vector 0.
    NoSolution,
    /// Có nghiệm nhưng không có nghiệm nào dương ở mọi chất.
    NoPositiveSolution,
    /// Quá nhiều bậc tự do để tìm nghiệm nhỏ nhất.
    TooManyFreeVariables(usize),
    /// Hệ số nguyên vượt quá giới hạn hiển thị.
    CoefficientOverflow,
}

impl fmt::Display for BalanceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BalanceError::NoSolution => f.write_str(
                "Không thể cân bằng phương trình này: hệ ràng buộc bảo toàn chỉ có nghiệm tầm thường (mọi hệ số bằng 0).",
            ),
            BalanceError::NoPositiveSolution => f.write_str(
                "Không tìm thấy bộ hệ số nguyên dương cho tất cả các chất. Hãy kiểm tra lại công thức hoặc sản phẩm.",
            ),
            BalanceError::TooManyFreeVariables(count) => write!(
                f,
                "Phương trình có quá nhiều bậc tự do ({count}) để xác định một bộ hệ số duy nhất."
            ),
            BalanceError::CoefficientOverflow => {
                f.write_str("Hệ số cân bằng quá lớn để hiển thị.")
            }
        }
    }
}

impl std::error::Error for BalanceError {}

/// Kết quả đối chiếu số nguyên tử của một nguyên tố ở hai vế.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ElementBalance {
    pub element: String,
    pub left: i128,
    pub right: i128,
}

/// Kết quả đối chiếu tổng điện tích ở hai vế.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChargeBalance {
    pub left: i128,
    pub right: i128,
}

/// Phương trình đã cân bằng kèm dữ liệu kiểm chứng và lời giải từng bước.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BalancedEquation {
    /// Hệ số theo thứ tự: vế trái rồi vế phải.
    pub coefficients: Vec<u32>,
    pub left_coefficients: Vec<u32>,
    pub right_coefficients: Vec<u32>,
    /// Số nguyên tử mỗi nguyên tố ở hai vế (đã bằng nhau).
    pub element_balances: Vec<ElementBalance>,
    /// Tổng điện tích hai vế, chỉ có khi phương trình chứa ion.
    pub charge_balance: Option<ChargeBalance>,
    /// Chi tiết ma trận nguyên tố, khử Gauss–Jordan và cách suy ra hệ số.
    pub explanation: BalanceExplanation,
}

impl BalancedEquation {
    /// Hệ số của một chất ở vị trí `index` theo thứ tự `Equation::species()`.
    pub fn coefficient(&self, index: usize) -> u32 {
        self.coefficients.get(index).copied().unwrap_or(1)
    }
}

struct NormalizedVector {
    coefficients: Vec<u32>,
    rational_solution: Vec<Rational>,
    denominator_lcm: i128,
    gcd_divisor: i128,
}

/// Tìm bộ hệ số nguyên dương nhỏ nhất để cân bằng phương trình.
pub fn balance(equation: &Equation) -> Result<BalancedEquation, BalanceError> {
    let species: Vec<_> = equation.species().collect();
    let species_count = species.len();
    if species_count == 0 {
        return Err(BalanceError::NoSolution);
    }

    let (species_vars, symbolic_equation) = build_species_vars(equation);
    let elements = equation.elements();
    let compositions: Vec<_> = species
        .iter()
        .map(|species| species.formula.composition())
        .collect();

    // Ma trận ràng buộc: mỗi hàng là một nguyên tố (hoặc điện tích).
    let mut row_labels = Vec::with_capacity(elements.len() + usize::from(equation.is_charged()));
    let mut rows: Vec<Vec<Rational>> = Vec::new();
    for element in &elements {
        row_labels.push(element.clone());
        let mut row = vec![Rational::ZERO; species_count];
        for (column, composition) in compositions.iter().enumerate() {
            let count = composition.get(element).copied().unwrap_or(0);
            let sign = if column < equation.left.len() { 1 } else { -1 };
            row[column] = Rational::from_integer(sign * count);
        }
        rows.push(row);
    }
    if equation.is_charged() {
        row_labels.push(String::from("Điện tích"));
        let mut row = vec![Rational::ZERO; species_count];
        for (column, species) in species.iter().enumerate() {
            let sign = if column < equation.left.len() { 1 } else { -1 };
            row[column] = Rational::from_integer(sign * species.formula.charge as i128);
        }
        rows.push(row);
    }

    let initial_matrix = rows.clone();
    let conservation_equations: Vec<String> = initial_matrix
        .iter()
        .map(|row| format_conservation_equation(row, &species_vars))
        .collect();

    let (reduced, pivots, steps) = rref_with_trace(rows, species_count, &species_vars);
    let free_columns: Vec<usize> = (0..species_count)
        .filter(|column| !pivots.contains(column))
        .collect();
    let basis = nullspace_basis(&reduced, &pivots, species_count);

    let (chosen_combination, normalized) = match basis.len() {
        0 => return Err(BalanceError::NoSolution),
        1 => {
            let norm =
                normalize_positive_vector(&basis[0])?.ok_or(BalanceError::NoPositiveSolution)?;
            (None, norm)
        }
        free_count => {
            let bound = match free_count {
                2 => 16,
                3 => 8,
                4 => 4,
                _ => return Err(BalanceError::TooManyFreeVariables(free_count)),
            };
            let (chosen, norm) = search_positive_combination(&basis, bound)?
                .ok_or(BalanceError::NoPositiveSolution)?;
            (Some(chosen), norm)
        }
    };

    let single_free = free_columns.len() == 1;
    let parametric_lines: Vec<String> = (0..species_count)
        .map(|col| {
            if let Some(free_idx) = free_columns.iter().position(|&c| c == col) {
                format_parametric_expr(
                    &species_vars[col],
                    &[(Rational::ONE, free_idx)],
                    single_free,
                )
            } else {
                let pivot_row = pivots
                    .iter()
                    .position(|&p| p == col)
                    .expect("cột không tự do phải nằm trong pivots");
                let terms: Vec<(Rational, usize)> = free_columns
                    .iter()
                    .enumerate()
                    .map(|(free_idx, &free_col)| (-reduced[pivot_row][free_col], free_idx))
                    .collect();
                format_parametric_expr(&species_vars[col], &terms, single_free)
            }
        })
        .collect();

    let coefficients = normalized.coefficients;
    let explanation = BalanceExplanation {
        species: species_vars,
        symbolic_equation,
        row_labels,
        conservation_equations,
        initial_matrix,
        steps,
        rref_matrix: reduced,
        derivation: CoefficientDerivation {
            pivot_columns: pivots,
            free_columns,
            parametric_lines,
            basis_vectors: basis,
            chosen_combination,
            rational_solution: normalized.rational_solution,
            denominator_lcm: normalized.denominator_lcm,
            gcd_divisor: normalized.gcd_divisor,
            final_coefficients: coefficients.clone(),
        },
    };

    // Đối chiếu lại để tạo bảng kiểm chứng.
    let mut element_balances = Vec::with_capacity(elements.len());
    for element in &elements {
        let mut left = 0i128;
        let mut right = 0i128;
        for (column, composition) in compositions.iter().enumerate() {
            let count = composition.get(element).copied().unwrap_or(0);
            let contribution = count * coefficients[column] as i128;
            if column < equation.left.len() {
                left += contribution;
            } else {
                right += contribution;
            }
        }
        debug_assert_eq!(left, right, "nguyên tố {element} chưa cân bằng");
        element_balances.push(ElementBalance {
            element: element.clone(),
            left,
            right,
        });
    }

    let charge_balance = if equation.is_charged() {
        let mut left = 0i128;
        let mut right = 0i128;
        for (column, species) in species.iter().enumerate() {
            let contribution = species.formula.charge as i128 * coefficients[column] as i128;
            if column < equation.left.len() {
                left += contribution;
            } else {
                right += contribution;
            }
        }
        debug_assert_eq!(left, right, "điện tích chưa cân bằng");
        Some(ChargeBalance { left, right })
    } else {
        None
    };

    let left_count = equation.left.len();
    Ok(BalancedEquation {
        left_coefficients: coefficients[..left_count].to_vec(),
        right_coefficients: coefficients[left_count..].to_vec(),
        coefficients,
        element_balances,
        charge_balance,
        explanation,
    })
}

/// Khử Gauss–Jordan trên trường hữu tỉ, đồng thời ghi lại từng bước biến đổi hàng.
fn rref_with_trace(
    mut rows: Vec<Vec<Rational>>,
    columns: usize,
    species_vars: &[crate::chemistry::steps::SpeciesVar],
) -> (Vec<Vec<Rational>>, Vec<usize>, Vec<GaussJordanStep>) {
    let row_count = rows.len();
    let mut pivot_row = 0;
    let mut pivots = Vec::new();
    let mut steps = Vec::new();

    for column in 0..columns {
        if pivot_row >= row_count {
            break;
        }
        let Some(found) = (pivot_row..row_count).find(|&r| !rows[r][column].is_zero()) else {
            continue;
        };

        let mut ops = Vec::new();
        if found != pivot_row {
            rows.swap(pivot_row, found);
            ops.push(format!(
                "Hoán đổi {} ↔ {}",
                row_label(pivot_row),
                row_label(found)
            ));
        }

        let pivot = rows[pivot_row][column];
        if pivot != Rational::ONE {
            for value in rows[pivot_row].iter_mut() {
                *value = *value / pivot;
            }
            ops.push(format_scale_op(pivot_row, pivot));
        }

        for row in 0..row_count {
            if row == pivot_row || rows[row][column].is_zero() {
                continue;
            }
            let factor = rows[row][column];
            ops.push(format_elim_op(row, pivot_row, factor));
            for c in 0..columns {
                rows[row][c] = rows[row][c] - factor * rows[pivot_row][c];
            }
        }

        if !ops.is_empty() {
            let var = &species_vars[column];
            steps.push(GaussJordanStep {
                title: format!(
                    "Bước {}: Khử theo cột {} ({}) tại hàng {}",
                    steps.len() + 1,
                    var.var_name,
                    var.formula,
                    row_label(pivot_row)
                ),
                operations: ops,
                pivot_row: Some(pivot_row),
                pivot_col: Some(column),
                matrix: rows.clone(),
            });
        }

        pivots.push(column);
        pivot_row += 1;
    }

    if steps.is_empty() {
        steps.push(GaussJordanStep {
            title: String::from("Bước 1: Kiểm tra dạng bậc thang rút gọn"),
            operations: vec![String::from(
                "Ma trận đã ở dạng bậc thang rút gọn (RREF), không cần biến đổi thêm.",
            )],
            pivot_row: None,
            pivot_col: None,
            matrix: rows.clone(),
        });
    }

    (rows, pivots, steps)
}

/// Cơ sở hạt nhân từ ma trận rút gọn: mỗi cột tự do tạo một vector.
fn nullspace_basis(
    reduced: &[Vec<Rational>],
    pivots: &[usize],
    columns: usize,
) -> Vec<Vec<Rational>> {
    let free_columns: Vec<usize> = (0..columns)
        .filter(|column| !pivots.contains(column))
        .collect();

    free_columns
        .into_iter()
        .map(|free| {
            let mut vector = vec![Rational::ZERO; columns];
            vector[free] = Rational::ONE;
            for (row, &pivot_column) in pivots.iter().enumerate() {
                vector[pivot_column] = -reduced[row][free];
            }
            vector
        })
        .collect()
}

/// Chuẩn hoá vector hữu tỉ thành hệ số nguyên dương nguyên thuỷ.
///
/// Trả về `Ok(None)` nếu vector có phần tử bằng 0 hoặc trộn dấu.
fn normalize_positive_vector(
    vector: &[Rational],
) -> Result<Option<NormalizedVector>, BalanceError> {
    let all_positive = vector.iter().all(|value| value.is_positive());
    let all_negative = vector.iter().all(|value| value.is_negative());
    if !all_positive && !all_negative {
        return Ok(None);
    }
    let sign = if all_positive { 1 } else { -1 };
    let rational_solution: Vec<Rational> = vector
        .iter()
        .map(|&value| if sign < 0 { -value } else { value })
        .collect();

    let mut denominator_lcm: i128 = 1;
    for value in &rational_solution {
        denominator_lcm = lcm(denominator_lcm, value.denominator());
    }

    let mut integers = Vec::with_capacity(rational_solution.len());
    for value in &rational_solution {
        let scaled = value.numerator() * (denominator_lcm / value.denominator());
        integers.push(scaled);
    }

    let divisor = integers
        .iter()
        .fold(0i128, |acc, value| gcd_i128(acc, value.abs()));
    if divisor == 0 {
        return Ok(None);
    }

    let mut result = Vec::with_capacity(integers.len());
    for value in integers {
        let normalized = value / divisor;
        let coefficient =
            u32::try_from(normalized).map_err(|_| BalanceError::CoefficientOverflow)?;
        result.push(coefficient);
    }
    Ok(Some(NormalizedVector {
        coefficients: result,
        rational_solution,
        denominator_lcm,
        gcd_divisor: divisor,
    }))
}

/// Với không gian nghiệm nhiều chiều, tìm tổ hợp nguyên của các vector cơ sở
/// cho nghiệm dương có tổng hệ số nhỏ nhất trong phạm vi `bound`.
///
/// Tổ hợp được lưu ở dạng chuẩn: đổi dấu nếu cả vector lẫn hệ số đều âm, rồi
/// chia hết cho ƯCLN của các hệ số, để phần giải thích luôn hiển thị tổ hợp
/// nguyên tố giản và nghiệm hữu tỉ dương tương ứng (thay vì một bội lớn bất kỳ).
fn search_positive_combination(
    basis: &[Vec<Rational>],
    bound: i128,
) -> Result<Option<(Vec<i128>, NormalizedVector)>, BalanceError> {
    let dimension = basis.len();
    let species_count = basis[0].len();
    let mut chosen = vec![0i128; dimension];
    let mut best: Option<(Vec<i128>, NormalizedVector)> = None;

    fn candidate_key(
        factors: &[i128],
        normalized: &NormalizedVector,
    ) -> (u128, u32, Vec<u32>, i128, i128, Vec<i128>) {
        let (sum, max, coefficients) = score(&normalized.coefficients);
        let factor_l1 = factors.iter().map(|value| value.abs()).sum();
        let factor_max = factors.iter().map(|value| value.abs()).max().unwrap_or(0);
        (
            sum,
            max,
            coefficients,
            factor_l1,
            factor_max,
            factors.to_vec(),
        )
    }

    fn recurse(
        index: usize,
        dimension: usize,
        bound: i128,
        basis: &[Vec<Rational>],
        species_count: usize,
        chosen: &mut [i128],
        best: &mut Option<(Vec<i128>, NormalizedVector)>,
    ) -> Result<(), BalanceError> {
        if index == dimension {
            if chosen.iter().all(|&value| value == 0) {
                return Ok(());
            }
            let mut factors = chosen.to_vec();
            let mut combination = vec![Rational::ZERO; species_count];
            for (factor, vector) in factors.iter().zip(basis.iter()) {
                if *factor == 0 {
                    continue;
                }
                let factor = Rational::from_integer(*factor);
                for (slot, component) in combination.iter_mut().zip(vector.iter()) {
                    *slot = *slot + factor * *component;
                }
            }

            let all_positive = combination.iter().all(|value| value.is_positive());
            let all_negative = combination.iter().all(|value| value.is_negative());
            if !all_positive && !all_negative {
                return Ok(());
            }
            if all_negative {
                for factor in &mut factors {
                    *factor = -*factor;
                }
                for value in &mut combination {
                    *value = -*value;
                }
            }

            // Rút gọn bội chung của tổ hợp để giữ hệ số nhỏ, dễ đọc.
            let common = factors
                .iter()
                .fold(0i128, |acc, value| gcd_i128(acc, *value));
            if common > 1 {
                for factor in &mut factors {
                    *factor /= common;
                }
                let common = Rational::from_integer(common);
                for value in &mut combination {
                    *value = *value / common;
                }
            }

            if let Some(candidate) = normalize_positive_vector(&combination)? {
                let key = candidate_key(&factors, &candidate);
                let replace = match best {
                    None => true,
                    Some((current_factors, current)) => {
                        key < candidate_key(current_factors, current)
                    }
                };
                if replace {
                    *best = Some((factors, candidate));
                }
            }
            return Ok(());
        }

        for value in -bound..=bound {
            chosen[index] = value;
            recurse(
                index + 1,
                dimension,
                bound,
                basis,
                species_count,
                chosen,
                best,
            )?;
        }
        Ok(())
    }

    recurse(
        0,
        dimension,
        bound,
        basis,
        species_count,
        &mut chosen,
        &mut best,
    )?;
    Ok(best)
}

fn score(vector: &[u32]) -> (u128, u32, Vec<u32>) {
    let sum = vector.iter().map(|&value| value as u128).sum();
    let max = vector.iter().copied().max().unwrap_or(0);
    (sum, max, vector.to_vec())
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let remainder = a % b;
        a = b;
        b = remainder;
    }
    a
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemistry::parser::parse_equation;

    fn coefficients(input: &str) -> Vec<u32> {
        let equation = parse_equation(input).unwrap();
        balance(&equation).unwrap().coefficients
    }

    #[test]
    fn can_bang_phuong_trinh_don_gian() {
        assert_eq!(coefficients("H2 + O2 -> H2O"), vec![2, 1, 2]);
        assert_eq!(coefficients("Fe + O2 -> Fe2O3"), vec![4, 3, 2]);
        assert_eq!(coefficients("CH4 + O2 -> CO2 + H2O"), vec![1, 2, 1, 2]);
        assert_eq!(coefficients("KClO3 -> KCl + O2"), vec![2, 2, 3]);
        assert_eq!(coefficients("Al + HCl -> AlCl3 + H2"), vec![2, 6, 2, 3]);
    }

    #[test]
    fn bo_qua_he_so_nhap_sai() {
        let equation = parse_equation("7H2 + 2O2 -> 9H2O").unwrap();
        let result = balance(&equation).unwrap();
        assert_eq!(result.coefficients, vec![2, 1, 2]);
        assert_eq!(result.left_coefficients, vec![2, 1]);
        assert_eq!(result.right_coefficients, vec![2]);
    }

    #[test]
    fn can_bang_co_nhom_va_tinh_the() {
        assert_eq!(
            coefficients("Ca(OH)2 + H3PO4 -> Ca3(PO4)2 + H2O"),
            vec![3, 2, 1, 6]
        );
        assert_eq!(coefficients("CuSO4·5H2O -> CuSO4 + H2O"), vec![1, 1, 5]);
        assert_eq!(coefficients("CuSO4*5H2O -> CuSO4 + H2O"), vec![1, 1, 5]);
    }

    #[test]
    fn can_bang_ion_va_electron() {
        assert_eq!(coefficients("Fe^3+ + e^- -> Fe^2+"), vec![1, 1, 1]);
        let equation = parse_equation("Fe^3+ + e^- -> Fe^2+").unwrap();
        let result = balance(&equation).unwrap();
        let charge = result.charge_balance.unwrap();
        assert_eq!(charge.left, 2);
        assert_eq!(charge.right, 2);
        assert!(
            result
                .element_balances
                .iter()
                .all(|row| row.left == row.right)
        );
    }

    #[test]
    fn can_bang_phan_ung_oxi_hoa_khu_phuc_tap() {
        assert_eq!(
            coefficients("MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O"),
            vec![1, 5, 8, 1, 5, 4]
        );
        assert_eq!(
            coefficients("Cr2O7^2- + Fe^2+ + H^+ -> Cr^3+ + Fe^3+ + H2O"),
            vec![1, 6, 14, 2, 6, 7]
        );
    }

    #[test]
    fn can_bang_he_vo_dinh_chon_nghiem_nho_nhat() {
        // C + O2 -> CO + CO2 có vô số nghiệm dương; chọn 3, 2, 2, 1.
        assert_eq!(coefficients("C + O2 -> CO + CO2"), vec![3, 2, 2, 1]);
    }

    #[test]
    fn bao_loi_khong_the_can_bang() {
        let no_solution = parse_equation("H2 + O2 -> Fe").unwrap();
        assert_eq!(balance(&no_solution), Err(BalanceError::NoSolution));

        // Natri chỉ có ở vế trái nên không thể có hệ số dương.
        let no_positive = parse_equation("Na + Cl2 -> NaCl + H2").unwrap();
        assert_eq!(balance(&no_positive), Err(BalanceError::NoPositiveSolution));
    }

    #[test]
    fn bao_loi_khong_bao_toan_dien_tich() {
        let equation = parse_equation("Fe^2+ -> Fe^3+ + e^-").unwrap();
        // Phương trình này thực chất cân bằng được: Fe giữ nguyên, điện tích 2 = 3 - 1.
        assert_eq!(balance(&equation).unwrap().coefficients, vec![1, 1, 1]);

        let equation = parse_equation("Fe^2+ + e^- -> Fe^2+").unwrap();
        // Electron dư ở vế trái nên hệ số của nó buộc phải bằng 0: không có nghiệm dương.
        assert_eq!(balance(&equation), Err(BalanceError::NoPositiveSolution));
    }

    #[test]
    fn bang_kiem_chung_dung_so_nguyen_tu() {
        let equation = parse_equation("C3H8 + O2 -> CO2 + H2O").unwrap();
        let result = balance(&equation).unwrap();
        assert_eq!(result.coefficients, vec![1, 5, 3, 4]);
        let carbon = result
            .element_balances
            .iter()
            .find(|row| row.element == "C")
            .unwrap();
        assert_eq!((carbon.left, carbon.right), (3, 3));
        let oxygen = result
            .element_balances
            .iter()
            .find(|row| row.element == "O")
            .unwrap();
        assert_eq!((oxygen.left, oxygen.right), (10, 10));
        let hydrogen = result
            .element_balances
            .iter()
            .find(|row| row.element == "H")
            .unwrap();
        assert_eq!((hydrogen.left, hydrogen.right), (8, 8));
    }

    #[test]
    fn giai_thich_tung_buoc_day_du_va_chinh_xac() {
        let equation = parse_equation("CH4 + O2 -> CO2 + H2O").unwrap();
        let result = balance(&equation).unwrap();
        let exp = &result.explanation;

        assert_eq!(exp.species.len(), 4);
        assert_eq!(exp.row_labels, vec!["H", "C", "O"]);
        assert_eq!(exp.initial_matrix.len(), 3);
        assert!(!exp.steps.is_empty());
        assert_eq!(exp.derivation.denominator_lcm, 2);
        assert_eq!(exp.derivation.final_coefficients, vec![1, 2, 1, 2]);
        assert_eq!(exp.derivation.parametric_lines.len(), 4);

        // Trường hợp đa nghiệm: C + O2 -> CO + CO2
        let multi = parse_equation("C + O2 -> CO + CO2").unwrap();
        let multi_res = balance(&multi).unwrap();
        assert_eq!(multi_res.explanation.derivation.basis_vectors.len(), 2);
        assert!(
            multi_res
                .explanation
                .derivation
                .chosen_combination
                .is_some()
        );
        assert_eq!(
            multi_res.explanation.derivation.parametric_lines,
            vec![
                "x₁ (C) = t₁ + t₂",
                "x₂ (O₂) = (1/2)t₁ + t₂",
                "x₃ (CO) = t₁",
                "x₄ (CO₂) = t₂",
            ]
        );
        assert_eq!(
            multi_res.explanation.derivation.chosen_combination,
            Some(vec![2, 1])
        );
        assert_eq!(
            multi_res.explanation.derivation.final_coefficients,
            vec![3, 2, 2, 1]
        );
    }

    #[test]
    fn giai_thich_phuc_tap_ghi_dung_tung_buoc() {
        let raw = "K₄[Fe(CN)₆] + KMnO₄ + H₂SO₄ → K₂SO₄ + MnSO₄ + Fe₂(SO₄)₃ + HNO₃ + CO₂ + H₂O";
        let equation = parse_equation(raw).unwrap();
        let result = balance(&equation).unwrap();
        let exp = &result.explanation;

        assert_eq!(
            exp.row_labels,
            vec!["H", "C", "N", "O", "S", "K", "Mn", "Fe"]
        );
        assert_eq!(exp.species.len(), 9);
        assert_eq!(exp.conservation_equations.len(), 8);
        assert_eq!(exp.conservation_equations[0], "2x₃ − x₇ − 2x₉ = 0");
        assert_eq!(exp.conservation_equations[7], "x₁ − 2x₆ = 0");

        assert_eq!(exp.steps.len(), 8);
        for step in &exp.steps {
            assert!(step.title.starts_with("Bước "));
            assert_eq!(step.matrix.len(), 8);
            assert!(step.matrix.iter().all(|row| row.len() == 9));
        }
        assert_eq!(exp.rref_matrix[7][7], Rational::ONE);
        assert_eq!(exp.rref_matrix[7][8], Rational::new(-15, 47));

        let deriv = &exp.derivation;
        assert_eq!(deriv.pivot_columns, vec![0, 1, 2, 3, 4, 5, 6, 7]);
        assert_eq!(deriv.free_columns, vec![8]);
        assert_eq!(deriv.chosen_combination, None);
        assert_eq!(deriv.parametric_lines[0], "x₁ (K₄[Fe(CN)₆]) = (5/94)t");
        assert_eq!(deriv.parametric_lines[8], "x₉ (H₂O) = t");
        assert_eq!(deriv.denominator_lcm, 188);
        assert_eq!(deriv.gcd_divisor, 1);
        assert_eq!(
            deriv.final_coefficients,
            vec![10, 122, 218, 81, 122, 5, 60, 60, 188]
        );
    }
}
