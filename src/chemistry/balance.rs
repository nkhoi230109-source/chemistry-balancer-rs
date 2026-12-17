//! Cân bằng phương trình hoá học bằng đại số tuyến tính chính xác.
//!
//! Mỗi chất là một ẩn số. Mỗi nguyên tố (và điện tích, nếu có) tạo thành một
//! phương trình tuyến tính thuần nhất. Ta tìm hạt nhân (nullspace) của ma trận
//! hệ số bằng khử Gauss–Jordan trên số hữu tỉ, rồi chọn nghiệm dương nhỏ nhất.

use std::fmt;

use crate::chemistry::equation::Equation;
use crate::chemistry::rational::{Rational, lcm};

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
                "Không thể cân bằng phương trình này: các nguyên tố không thể bảo toàn đồng thời.",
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

/// Phương trình đã cân bằng kèm dữ liệu kiểm chứng.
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
}

impl BalancedEquation {
    /// Hệ số của một chất ở vị trí `index` theo thứ tự `Equation::species()`.
    pub fn coefficient(&self, index: usize) -> u32 {
        self.coefficients.get(index).copied().unwrap_or(1)
    }
}

/// Tìm bộ hệ số nguyên dương nhỏ nhất để cân bằng phương trình.
pub fn balance(equation: &Equation) -> Result<BalancedEquation, BalanceError> {
    let species: Vec<_> = equation.species().collect();
    let species_count = species.len();
    if species_count == 0 {
        return Err(BalanceError::NoSolution);
    }

    let elements = equation.elements();
    let compositions: Vec<_> = species
        .iter()
        .map(|species| species.formula.composition())
        .collect();

    // Ma trận ràng buộc: mỗi hàng là một nguyên tố (hoặc điện tích).
    let mut rows: Vec<Vec<Rational>> = Vec::new();
    for element in &elements {
        let mut row = vec![Rational::ZERO; species_count];
        for (column, composition) in compositions.iter().enumerate() {
            let count = composition.get(element).copied().unwrap_or(0);
            let sign = if column < equation.left.len() { 1 } else { -1 };
            row[column] = Rational::from_integer(sign * count);
        }
        rows.push(row);
    }
    if equation.is_charged() {
        let mut row = vec![Rational::ZERO; species_count];
        for (column, species) in species.iter().enumerate() {
            let sign = if column < equation.left.len() { 1 } else { -1 };
            row[column] = Rational::from_integer(sign * species.formula.charge as i128);
        }
        rows.push(row);
    }

    let (reduced, pivots) = rref(rows, species_count);
    let basis = nullspace_basis(&reduced, &pivots, species_count);

    let coefficients = match basis.len() {
        0 => return Err(BalanceError::NoSolution),
        1 => positive_integer_vector(&basis[0])?.ok_or(BalanceError::NoPositiveSolution)?,
        free_count => {
            let bound = match free_count {
                2 => 16,
                3 => 8,
                4 => 4,
                _ => return Err(BalanceError::TooManyFreeVariables(free_count)),
            };
            search_positive_combination(&basis, bound)?
                .ok_or(BalanceError::NoPositiveSolution)?
        }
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
    })
}

/// Khử Gauss–Jordan trên trường hữu tỉ. Trả về ma trận rút gọn và các cột pivot.
fn rref(mut rows: Vec<Vec<Rational>>, columns: usize) -> (Vec<Vec<Rational>>, Vec<usize>) {
    let row_count = rows.len();
    let mut pivot_row = 0;
    let mut pivots = Vec::new();

    for column in 0..columns {
        if pivot_row >= row_count {
            break;
        }
        let Some(found) = (pivot_row..row_count).find(|&r| !rows[r][column].is_zero()) else {
            continue;
        };
        rows.swap(pivot_row, found);

        let pivot = rows[pivot_row][column];
        for value in rows[pivot_row].iter_mut() {
            *value = *value / pivot;
        }

        for row in 0..row_count {
            if row == pivot_row || rows[row][column].is_zero() {
                continue;
            }
            let factor = rows[row][column];
            if factor.is_zero() {
                continue;
            }
            for c in 0..columns {
                rows[row][c] = rows[row][c] - factor * rows[pivot_row][c];
            }
        }

        pivots.push(column);
        pivot_row += 1;
    }

    (rows, pivots)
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
fn positive_integer_vector(vector: &[Rational]) -> Result<Option<Vec<u32>>, BalanceError> {
    let all_positive = vector.iter().all(|value| value.is_positive());
    let all_negative = vector.iter().all(|value| value.is_negative());
    if !all_positive && !all_negative {
        return Ok(None);
    }
    let sign = if all_positive { 1 } else { -1 };

    let mut denominator_lcm: i128 = 1;
    for value in vector {
        denominator_lcm = lcm(denominator_lcm, value.denominator());
    }

    let mut integers = Vec::with_capacity(vector.len());
    for value in vector {
        let scaled = value.numerator() * (denominator_lcm / value.denominator()) * sign;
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
    Ok(Some(result))
}

/// Với không gian nghiệm nhiều chiều, tìm tổ hợp nguyên của các vector cơ sở
/// cho nghiệm dương có tổng hệ số nhỏ nhất trong phạm vi `bound`.
fn search_positive_combination(
    basis: &[Vec<Rational>],
    bound: i128,
) -> Result<Option<Vec<u32>>, BalanceError> {
    let dimension = basis.len();
    let species_count = basis[0].len();
    let mut chosen = vec![0i128; dimension];
    let mut best: Option<Vec<u32>> = None;

    fn recurse(
        index: usize,
        dimension: usize,
        bound: i128,
        basis: &[Vec<Rational>],
        species_count: usize,
        chosen: &mut [i128],
        best: &mut Option<Vec<u32>>,
    ) -> Result<(), BalanceError> {
        if index == dimension {
            if chosen.iter().all(|&value| value == 0) {
                return Ok(());
            }
            let mut combination = vec![Rational::ZERO; species_count];
            for (factor, vector) in chosen.iter().zip(basis.iter()) {
                if *factor == 0 {
                    continue;
                }
                let factor = Rational::from_integer(*factor);
                for (slot, component) in combination.iter_mut().zip(vector.iter()) {
                    *slot = *slot + factor * *component;
                }
            }
            if let Some(candidate) = positive_integer_vector(&combination)? {
                let replace = match best {
                    None => true,
                    Some(current) => score(&candidate) < score(current),
                };
                if replace {
                    *best = Some(candidate);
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
        assert_eq!(
            coefficients("CuSO4·5H2O -> CuSO4 + H2O"),
            vec![1, 1, 5]
        );
        assert_eq!(
            coefficients("CuSO4*5H2O -> CuSO4 + H2O"),
            vec![1, 1, 5]
        );
    }

    #[test]
    fn can_bang_ion_va_electron() {
        assert_eq!(coefficients("Fe^3+ + e^- -> Fe^2+"), vec![1, 1, 1]);
        let equation = parse_equation("Fe^3+ + e^- -> Fe^2+").unwrap();
        let result = balance(&equation).unwrap();
        let charge = result.charge_balance.unwrap();
        assert_eq!(charge.left, 2);
        assert_eq!(charge.right, 2);
        assert!(result.element_balances.iter().all(|row| row.left == row.right));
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
}
