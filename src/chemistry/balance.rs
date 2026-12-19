//! Cân bằng phương trình hoá học bằng đại số tuyến tính chính xác.
//!
//! Mỗi chất là một ẩn số. Mỗi nguyên tố (và điện tích, nếu có) tạo thành một
//! phương trình tuyến tính thuần nhất. Ta tìm hạt nhân (nullspace) của ma trận
//! hệ số bằng khử Gauss–Jordan trên số hữu tỉ, rồi chọn nghiệm dương nhỏ nhất.

use std::fmt;

use crate::chemistry::equation::Equation;
use crate::chemistry::rational::Rational;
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
    /// Hệ số nguyên vượt quá giới hạn hiển thị hoặc số học vượt i128.
    CoefficientOverflow,
    /// Phép giải vượt quá giới hạn tính toán an toàn.
    TooComplex,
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
            BalanceError::CoefficientOverflow => {
                f.write_str("Hệ số cân bằng quá lớn để tính toán hoặc hiển thị chính xác.")
            }
            BalanceError::TooComplex => f.write_str(
                "Phương trình quá phức tạp để giải trong giới hạn tính toán an toàn.",
            ),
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

    let (reduced, pivots, steps) = rref_with_trace(rows, species_count, &species_vars)?;
    let free_columns: Vec<usize> = (0..species_count)
        .filter(|column| !pivots.contains(column))
        .collect();
    let basis = nullspace_basis(&reduced, &pivots, species_count)?;

    let (chosen_combination, normalized) = if basis.is_empty() {
        return Err(BalanceError::NoSolution);
    } else if basis.len() == 1 {
        let norm = normalize_positive_vector(&basis[0])?.ok_or(BalanceError::NoPositiveSolution)?;
        (None, norm)
    } else {
        let (factors, norm) = solve_multi_free(&reduced, &pivots, &free_columns, &basis)?;
        (Some(factors), norm)
    };

    let single_free = free_columns.len() == 1;
    let mut parametric_lines = Vec::with_capacity(species_count);
    for (col, species_var) in species_vars.iter().enumerate() {
        if let Some(free_idx) = free_columns.iter().position(|&c| c == col) {
            parametric_lines.push(format_parametric_expr(
                species_var,
                &[(Rational::ONE, free_idx)],
                single_free,
            ));
        } else {
            let pivot_row = pivots
                .iter()
                .position(|&p| p == col)
                .expect("cột không tự do phải nằm trong pivots");
            let mut terms = Vec::with_capacity(free_columns.len());
            for (free_idx, &free_col) in free_columns.iter().enumerate() {
                let coefficient = reduced[pivot_row][free_col]
                    .checked_neg()
                    .ok_or(BalanceError::CoefficientOverflow)?;
                terms.push((coefficient, free_idx));
            }
            parametric_lines.push(format_parametric_expr(species_var, &terms, single_free));
        }
    }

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

type RrefOutput = (Vec<Vec<Rational>>, Vec<usize>, Vec<GaussJordanStep>);

/// Khử Gauss–Jordan trên trường hữu tỉ, đồng thời ghi lại từng bước biến đổi hàng.
fn rref_with_trace(
    mut rows: Vec<Vec<Rational>>,
    columns: usize,
    species_vars: &[crate::chemistry::steps::SpeciesVar],
) -> Result<RrefOutput, BalanceError> {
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
                *value = value
                    .checked_div(pivot)
                    .ok_or(BalanceError::CoefficientOverflow)?;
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
                let product = factor
                    .checked_mul(rows[pivot_row][c])
                    .ok_or(BalanceError::CoefficientOverflow)?;
                rows[row][c] = rows[row][c]
                    .checked_sub(product)
                    .ok_or(BalanceError::CoefficientOverflow)?;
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

    Ok((rows, pivots, steps))
}

/// Cơ sở hạt nhân từ ma trận rút gọn: mỗi cột tự do tạo một vector.
fn nullspace_basis(
    reduced: &[Vec<Rational>],
    pivots: &[usize],
    columns: usize,
) -> Result<Vec<Vec<Rational>>, BalanceError> {
    let free_columns: Vec<usize> = (0..columns)
        .filter(|column| !pivots.contains(column))
        .collect();

    let mut basis = Vec::with_capacity(free_columns.len());
    for free in free_columns {
        let mut vector = vec![Rational::ZERO; columns];
        vector[free] = Rational::ONE;
        for (row, &pivot_column) in pivots.iter().enumerate() {
            vector[pivot_column] = reduced[row][free]
                .checked_neg()
                .ok_or(BalanceError::CoefficientOverflow)?;
        }
        basis.push(vector);
    }
    Ok(basis)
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
    let mut rational_solution = Vec::with_capacity(vector.len());
    for &value in vector {
        if sign < 0 {
            rational_solution.push(
                value
                    .checked_neg()
                    .ok_or(BalanceError::CoefficientOverflow)?,
            );
        } else {
            rational_solution.push(value);
        }
    }

    let mut denominator_lcm: i128 = 1;
    for value in &rational_solution {
        denominator_lcm = checked_lcm(denominator_lcm, value.denominator())?;
    }

    let mut integers = Vec::with_capacity(rational_solution.len());
    for value in &rational_solution {
        let factor = denominator_lcm / value.denominator();
        let scaled = value
            .numerator()
            .checked_mul(factor)
            .ok_or(BalanceError::CoefficientOverflow)?;
        integers.push(scaled);
    }

    let divisor = integers
        .iter()
        .fold(0i128, |acc, &value| gcd_i128(acc, value));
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

const HEURISTIC_NODE_BUDGET: u64 = 250_000;
const EXHAUSTIVE_NODE_BUDGET: u64 = 1_000_000;
const SIMPLEX_ITERATION_LIMIT: usize = 100_000;

/// Một nghiệm dương ứng viên: các hệ số tổ hợp của các vector cơ sở (nguyên
/// dương, nguyên tố cùng nhau) và bộ hệ số nguyên dương rút gọn tương ứng.
#[derive(Clone, Debug)]
struct CombinationCandidate {
    factors: Vec<i128>,
    coefficients: Vec<u32>,
    sum: u128,
    max: u32,
    factor_sum: i128,
    factor_max: i128,
}

impl CombinationCandidate {
    fn new(factors: Vec<i128>, coefficients: Vec<u32>) -> Self {
        let sum = coefficients.iter().map(|&value| value as u128).sum();
        let max = coefficients.iter().copied().max().unwrap_or(0);
        let factor_sum = factors.iter().sum();
        let factor_max = factors.iter().copied().max().unwrap_or(0);
        Self {
            factors,
            coefficients,
            sum,
            max,
            factor_sum,
            factor_max,
        }
    }
}

/// So sánh hai nghiệm ứng viên: tổng hệ số, hệ số lớn nhất, thứ tự từ điển
/// của bộ hệ số, rồi mới đến độ lớn của tổ hợp cơ sở.
fn candidate_is_better(a: &CombinationCandidate, b: &CombinationCandidate) -> bool {
    (
        a.sum,
        a.max,
        a.coefficients.as_slice(),
        a.factor_sum,
        a.factor_max,
        a.factors.as_slice(),
    ) < (
        b.sum,
        b.max,
        b.coefficients.as_slice(),
        b.factor_sum,
        b.factor_max,
        b.factors.as_slice(),
    )
}

fn coefficient_sum_i128(candidate: &CombinationCandidate) -> Result<i128, BalanceError> {
    i128::try_from(candidate.sum).map_err(|_| BalanceError::CoefficientOverflow)
}

/// Giải hệ nhiều bậc tự do: tìm một nghiệm hữu tỉ dương chắc chắn tồn tại bằng
/// quy hoạch tuyến tính chính xác (tránh bỏ sót nghiệm), rồi duyệt các tổ hợp
/// nguyên dương của các vector cơ sở để chọn bộ hệ số gọn nhất.
fn solve_multi_free(
    reduced: &[Vec<Rational>],
    pivots: &[usize],
    free_columns: &[usize],
    basis: &[Vec<Rational>],
) -> Result<(Vec<i128>, NormalizedVector), BalanceError> {
    let dimension = basis.len();
    let species_count = basis[0].len();

    // Tìm nhanh một nghiệm nhỏ; nếu có, đây là cận trên tốt cho bước duyệt.
    let heuristic_limit = heuristic_factor_sum_limit(dimension);
    let heuristic =
        search_positive_combinations(basis, heuristic_limit, None, HEURISTIC_NODE_BUDGET)?.0;

    // Quy hoạch tuyến tính chính xác: xác định chắc chắn có nghiệm dương hay
    // không và cung cấp thêm một nghiệm ứng viên bất kể số bậc tự do.
    let lp_candidate = match find_positive_rational_solution(reduced, pivots, species_count)? {
        Some(solution) => Some(candidate_from_rational_solution(
            basis,
            free_columns,
            &solution,
        )?),
        None => None,
    };

    let initial = match (heuristic, lp_candidate) {
        (Some(a), Some(b)) => {
            if candidate_is_better(&b, &a) {
                b
            } else {
                a
            }
        }
        (Some(a), None) => a,
        (None, Some(b)) => b,
        (None, None) => return Err(BalanceError::NoPositiveSolution),
    };

    let limit = coefficient_sum_i128(&initial)?;
    let best = if limit > species_count as i128 {
        // Mọi nghiệm nguyên dương có tổng hệ số ≤ S đều có tổng các biến tự do
        // ≤ S, nên duyệt các bộ hệ số tổ hợp nguyên dương với tổng ≤ S là đủ
        // để không bỏ sót nghiệm tốt hơn cận trên hiện có.
        let (candidate, exhausted) = search_positive_combinations(
            basis,
            limit,
            Some(initial.clone()),
            EXHAUSTIVE_NODE_BUDGET,
        )?;
        if !exhausted {
            // Không được trả về một nghiệm chưa chứng minh là nhỏ nhất.
            return Err(BalanceError::TooComplex);
        }
        candidate.unwrap_or(initial)
    } else {
        initial
    };

    let combination = combine_basis(basis, &best.factors)?;
    let normalized =
        normalize_positive_vector(&combination)?.ok_or(BalanceError::NoPositiveSolution)?;
    debug_assert_eq!(normalized.coefficients, best.coefficients);
    Ok((best.factors, normalized))
}

fn heuristic_factor_sum_limit(dimension: usize) -> i128 {
    let base = match dimension {
        2 => 64,
        3 => 32,
        4 => 16,
        5 => 12,
        _ => 8,
    };
    (dimension as i128).max(base)
}

fn candidate_from_rational_solution(
    basis: &[Vec<Rational>],
    free_columns: &[usize],
    solution: &[Rational],
) -> Result<CombinationCandidate, BalanceError> {
    let mut denominator_lcm = 1i128;
    for &column in free_columns {
        denominator_lcm = checked_lcm(denominator_lcm, solution[column].denominator())?;
    }

    let mut factors = Vec::with_capacity(free_columns.len());
    for &column in free_columns {
        let value = solution[column];
        let scale = denominator_lcm / value.denominator();
        let numerator = value
            .numerator()
            .checked_mul(scale)
            .ok_or(BalanceError::CoefficientOverflow)?;
        if numerator <= 0 {
            return Err(BalanceError::NoPositiveSolution);
        }
        factors.push(numerator);
    }

    let divisor = factors
        .iter()
        .fold(0i128, |acc, &value| gcd_i128(acc, value));
    if divisor > 1 {
        for factor in &mut factors {
            *factor /= divisor;
        }
    }

    let combination = combine_basis(basis, &factors)?;
    let normalized =
        normalize_positive_vector(&combination)?.ok_or(BalanceError::NoPositiveSolution)?;
    Ok(CombinationCandidate::new(factors, normalized.coefficients))
}

fn combine_basis(basis: &[Vec<Rational>], factors: &[i128]) -> Result<Vec<Rational>, BalanceError> {
    let species_count = basis.first().map_or(0, Vec::len);
    let mut combination = vec![Rational::ZERO; species_count];
    for (factor, vector) in factors.iter().zip(basis.iter()) {
        let factor = Rational::from_integer(*factor);
        for (slot, component) in combination.iter_mut().zip(vector.iter()) {
            let product = factor
                .checked_mul(*component)
                .ok_or(BalanceError::CoefficientOverflow)?;
            *slot = slot
                .checked_add(product)
                .ok_or(BalanceError::CoefficientOverflow)?;
        }
    }
    Ok(combination)
}

/// Tìm nghiệm hữu tỉ dương bằng pha I của thuật toán đơn hình chính xác.
///
/// Bài toán tương đương: tìm `x ≥ 1` với `A·x = 0`. Đặt `y = x − 1 ≥ 0`, ta
/// có `R·y = −R·1` (R là các hàng độc lập của ma trận RREF). Thêm biến nhân
/// tạo rồi cực tiểu tổng các biến nhân tạo; nếu giá trị tối ưu bằng 0 thì hệ
/// có nghiệm dương, ngược lại không có.
fn find_positive_rational_solution(
    reduced: &[Vec<Rational>],
    pivots: &[usize],
    columns: usize,
) -> Result<Option<Vec<Rational>>, BalanceError> {
    let rank = pivots.len();
    if rank == 0 {
        return Ok(Some(vec![Rational::ONE; columns]));
    }

    let artificial_start = columns;
    let total_vars = columns + rank;
    let rhs_index = total_vars;
    let mut tableau = Vec::with_capacity(rank);
    let mut basis = Vec::with_capacity(rank);

    for (i, row) in reduced.iter().enumerate().take(rank) {
        let mut row_sum = Rational::ZERO;
        for &value in row {
            row_sum = row_sum
                .checked_add(value)
                .ok_or(BalanceError::CoefficientOverflow)?;
        }
        let flip = row_sum.is_positive();
        let mut tableau_row = Vec::with_capacity(total_vars + 1);
        for &value in row {
            let adjusted = if flip {
                value
                    .checked_neg()
                    .ok_or(BalanceError::CoefficientOverflow)?
            } else {
                value
            };
            tableau_row.push(adjusted);
        }
        for j in 0..rank {
            tableau_row.push(if j == i {
                Rational::ONE
            } else {
                Rational::ZERO
            });
        }
        let rhs = if flip {
            row_sum
        } else {
            row_sum
                .checked_neg()
                .ok_or(BalanceError::CoefficientOverflow)?
        };
        tableau_row.push(rhs);
        tableau.push(tableau_row);
        basis.push(artificial_start + i);
    }

    let mut reduced_costs = vec![Rational::ZERO; total_vars];
    for j in 0..columns {
        let mut column_sum = Rational::ZERO;
        for row in &tableau {
            column_sum = column_sum
                .checked_add(row[j])
                .ok_or(BalanceError::CoefficientOverflow)?;
        }
        reduced_costs[j] = column_sum
            .checked_neg()
            .ok_or(BalanceError::CoefficientOverflow)?;
    }

    let mut iterations = 0usize;
    while let Some(entering) = reduced_costs.iter().position(|value| value.is_negative()) {
        iterations += 1;
        if iterations > SIMPLEX_ITERATION_LIMIT {
            return Err(BalanceError::TooComplex);
        }

        // Quy tắc Bland: chọn biến vào nhỏ nhất (đã làm ở trên), khi rời khỏi
        // cơ sở chọn tỉ lệ nhỏ nhất và hoà thì chọn chỉ số biến cơ sở nhỏ nhất.
        let mut leaving: Option<(Rational, usize, usize)> = None;
        for i in 0..rank {
            let coefficient = tableau[i][entering];
            if coefficient.is_positive() {
                let ratio = tableau[i][rhs_index]
                    .checked_div(coefficient)
                    .ok_or(BalanceError::CoefficientOverflow)?;
                let better = match &leaving {
                    None => true,
                    Some((best_ratio, best_variable, _)) => {
                        match rational_cmp(ratio, *best_ratio)? {
                            std::cmp::Ordering::Less => true,
                            std::cmp::Ordering::Equal => basis[i] < *best_variable,
                            std::cmp::Ordering::Greater => false,
                        }
                    }
                };
                if better {
                    leaving = Some((ratio, basis[i], i));
                }
            }
        }
        let Some((_, _, pivot_row)) = leaving else {
            return Err(BalanceError::TooComplex);
        };

        let pivot = tableau[pivot_row][entering];
        for value in tableau[pivot_row].iter_mut() {
            *value = value
                .checked_div(pivot)
                .ok_or(BalanceError::CoefficientOverflow)?;
        }
        for i in 0..rank {
            if i == pivot_row {
                continue;
            }
            let factor = tableau[i][entering];
            if factor.is_zero() {
                continue;
            }
            for j in 0..=rhs_index {
                let product = factor
                    .checked_mul(tableau[pivot_row][j])
                    .ok_or(BalanceError::CoefficientOverflow)?;
                tableau[i][j] = tableau[i][j]
                    .checked_sub(product)
                    .ok_or(BalanceError::CoefficientOverflow)?;
            }
        }
        let factor = reduced_costs[entering];
        for j in 0..total_vars {
            let product = factor
                .checked_mul(tableau[pivot_row][j])
                .ok_or(BalanceError::CoefficientOverflow)?;
            reduced_costs[j] = reduced_costs[j]
                .checked_sub(product)
                .ok_or(BalanceError::CoefficientOverflow)?;
        }
        basis[pivot_row] = entering;
    }

    let mut objective = Rational::ZERO;
    for (i, &variable) in basis.iter().enumerate() {
        if variable >= artificial_start {
            objective = objective
                .checked_add(tableau[i][rhs_index])
                .ok_or(BalanceError::CoefficientOverflow)?;
        }
    }
    if !objective.is_zero() {
        return Ok(None);
    }

    let mut y = vec![Rational::ZERO; columns];
    for (i, &variable) in basis.iter().enumerate() {
        if variable < columns {
            y[variable] = tableau[i][rhs_index];
        }
    }
    let mut solution = Vec::with_capacity(columns);
    for value in y {
        solution.push(
            value
                .checked_add(Rational::ONE)
                .ok_or(BalanceError::CoefficientOverflow)?,
        );
    }
    Ok(Some(solution))
}

fn rational_cmp(a: Rational, b: Rational) -> Result<std::cmp::Ordering, BalanceError> {
    let difference = a.checked_sub(b).ok_or(BalanceError::CoefficientOverflow)?;
    if difference.is_negative() {
        Ok(std::cmp::Ordering::Less)
    } else if difference.is_zero() {
        Ok(std::cmp::Ordering::Equal)
    } else {
        Ok(std::cmp::Ordering::Greater)
    }
}

struct CombinationSearch {
    row_num: Vec<Vec<i128>>,
    scale: Vec<i128>,
    suffix_pos: Vec<Vec<i128>>,
    suffix_neg: Vec<Vec<i128>>,
    dimension: usize,
    species_count: usize,
    limit: i128,
    best: Option<CombinationCandidate>,
    nodes: u64,
    node_budget: u64,
    exhausted: bool,
    stop: bool,
    perfect_sum: i128,
}

impl CombinationSearch {
    fn new(
        basis: &[Vec<Rational>],
        limit: i128,
        initial: Option<CombinationCandidate>,
        node_budget: u64,
    ) -> Result<Self, BalanceError> {
        let dimension = basis.len();
        let species_count = basis.first().map_or(0, Vec::len);
        let mut row_den = Vec::with_capacity(species_count);
        let mut row_num = vec![vec![0i128; dimension]; species_count];

        for (i, row_num_row) in row_num.iter_mut().enumerate() {
            let mut denominator = 1i128;
            for vector in basis {
                denominator = checked_lcm(denominator, vector[i].denominator())?;
            }
            row_den.push(denominator);
            for (j, vector) in basis.iter().enumerate() {
                let value = vector[i];
                let factor = denominator / value.denominator();
                row_num_row[j] = value
                    .numerator()
                    .checked_mul(factor)
                    .ok_or(BalanceError::CoefficientOverflow)?;
            }
        }

        let mut global_den = 1i128;
        for &denominator in &row_den {
            global_den = checked_lcm(global_den, denominator)?;
        }
        let scale: Vec<i128> = row_den
            .iter()
            .map(|&denominator| global_den / denominator)
            .collect();

        let mut suffix_pos = vec![vec![0i128; dimension + 1]; species_count];
        let mut suffix_neg = vec![vec![0i128; dimension + 1]; species_count];
        for i in 0..species_count {
            for k in (0..dimension).rev() {
                let value = row_num[i][k];
                let positive = if value > 0 { value } else { 0 };
                let negative = if value <= 0 { value } else { 0 };
                suffix_pos[i][k] = suffix_pos[i][k + 1]
                    .checked_add(positive)
                    .ok_or(BalanceError::CoefficientOverflow)?;
                suffix_neg[i][k] = suffix_neg[i][k + 1]
                    .checked_add(negative)
                    .ok_or(BalanceError::CoefficientOverflow)?;
            }
        }

        let mut search = Self {
            row_num,
            scale,
            suffix_pos,
            suffix_neg,
            dimension,
            species_count,
            limit,
            best: initial,
            nodes: 0,
            node_budget,
            exhausted: true,
            stop: false,
            perfect_sum: species_count as i128,
        };
        if let Some(candidate) = &search.best {
            let sum = coefficient_sum_i128(candidate)?;
            if sum < search.limit {
                search.limit = sum;
            }
            if sum == search.perfect_sum {
                search.stop = true;
            }
        }
        Ok(search)
    }

    fn run(&mut self) -> Result<(), BalanceError> {
        if self.stop || self.limit < self.dimension as i128 {
            return Ok(());
        }
        let mut partial = vec![0i128; self.species_count];
        let mut factors = vec![0i128; self.dimension];
        self.recurse(0, 0, 0, &mut partial, &mut factors)
    }

    fn recurse(
        &mut self,
        index: usize,
        partial_sum: i128,
        gcd_so_far: i128,
        partial: &mut [i128],
        factors: &mut [i128],
    ) -> Result<(), BalanceError> {
        if self.stop {
            return Ok(());
        }
        self.nodes = self.nodes.saturating_add(1);
        if self.nodes > self.node_budget {
            self.exhausted = false;
            self.stop = true;
            return Ok(());
        }

        if index == self.dimension {
            // Chỉ xét tổ hợp nguyên tố cùng nhau; mọi tia nghiệm đều có một
            // đại diện như vậy với tổng hệ số tổ hợp không lớn hơn.
            if gcd_so_far != 1 || partial.iter().any(|&value| value <= 0) {
                return Ok(());
            }
            let mut values = Vec::with_capacity(self.species_count);
            let mut divisor = 0i128;
            for (&value, &scale) in partial.iter().zip(self.scale.iter()) {
                let scaled = value
                    .checked_mul(scale)
                    .ok_or(BalanceError::CoefficientOverflow)?;
                if scaled <= 0 {
                    return Ok(());
                }
                divisor = gcd_i128(divisor, scaled);
                values.push(scaled);
            }
            let mut coefficients = Vec::with_capacity(self.species_count);
            for value in values {
                let normalized = value / divisor;
                coefficients.push(
                    u32::try_from(normalized).map_err(|_| BalanceError::CoefficientOverflow)?,
                );
            }
            let candidate = CombinationCandidate::new(factors.to_vec(), coefficients);
            let better = self
                .best
                .as_ref()
                .is_none_or(|best| candidate_is_better(&candidate, best));
            if better {
                let new_limit = coefficient_sum_i128(&candidate)?;
                let perfect = new_limit == self.perfect_sum;
                self.limit = new_limit;
                self.best = Some(candidate);
                if perfect {
                    self.stop = true;
                }
            }
            return Ok(());
        }

        let remaining = self.dimension - index;
        let minimum_rest = (remaining as i128) - 1;
        let max_value = self.limit - partial_sum - minimum_rest;
        if max_value < 1 {
            return Ok(());
        }

        // Nếu ngay cả khi các biến còn lại nhận giá trị lớn nhất có thể, một
        // hàng vẫn không thể dương thì cả nhánh này vô nghiệm. Khi phép tính
        // cận trên vượt i128, bỏ qua việc cắt nhánh để bảo toàn tính đầy đủ.
        for i in 0..self.species_count {
            if let Some(max_possible) =
                self.suffix_pos[i][index]
                    .checked_mul(max_value)
                    .and_then(|positive| {
                        partial[i]
                            .checked_add(self.suffix_neg[i][index])
                            .and_then(|subtotal| subtotal.checked_add(positive))
                    })
                && max_possible <= 0
            {
                return Ok(());
            }
        }

        let mut value = 1i128;
        loop {
            if self.stop {
                break;
            }
            let current_max = self.limit - partial_sum - minimum_rest;
            if value > current_max {
                break;
            }
            factors[index] = value;
            let next_gcd = gcd_i128(gcd_so_far, value);
            for i in 0..self.species_count {
                let delta = self.row_num[i][index]
                    .checked_mul(value)
                    .ok_or(BalanceError::CoefficientOverflow)?;
                partial[i] = partial[i]
                    .checked_add(delta)
                    .ok_or(BalanceError::CoefficientOverflow)?;
            }
            let next_sum = partial_sum
                .checked_add(value)
                .ok_or(BalanceError::CoefficientOverflow)?;
            self.recurse(index + 1, next_sum, next_gcd, partial, factors)?;
            for i in 0..self.species_count {
                let delta = self.row_num[i][index]
                    .checked_mul(value)
                    .ok_or(BalanceError::CoefficientOverflow)?;
                partial[i] -= delta;
            }
            value += 1;
        }
        Ok(())
    }
}

fn search_positive_combinations(
    basis: &[Vec<Rational>],
    limit: i128,
    initial: Option<CombinationCandidate>,
    node_budget: u64,
) -> Result<(Option<CombinationCandidate>, bool), BalanceError> {
    let mut search = CombinationSearch::new(basis, limit, initial, node_budget)?;
    search.run()?;
    Ok((search.best, search.exhausted))
}

fn checked_lcm(a: i128, b: i128) -> Result<i128, BalanceError> {
    debug_assert!(a > 0 && b > 0);
    let divisor = gcd_i128(a, b);
    a.checked_div(divisor)
        .and_then(|quotient| quotient.checked_mul(b))
        .ok_or(BalanceError::CoefficientOverflow)
}

fn gcd_i128(a: i128, b: i128) -> i128 {
    let mut a = a.unsigned_abs();
    let mut b = b.unsigned_abs();
    while b != 0 {
        let remainder = a % b;
        a = b;
        b = remainder;
    }
    i128::try_from(a).unwrap_or(i128::MAX)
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
    fn khong_bo_sot_nghiem_duong_khi_he_so_vuot_gioi_han_cu() {
        // Hệ có 2 bậc tự do. Nghiệm dương nhỏ nhất cần hệ số tổ hợp 34 (> 16),
        // trường hợp giới hạn cũ sẽ báo nhầm là không có nghiệm dương.
        assert_eq!(
            coefficients("O17 + H17O17 -> H17O18 + H17"),
            vec![1, 35, 34, 1]
        );

        // Trường hợp hệ số tổ hợp 200 (> 64): bước tìm nhanh không thấy,
        // phải nhờ quy hoạch tuyến tính chính xác tìm ra nghiệm dương.
        assert_eq!(
            coefficients("O100 + H100O100 -> H100O101 + H100"),
            vec![1, 201, 200, 1]
        );
    }

    #[test]
    fn chon_dung_nghiem_tong_nho_nhat_khi_he_vo_dinh() {
        // Giới hạn cũ (16) chỉ tìm được [3, 4, 20, 2] (tổng 29);
        // nghiệm nhỏ hơn là [3, 3, 18, 1] (tổng 25).
        assert_eq!(coefficients("H2O4 + H5O2 -> HO + H3"), vec![3, 3, 18, 1]);
    }

    #[test]
    fn can_bang_duoc_he_co_hon_bon_bac_tu_do() {
        let equation = parse_equation("H2 + O2 + H2O -> H2O + H2O2 + O3 + H2").unwrap();
        let result = balance(&equation).unwrap();
        assert_eq!(result.coefficients, vec![1, 2, 2, 1, 1, 1, 1]);
        assert!(result.coefficients.iter().all(|&value| value > 0));
        assert!(
            result
                .element_balances
                .iter()
                .all(|row| row.left == row.right)
        );
    }

    #[test]
    fn bao_loi_khi_khong_gian_nghiem_khong_co_vector_duong_mac_du_nhieu_bac_tu_do() {
        // H chỉ xuất hiện ở vế phải nên hệ số của H2O buộc bằng 0; hệ có
        // nhiều bậc tự do nhưng không có nghiệm dương ở mọi chất.
        let equation = parse_equation("C + O2 -> CO + CO2 + H2O").unwrap();
        assert_eq!(balance(&equation), Err(BalanceError::NoPositiveSolution));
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
