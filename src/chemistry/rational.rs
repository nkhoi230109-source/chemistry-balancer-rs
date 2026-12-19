//! Số hữu tỉ chính xác dùng cho khử Gauss–Jordan.
//!
//! Cân bằng phương trình là bài toán tìm hạt nhân (nullspace) của ma trận
//! nguyên. Dùng số hữu tỉ tuyệt đối tránh hoàn toàn sai số dấu phẩy động.

use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// Phân số tối giản `num / den` với `den > 0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Rational {
    num: i128,
    den: i128,
}

impl Rational {
    pub const ZERO: Self = Self { num: 0, den: 1 };
    pub const ONE: Self = Self { num: 1, den: 1 };

    /// Tạo phân số và tự động rút gọn. `den` khác 0.
    pub fn new(num: i128, den: i128) -> Self {
        Self::checked_new(num, den).expect("mẫu số không được bằng 0 hoặc tràn số")
    }

    /// Tạo phân số có kiểm tra tràn số. Trả về `None` nếu `den == 0` hoặc
    /// phép chuẩn hoá dấu vượt quá giới hạn `i128`.
    pub fn checked_new(num: i128, den: i128) -> Option<Self> {
        if den == 0 {
            return None;
        }
        if num == 0 {
            return Some(Self::ZERO);
        }
        let (num, den) = if den < 0 {
            (num.checked_neg()?, den.checked_neg()?)
        } else {
            (num, den)
        };
        let divisor = gcd(num.unsigned_abs(), den.unsigned_abs());
        let divisor = i128::try_from(divisor).ok()?;
        Some(Self {
            num: num / divisor,
            den: den / divisor,
        })
    }

    pub fn from_integer(value: i128) -> Self {
        Self { num: value, den: 1 }
    }

    pub fn zero() -> Self {
        Self::ZERO
    }

    pub fn one() -> Self {
        Self::ONE
    }

    pub fn is_zero(self) -> bool {
        self.num == 0
    }

    pub fn is_negative(self) -> bool {
        self.num < 0
    }

    pub fn is_positive(self) -> bool {
        self.num > 0
    }

    pub fn numerator(self) -> i128 {
        self.num
    }

    pub fn denominator(self) -> i128 {
        self.den
    }

    pub fn abs(self) -> Self {
        Self {
            num: self.num.abs(),
            den: self.den,
        }
    }

    pub fn checked_neg(self) -> Option<Self> {
        Some(Self {
            num: self.num.checked_neg()?,
            den: self.den,
        })
    }

    pub fn checked_add(self, rhs: Self) -> Option<Self> {
        if self.num == 0 {
            return Some(rhs);
        }
        if rhs.num == 0 {
            return Some(self);
        }
        let common = i128::try_from(gcd(self.den.unsigned_abs(), rhs.den.unsigned_abs())).ok()?;
        let self_den = self.den / common;
        let rhs_den = rhs.den / common;
        let left = self.num.checked_mul(rhs_den)?;
        let right = rhs.num.checked_mul(self_den)?;
        let numerator = left.checked_add(right)?;
        let denominator = self_den.checked_mul(rhs.den)?;
        Self::checked_new(numerator, denominator)
    }

    pub fn checked_sub(self, rhs: Self) -> Option<Self> {
        self.checked_add(rhs.checked_neg()?)
    }

    pub fn checked_mul(self, rhs: Self) -> Option<Self> {
        if self.num == 0 || rhs.num == 0 {
            return Some(Self::ZERO);
        }
        let common_left =
            i128::try_from(gcd(self.num.unsigned_abs(), rhs.den.unsigned_abs())).ok()?;
        let common_right =
            i128::try_from(gcd(rhs.num.unsigned_abs(), self.den.unsigned_abs())).ok()?;
        let numerator = (self.num / common_left).checked_mul(rhs.num / common_right)?;
        let denominator = (self.den / common_right).checked_mul(rhs.den / common_left)?;
        Self::checked_new(numerator, denominator)
    }

    pub fn checked_div(self, rhs: Self) -> Option<Self> {
        if rhs.num == 0 {
            return None;
        }
        if self.num == 0 {
            return Some(Self::ZERO);
        }
        let common_left =
            i128::try_from(gcd(self.num.unsigned_abs(), rhs.num.unsigned_abs())).ok()?;
        let common_right =
            i128::try_from(gcd(rhs.den.unsigned_abs(), self.den.unsigned_abs())).ok()?;
        let numerator = (self.num / common_left).checked_mul(rhs.den / common_right)?;
        let denominator = (self.den / common_right).checked_mul(rhs.num / common_left)?;
        Self::checked_new(numerator, denominator)
    }
}

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let remainder = a % b;
        a = b;
        b = remainder;
    }
    a
}

/// Bội chung nhỏ nhất của hai số nguyên dương.
pub fn lcm(a: i128, b: i128) -> i128 {
    debug_assert!(a > 0 && b > 0);
    let divisor = gcd(a as u128, b as u128) as i128;
    (a / divisor) * b
}

impl Add for Rational {
    type Output = Self;

    fn add(self, rhs: Self) -> Self::Output {
        self.checked_add(rhs).expect("tràn số khi cộng số hữu tỉ")
    }
}

impl Sub for Rational {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self::Output {
        self.checked_sub(rhs).expect("tràn số khi trừ số hữu tỉ")
    }
}

impl Mul for Rational {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self::Output {
        self.checked_mul(rhs).expect("tràn số khi nhân số hữu tỉ")
    }
}

impl Div for Rational {
    type Output = Self;

    fn div(self, rhs: Self) -> Self::Output {
        assert!(!rhs.is_zero(), "không thể chia cho 0");
        self.checked_div(rhs).expect("tràn số khi chia số hữu tỉ")
    }
}

impl Neg for Rational {
    type Output = Self;

    fn neg(self) -> Self::Output {
        self.checked_neg().expect("tràn số khi đổi dấu số hữu tỉ")
    }
}

impl From<i128> for Rational {
    fn from(value: i128) -> Self {
        Self::from_integer(value)
    }
}

impl From<i32> for Rational {
    fn from(value: i32) -> Self {
        Self::from_integer(value as i128)
    }
}

impl fmt::Display for Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.den == 1 {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rut_gon_va_dau_mau() {
        assert_eq!(Rational::new(6, -8), Rational::new(-3, 4));
        assert_eq!(Rational::new(0, -5), Rational::ZERO);
        assert_eq!(Rational::new(-4, -2), Rational::from_integer(2));
    }

    #[test]
    fn phep_tinh_co_ban() {
        let half = Rational::new(1, 2);
        let third = Rational::new(1, 3);
        assert_eq!(half + third, Rational::new(5, 6));
        assert_eq!(half - third, Rational::new(1, 6));
        assert_eq!(half * third, Rational::new(1, 6));
        assert_eq!(half / third, Rational::new(3, 2));
        assert_eq!(-half, Rational::new(-1, 2));
    }
}
