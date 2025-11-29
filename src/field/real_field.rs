use super::{DepressedCubicRoots, Field, FieldValue, SqrtResult};
use crate::bigint::u256::U256;
use crate::impl_operator;
use crate::random;
use std::cmp::Ordering;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

#[derive(Clone, Copy)]
pub struct RealField(());

#[derive(Clone, PartialEq)]
pub struct RealFieldValue {
    value: f64,
}

impl RealField {
    pub const fn new() -> Self {
        Self(())
    }

    pub fn value(&self, number: f64) -> RealFieldValue {
        RealFieldValue { value: number }
    }
}

impl Default for RealField {
    fn default() -> Self {
        Self::new()
    }
}

impl Field for RealField {
    type Value = RealFieldValue;

    fn value(&self, number: impl Into<U256>) -> Self::Value {
        Self::Value {
            // TODO: This is not ideal
            value: u128::try_from(number.into()).unwrap() as f64,
        }
    }

    fn random_value(&self) -> Self::Value {
        Self::Value {
            value: random::random_u64() as f64,
        }
    }

    fn characteristic() -> U256 {
        U256::MIN
    }

    // Find all values of x so that the following equation applies: 0 = x^3 + a*x + b
    fn solve_depressed_cubic(&self, a: &Self::Value, b: &Self::Value) -> DepressedCubicRoots<Self> {
        let a = a.value;
        let b = b.value;

        // Use Cardano's formula to solve the equation:
        // delta = (a/3)^3 + (b/2)^2
        let delta = (a / 3.0) * (a / 3.0) * (a / 3.0) + (b / 2.0) * (b / 2.0);

        if delta > 0.0 {
            // x = cbrt(-b/2 + sqrt(delta)) + cbrt(-b/2 - sqrt(delta))
            let delta_sqrt = delta.sqrt();
            let x = (-b / 2.0 + delta_sqrt).cbrt() + (-b / 2.0 - delta_sqrt).cbrt();
            DepressedCubicRoots::One(Self::Value { value: x })
        } else if delta == 0.0 {
            let temp = (b / 2.0).cbrt();

            if a == 0.0 && b == 0.0 {
                // x = -2 * cbrt(b/2)
                DepressedCubicRoots::One(Self::Value { value: -2.0 * temp })
            } else {
                // x1 = -2 * cbrt(b/2)
                // x2 = cbrt(b/2)
                DepressedCubicRoots::Two(
                    Self::Value { value: -2.0 * temp },
                    Self::Value { value: temp },
                )
            }
        } else {
            // if delta < 0
            // Casus irreducibilis
            // x1 = 2 * sqrt(-a/3) * cos(1/3 * acos((3b)/(2a) * sqrt(-3/a)))
            // x2 = 2 * sqrt(-a/3) * cos(1/3 * acos((3b)/(2a) * sqrt(-3/a)) + (2/3)*pi)
            // x3 = 2 * sqrt(-a/3) * cos(1/3 * acos((3b)/(2a) * sqrt(-3/a)) - (2/3)*pi)
            let temp1 = 2.0 * (-a / 3.0).sqrt();
            let temp2 = (((3.0 * b) / (2.0 * a)) * (-3.0 / a).sqrt()).acos();
            DepressedCubicRoots::Three(
                Self::Value {
                    value: temp1 * ((1.0 / 3.0) * temp2).cos(),
                },
                Self::Value {
                    value: temp1 * ((1.0 / 3.0) * temp2 + 2.0 * std::f64::consts::FRAC_PI_3).cos(),
                },
                Self::Value {
                    value: temp1 * ((1.0 / 3.0) * temp2 - 2.0 * std::f64::consts::FRAC_PI_3).cos(),
                },
            )
        }
    }
}

impl FieldValue<RealField> for RealFieldValue {
    const ADDITIVE_IDENTITY: Self = Self { value: 0.0 };
    const MULTIPLICATIVE_IDENTITY: Self = Self { value: 1.0 };

    fn is_additive_identity(&self) -> bool {
        self.value == 0.0
    }

    fn is_multiplicative_identity(&self) -> bool {
        self.value == 1.0
    }

    fn add(&self, other: &Self) -> Self {
        Self {
            value: self.value + other.value,
        }
    }

    fn sub(&self, rhs: &Self) -> Self {
        Self {
            value: self.value - rhs.value,
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            value: self.value * other.value,
        }
    }

    fn mul_factor(&self, factor: u32) -> Self {
        Self {
            value: factor as f64 * self.value,
        }
    }

    fn multiplicative_inverse(&self) -> Option<Self> {
        if self.value == 0.0 {
            None
        } else {
            Some(Self {
                value: 1.0 / self.value,
            })
        }
    }

    fn div(&self, rhs: &Self) -> Option<Self> {
        if rhs.is_additive_identity() {
            None
        } else {
            Some(Self {
                value: self.value / rhs.value,
            })
        }
    }

    fn sqrt(&self) -> SqrtResult<RealField> {
        if self.value == 0.0 {
            return SqrtResult::One(Self { value: 0.0 });
        }

        let positive_root = self.value.sqrt();

        if positive_root.is_nan() {
            SqrtResult::None
        } else {
            SqrtResult::Two(
                Self {
                    value: positive_root,
                },
                Self {
                    value: -positive_root,
                },
            )
        }
    }

    fn is_square(&self) -> bool {
        self.value >= 0.0
    }

    fn cbrt(&self) -> Self {
        Self {
            value: self.value.cbrt(),
        }
    }
}

impl_operator!(Add, add, FieldValue::add, RealFieldValue, RealFieldValue);
impl_operator!(Sub, sub, FieldValue::sub, RealFieldValue, RealFieldValue);
impl_operator!(Mul, mul, FieldValue::mul, RealFieldValue, RealFieldValue);
impl_operator!(Div, div, FieldValue::div, RealFieldValue, Option<RealFieldValue>);

impl AddAssign for RealFieldValue {
    fn add_assign(&mut self, other: Self) {
        self.value += other.value;
    }
}

impl AddAssign<&Self> for RealFieldValue {
    fn add_assign(&mut self, other: &Self) {
        self.value += other.value;
    }
}

impl SubAssign for RealFieldValue {
    fn sub_assign(&mut self, other: Self) {
        self.value -= other.value;
    }
}

impl SubAssign<&Self> for RealFieldValue {
    fn sub_assign(&mut self, other: &Self) {
        self.value -= other.value;
    }
}

impl Neg for RealFieldValue {
    type Output = Self;
    fn neg(self) -> Self {
        Self::ADDITIVE_IDENTITY - self
    }
}

impl RealFieldValue {
    pub fn sin(&self) -> Self {
        Self {
            value: self.value.sin(),
        }
    }

    pub fn asin(&self) -> Self {
        Self {
            value: self.value.asin(),
        }
    }

    pub fn cos(&self) -> Self {
        Self {
            value: self.value.cos(),
        }
    }

    pub fn acos(&self) -> Self {
        Self {
            value: self.value.acos(),
        }
    }
}

impl PartialOrd for RealFieldValue {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.value.partial_cmp(&other.value)
    }
}
