use super::{Field, FieldValue, SqrtResult};
use crate::bigint::U256;
use crate::impl_operator;
use crate::random;
use std::cmp::Ordering;
use std::fmt::Display;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RealField(());

#[derive(Clone, Debug, PartialEq)]
pub struct RealFieldValue {
    value: f64,
}

impl Display for RealFieldValue {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{}", self.value)
    }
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

fn add(lhs: &RealFieldValue, rhs: &RealFieldValue) -> RealFieldValue {
    RealFieldValue {
        value: lhs.value + rhs.value,
    }
}

fn sub(lhs: &RealFieldValue, rhs: &RealFieldValue) -> RealFieldValue {
    RealFieldValue {
        value: lhs.value - rhs.value,
    }
}

fn mul(lhs: &RealFieldValue, rhs: &RealFieldValue) -> RealFieldValue {
    RealFieldValue {
        value: lhs.value * rhs.value,
    }
}

fn div(lhs: &RealFieldValue, rhs: &RealFieldValue) -> Option<RealFieldValue> {
    if rhs.is_additive_identity() {
        None
    } else {
        Some(RealFieldValue {
            value: lhs.value / rhs.value,
        })
    }
}

impl_operator!(Add, add, add, RealFieldValue, RealFieldValue);
impl_operator!(Sub, sub, sub, RealFieldValue, RealFieldValue);
impl_operator!(Mul, mul, mul, RealFieldValue, RealFieldValue);
impl_operator!(Div, div, div, RealFieldValue, Option<RealFieldValue>);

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

impl Neg for &RealFieldValue {
    type Output = RealFieldValue;
    fn neg(self) -> Self::Output {
        RealFieldValue::ADDITIVE_IDENTITY - self
    }
}

impl MulAssign for RealFieldValue {
    fn mul_assign(&mut self, other: Self) {
        self.value *= other.value;
    }
}

impl MulAssign<&Self> for RealFieldValue {
    fn mul_assign(&mut self, other: &Self) {
        self.value *= other.value;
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
