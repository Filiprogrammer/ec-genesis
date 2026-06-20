use super::{Field, FieldValue, SqrtResult};
use crate::bigint::U256;
use crate::impl_ops_forward;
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

const impl Add<&RealFieldValue> for &RealFieldValue {
    type Output = RealFieldValue;
    fn add(self, other: &RealFieldValue) -> Self::Output {
        RealFieldValue {
            value: self.value + other.value,
        }
    }
}

const impl AddAssign<&Self> for RealFieldValue {
    fn add_assign(&mut self, other: &Self) {
        self.value += other.value;
    }
}

const impl Sub<&RealFieldValue> for &RealFieldValue {
    type Output = RealFieldValue;
    fn sub(self, other: &RealFieldValue) -> Self::Output {
        RealFieldValue {
            value: self.value - other.value,
        }
    }
}

const impl SubAssign<&Self> for RealFieldValue {
    fn sub_assign(&mut self, other: &Self) {
        self.value -= other.value;
    }
}

const impl Neg for RealFieldValue {
    type Output = Self;
    fn neg(self) -> Self {
        Self::ADDITIVE_IDENTITY - self
    }
}

const impl Neg for &RealFieldValue {
    type Output = RealFieldValue;
    fn neg(self) -> Self::Output {
        RealFieldValue::ADDITIVE_IDENTITY - self
    }
}

const impl Mul<&RealFieldValue> for &RealFieldValue {
    type Output = RealFieldValue;
    fn mul(self, other: &RealFieldValue) -> Self::Output {
        RealFieldValue {
            value: self.value * other.value,
        }
    }
}

const impl MulAssign<&Self> for RealFieldValue {
    fn mul_assign(&mut self, other: &Self) {
        self.value *= other.value;
    }
}

const impl Mul<&u32> for &RealFieldValue {
    type Output = RealFieldValue;
    fn mul(self, factor: &u32) -> Self::Output {
        RealFieldValue {
            value: *factor as f64 * self.value,
        }
    }
}

impl Div<&RealFieldValue> for &RealFieldValue {
    type Output = Option<RealFieldValue>;
    fn div(self, divisor: &RealFieldValue) -> Self::Output {
        if divisor.is_additive_identity() {
            None
        } else {
            Some(RealFieldValue {
                value: self.value / divisor.value,
            })
        }
    }
}

impl_ops_forward!(commutative const RealFieldValue, _, _, Add, add, AddAssign, add_assign);
impl_ops_forward!(const RealFieldValue, _, _, Sub, sub, SubAssign, sub_assign);
impl_ops_forward!(commutative const RealFieldValue, _, _, Mul, mul, MulAssign, mul_assign);
impl_ops_forward!(const RealFieldValue, u32, _, Mul, mul);
impl_ops_forward!(RealFieldValue, RealFieldValue, Option<RealFieldValue>, Div, div);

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
