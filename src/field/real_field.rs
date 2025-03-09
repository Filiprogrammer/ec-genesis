use super::{Field, FieldValue, SqrtResult};
use crate::random;

#[derive(Clone, Copy)]
pub struct RealField(());

#[derive(Clone, PartialEq)]
pub struct RealFieldValue {
    value: f64,
}

impl From<u64> for RealFieldValue {
    fn from(number: u64) -> Self {
        Self {
            value: number as f64,
        }
    }
}

impl From<f64> for RealFieldValue {
    fn from(value: f64) -> Self {
        Self { value }
    }
}

impl RealField {
    pub fn new() -> Self {
        Self(())
    }
}

impl Default for RealField {
    fn default() -> Self {
        Self::new()
    }
}

impl Field for RealField {
    type Value = RealFieldValue;

    fn identity_element(&self) -> Self::Value {
        RealFieldValue { value: 0.0 }
    }

    fn characteristic(&self) -> u64 {
        0
    }

    fn add(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: lhs.value + rhs.value,
        }
    }

    fn sub(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: lhs.value - rhs.value,
        }
    }

    fn mul(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: lhs.value * rhs.value,
        }
    }

    fn mul_factor(&self, factor: u32, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: factor as f64 * n.value,
        }
    }

    fn multiplicative_inverse(&self, n: &Self::Value) -> Option<Self::Value> {
        if n.value == 0.0 {
            None
        } else {
            Some(Self::Value {
                value: 1.0 / n.value,
            })
        }
    }

    fn div(&self, lhs: &Self::Value, rhs: &Self::Value) -> Option<Self::Value> {
        if rhs.is_identity_element() {
            None
        } else {
            Some(Self::Value {
                value: lhs.value / rhs.value,
            })
        }
    }

    fn sqrt(&self, n: &Self::Value) -> SqrtResult<Self> {
        if n.value == 0.0 {
            return SqrtResult::One(Self::Value { value: 0.0 });
        }

        let positive_root = n.value.sqrt();

        if positive_root.is_nan() {
            SqrtResult::None
        } else {
            SqrtResult::Two(
                Self::Value {
                    value: positive_root,
                },
                Self::Value {
                    value: -positive_root,
                },
            )
        }
    }

    fn cbrt(&self, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: n.value.cbrt(),
        }
    }
}

impl FieldValue<RealField> for RealFieldValue {
    fn random() -> Self {
        Self {
            value: random::random() as f64,
        }
    }

    fn is_identity_element(&self) -> bool {
        self.value == 0.0
    }
}
