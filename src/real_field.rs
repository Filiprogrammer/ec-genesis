use crate::field::{Field, FieldValue};

#[derive(PartialEq)]
pub struct RealFieldValue {
    value: f64,
}

pub struct RealField;

impl RealFieldValue {
    pub fn new(value: f64) -> Self {
        Self { value }
    }
}

impl FieldValue for RealFieldValue {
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

    fn mul_factor(&self, factor: u64) -> Self {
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
        if rhs.is_identity_element() {
            None
        } else {
            Some(Self {
                value: self.value / rhs.value,
            })
        }
    }

    fn sqrt(&self) -> Option<(Self, Self)> {
        let positive_root = self.value.sqrt();

        if positive_root.is_nan() {
            None
        } else {
            Some((
                Self {
                    value: positive_root,
                },
                Self {
                    value: -positive_root,
                },
            ))
        }
    }

    fn is_identity_element(&self) -> bool {
        self.value == 0.0
    }

    fn equals(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

impl Clone for RealFieldValue {
    fn clone(&self) -> Self {
        Self { value: self.value }
    }
}

impl Field<RealFieldValue> for RealField {
    fn identity_element(&self) -> RealFieldValue {
        RealFieldValue { value: 0.0 }
    }
}
