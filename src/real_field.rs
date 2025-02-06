use crate::field::{Field, FieldValue};

pub struct RealFieldValue {
    value: f64,
}

pub struct RealField;

impl FieldValue for RealFieldValue {
    fn add(&self, other: &Self) -> Self {
        Self { value: self.value + other.value }
    }

    fn mul(&self, other: &Self) -> Self {
        Self { value: self.value * other.value }
    }

    fn mul_factor(&self, factor: i64) -> Self {
        Self { value: factor as f64 * self.value }
    }

    fn sqrt(&self) -> Option<(Self, Self)> {
        let positive_root = self.value.sqrt();

        if positive_root.is_nan() {
            None
        } else {
            Some((Self { value: positive_root }, Self { value: -positive_root }))
        }
    }

    fn is_identity_element(&self) -> bool {
        self.value == 0.0
    }
}

impl Field<RealFieldValue> for RealField {
    fn identity_element(&self) -> RealFieldValue {
        RealFieldValue { value: 0.0 }
    }
}
