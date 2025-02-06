use crate::field::{Field, FieldValue};

pub struct IntegerFieldValue {
    value: i64,
    field: IntegerField,
}

pub struct IntegerField {
    p: u64,
}

impl FieldValue for IntegerFieldValue {
    fn add(&self, other: &Self) -> Self {
        Self {
            value: (self.value + other.value).rem_euclid(self.field.p.try_into().unwrap()),
            field: IntegerField { p: self.field.p },
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            value: (self.value * other.value).rem_euclid(self.field.p.try_into().unwrap()),
            field: IntegerField { p: self.field.p },
        }
    }

    fn mul_factor(&self, factor: i64) -> Self {
        Self {
            value: (factor * self.value).rem_euclid(self.field.p.try_into().unwrap()),
            field: IntegerField { p: self.field.p },
        }
    }

    fn sqrt(&self) -> Option<(Self, Self)> {
        if (((self.field.p + 1) / 2) % 2) != 0 {
            todo!()
        }

        let positive_root = self.value.pow((self.field.p as u32 + 1) / 4).rem_euclid(self.field.p.try_into().unwrap());

        Some((Self {
            value: positive_root,
            field: IntegerField { p: self.field.p },
        }, Self {
            value: -positive_root,
            field: IntegerField { p: self.field.p },
        }))
    }

    fn is_identity_element(&self) -> bool {
        self.value == 0
    }
}

impl Field<IntegerFieldValue> for IntegerField {
    fn identity_element(&self) -> IntegerFieldValue {
        IntegerFieldValue {
            value: 0,
            field: IntegerField { p: self.p },
        }
    }
}
