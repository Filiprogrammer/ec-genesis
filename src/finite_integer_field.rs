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

    fn sub(&self, rhs: &Self) -> Self {
        Self {
            value: (self.value - rhs.value).rem_euclid(self.field.p.try_into().unwrap()),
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

    fn div(&self, rhs: &Self) -> Option<Self> {
        if rhs.is_identity_element() {
            None
        } else {
            Some(Self {
                value: self.value / rhs.value,
                field: IntegerField { p: self.field.p },
            })
        }
    }

    fn sqrt(&self) -> Option<(Self, Self)> {
        if (((self.field.p + 1) / 2) % 2) != 0 {
            todo!();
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

    fn equals(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

#[derive(Debug)]
pub struct NonPrimeModulusError;

impl std::fmt::Display for NonPrimeModulusError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameter p: not a prime number")
    }
}

fn fermat_primality_test(n: u64) -> bool {
    if n < 2 {
        return false;
    }

    if n == 2 {
        return true;
    }

    for a in 2..std::cmp::min(10, n) {
        if (a.pow((n - 1).try_into().unwrap()) % n) != 1 {
            return false;
        }
    }

    return true;
}

impl IntegerField {
    pub fn new(p: u64) -> Result<Self, NonPrimeModulusError> {
        if !fermat_primality_test(p) {
            return Err(NonPrimeModulusError);
        }

        Ok(Self { p })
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
