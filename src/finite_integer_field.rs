use crate::field::{Field, FieldValue};
use std::rc::Rc;

#[derive(PartialEq)]
pub struct IntegerFieldValue {
    value: u64,
    field: Rc<IntegerField>,
}

#[derive(PartialEq)]
pub struct IntegerField {
    p: u64,
}

impl IntegerFieldValue {
    pub fn new(value: u64, field: Rc<IntegerField>) -> Self {
        Self {
            value: value.rem_euclid(field.p),
            field,
        }
    }
}

impl FieldValue for IntegerFieldValue {
    fn add(&self, other: &Self) -> Self {
        Self {
            value: (self.value + other.value).rem_euclid(self.field.p),
            field: Rc::new(IntegerField { p: self.field.p }),
        }
    }

    fn sub(&self, rhs: &Self) -> Self {
        Self {
            value: (self.value + self.field.p - rhs.value).rem_euclid(self.field.p),
            field: Rc::new(IntegerField { p: self.field.p }),
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            value: (self.value * other.value).rem_euclid(self.field.p),
            field: Rc::new(IntegerField { p: self.field.p }),
        }
    }

    fn mul_factor(&self, factor: u64) -> Self {
        Self {
            value: (factor * self.value).rem_euclid(self.field.p),
            field: Rc::new(IntegerField { p: self.field.p }),
        }
    }

    fn multiplicative_inverse(&self) -> Option<Self> {
        if self.value == 0 {
            return None;
        }

        let mut a = self.field.p;
        let mut b = self.value;
        let mut quotient = a / b;
        let mut remainder = a - quotient * b;
        let mut s1: i64 = 0;
        let mut s2: i64 = 1;
        let mut s3 = s1 - quotient as i64 * s2;
        let mut t1: i64 = 1;
        let mut t2: i64 = 0;
        let mut t3 = t1 - quotient as i64 * t2;

        while remainder != 0 {
            a = b;
            b = remainder;
            quotient = a / b;
            remainder = a - quotient * b;
            s1 = s2;
            s2 = s3;
            s3 = s1 - quotient as i64 * s2;
            t1 = t2;
            t2 = t3;
            t3 = t1 - quotient as i64 * t2;
        }

        if b != 1 {
            panic!("gcd({}, {}) must be 1 since p has to be prime. But the gcd is not 1, thus p is not prime", self.value, self.field.p);
        }

        Some(Self::new(
            s2.rem_euclid(self.field.p.try_into().unwrap())
                .try_into()
                .unwrap(),
            Rc::clone(&self.field),
        ))
    }

    fn div(&self, rhs: &Self) -> Option<Self> {
        if rhs.is_identity_element() {
            None
        } else {
            Some(
                self.mul(
                    &rhs.multiplicative_inverse()
                        .expect("value must not be zero"),
                ),
            )
        }
    }

    fn sqrt(&self) -> Option<(Self, Self)> {
        if (((self.field.p + 1) / 2) % 2) != 0 {
            todo!();
        }

        let positive_root = self
            .value
            .pow((self.field.p as u32 + 1) / 4)
            .rem_euclid(self.field.p);

        Some((
            Self {
                value: positive_root,
                field: Rc::new(IntegerField { p: self.field.p }),
            },
            Self {
                value: self.field.p - positive_root,
                field: Rc::new(IntegerField { p: self.field.p }),
            },
        ))
    }

    fn is_identity_element(&self) -> bool {
        self.value == 0
    }

    fn equals(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

impl Clone for IntegerFieldValue {
    fn clone(&self) -> Self {
        Self {
            value: self.value,
            field: Rc::clone(&self.field),
        }
    }
}

#[derive(Debug)]
pub struct NonPrimeModulusError;

impl std::fmt::Display for NonPrimeModulusError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameter p: not a prime number")
    }
}

fn modular_exponentiation(base: u64, exponent: u64, modulus: u64) -> u64 {
    let mut result: u64 = 1;
    let mut base: u128 = base.rem_euclid(modulus).into();
    let exponent_msb = std::mem::size_of_val(&exponent) as u32 * 8 - exponent.leading_zeros();

    for i in 1..exponent_msb {
        // Square
        base = (base * base).rem_euclid(modulus.into());

        if (exponent & (1 << i)) != 0 {
            // and Multiply
            result = (result as u128 * base).rem_euclid(modulus.into()) as u64;
        }
    }

    result
}

fn fermat_primality_test(n: u64) -> bool {
    if n < 2 {
        return false;
    }

    if n == 2 {
        return true;
    }

    for a in 2..std::cmp::min(10, n) {
        //if (a.pow((n - 1).try_into().unwrap()) % n) != 1 {
        if modular_exponentiation(a, n - 1, n) != 1 {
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
            field: Rc::new(IntegerField { p: self.p }),
        }
    }
}
