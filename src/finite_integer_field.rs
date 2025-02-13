use crate::field::{Field, FieldValue};

#[derive(PartialEq, Eq)]
pub struct IntegerField<const P: u64>;

#[derive(PartialEq, Eq)]
pub struct IntegerFieldValue<const P: u64> {
    value: u64,
}

#[derive(Debug)]
pub struct NonPrimeModulusError;

impl std::fmt::Display for NonPrimeModulusError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameter p: not a prime number")
    }
}

impl<const P: u64> IntegerField<P> {
    pub fn new() -> Result<Self, NonPrimeModulusError> {
        if !fermat_primality_test(P) {
            return Err(NonPrimeModulusError);
        }

        Ok(Self)
    }
}

impl<const P: u64> Field for IntegerField<P> {
    type Value = IntegerFieldValue<P>;

    fn identity_element(&self) -> Self::Value {
        Self::Value { value: 0 }
    }

    fn add(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: (lhs.value + rhs.value).rem_euclid(P),
        }
    }

    fn sub(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: (lhs.value + P - rhs.value).rem_euclid(P),
        }
    }

    fn mul(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: (lhs.value * rhs.value).rem_euclid(P),
        }
    }

    fn mul_factor(&self, factor: u64, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: (factor * n.value).rem_euclid(P),
        }
    }

    fn multiplicative_inverse(&self, n: &Self::Value) -> Option<Self::Value> {
        if n.value == 0 {
            return None;
        }

        let mut a = P;
        let mut b = n.value;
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
            panic!("gcd({}, {}) must be 1 since p has to be prime. But the gcd is not 1, thus p is not prime", n.value, P);
        }

        Some(Self::Value {
            value: s2.rem_euclid(P as i64) as u64,
        })
    }

    fn div(&self, lhs: &Self::Value, rhs: &Self::Value) -> Option<Self::Value> {
        if rhs.is_identity_element() {
            return None;
        }

        Some(
            self.mul(
                &lhs,
                &self
                    .multiplicative_inverse(&rhs)
                    .expect("rhs must not be zero"),
            ),
        )
    }

    fn sqrt(&self, n: &Self::Value) -> Option<(Self::Value, Self::Value)> {
        if (((P + 1) / 2) % 2) != 0 {
            todo!();
        }

        let positive_root = n.value.pow((P as u32 + 1) / 4).rem_euclid(P);

        Some((
            Self::Value {
                value: positive_root,
            },
            Self::Value {
                value: P - positive_root,
            },
        ))
    }
}

impl<const P: u64> IntegerFieldValue<P> {
    pub fn new(value: u64) -> Self {
        Self {
            value: value.rem_euclid(P),
        }
    }
}

impl<const P: u64> FieldValue<IntegerField<P>> for IntegerFieldValue<P> {
    fn is_identity_element(&self) -> bool {
        self.value == 0
    }

    fn equals(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

impl<const P: u64> Clone for IntegerFieldValue<P> {
    fn clone(&self) -> Self {
        Self { value: self.value }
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

    true
}
