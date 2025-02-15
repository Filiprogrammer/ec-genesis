use crate::field::{Field, FieldValue};

#[derive(Clone, Copy)]
pub struct IntegerField<const P: u64>(());

#[derive(Clone, Copy, PartialEq, Eq)]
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

        Ok(Self(()))
    }
}

impl<const P: u64> Field for IntegerField<P> {
    type Value = IntegerFieldValue<P>;

    fn identity_element(&self) -> Self::Value {
        Self::Value { value: 0 }
    }

    fn add(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: modular_addition(lhs.value, rhs.value, P),
        }
    }

    fn sub(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: modular_subtraction(lhs.value, rhs.value, P),
        }
    }

    fn mul(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: modular_multiplication(lhs.value, rhs.value, P),
        }
    }

    fn mul_factor(&self, factor: u64, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: modular_multiplication(factor, n.value, P),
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
                lhs,
                &self
                    .multiplicative_inverse(rhs)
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

/// Calculate a + b under modulus without an overflow
fn modular_addition(a: u64, b: u64, modulus: u64) -> u64 {
    let a = a % modulus;
    let b = b % modulus;

    // Overflow-safe alternative to if (a + b) >= modulus
    if a >= (modulus - b) {
        // a + b % modulus would overflow
        a - (modulus - b)
    } else {
        // The numbers are small enough that this does not overflow
        (a + b) % modulus
    }
}

/// Calculate a - b under modulus without an overflow or underflow
fn modular_subtraction(a: u64, b: u64, modulus: u64) -> u64 {
    let a = a % modulus;
    let b = b % modulus;

    if a >= b {
        // This will not underflow since b is not larger than a
        a - b
    } else {
        // Overflow-safe alternative to a + modulus - b
        modulus - (b - a)
    }
}

fn modular_multiplication(a: u64, b: u64, modulus: u64) -> u64 {
    let mut result = 0;
    let mut a = a % modulus;
    let mut b = b % modulus;

    while b > 0 {
        if (b & 1) == 1 {
            result = modular_addition(result, a, modulus);
        }

        a = modular_addition(a, a, modulus);
        b >>= 1;
    }

    result
}

fn modular_exponentiation(base: u64, exponent: u64, modulus: u64) -> u64 {
    let mut result = 1;
    let exponent_msb = std::mem::size_of_val(&exponent) as u32 * 8 - exponent.leading_zeros();

    for i in (0..exponent_msb).rev() {
        // Square
        result = modular_multiplication(result, result, modulus);

        if (exponent & (1 << i)) != 0 {
            // Multiply
            result = modular_multiplication(result, base, modulus);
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
