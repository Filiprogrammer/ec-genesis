use super::{Field, FieldValue, SqrtResult};
use std::fmt::Display;

#[derive(Clone, Copy)]
pub struct PrimeField<const P: u64>(());

#[derive(Clone, PartialEq, Eq)]
pub struct PrimeFieldValue<const P: u64> {
    value: u64,
}

impl<const P: u64> From<u64> for PrimeFieldValue<P> {
    fn from(number: u64) -> Self {
        Self { value: number % P }
    }
}

#[derive(Debug)]
pub struct NonPrimeModulusError;

impl Display for NonPrimeModulusError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameter p: not a prime number")
    }
}

impl<const P: u64> PrimeField<P> {
    pub fn new() -> Result<Self, NonPrimeModulusError> {
        if !fermat_primality_test(P) {
            return Err(NonPrimeModulusError);
        }

        Ok(Self(()))
    }
}

impl<const P: u64> Field for PrimeField<P> {
    type Value = PrimeFieldValue<P>;

    fn identity_element(&self) -> Self::Value {
        Self::Value { value: 0 }
    }

    fn characteristic(&self) -> u64 {
        P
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

    fn mul_factor(&self, factor: u32, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: modular_multiplication(factor as u64 % P, n.value, P),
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
        let mut s1 = 0;
        let mut s2 = 1;
        let mut s3 = modular_subtraction(s1, quotient * s2, P);

        while remainder != 0 {
            a = b;
            b = remainder;
            quotient = a / b;
            remainder = a - quotient * b;
            s1 = s2;
            s2 = s3;
            s3 = modular_subtraction(s1, modular_multiplication(quotient, s2, P), P);
        }

        if b != 1 {
            panic!("gcd({}, {}) must be 1 since p has to be prime. But the gcd is not 1, thus p is not prime", n.value, P);
        }

        Some(Self::Value { value: s2 })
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

    fn sqrt(&self, n: &Self::Value) -> SqrtResult<Self> {
        if (((P + 1) / 2) % 2) != 0 {
            todo!();
        }

        match legendre(n.value, P) {
            1 => {
                let positive_root = modular_exponentiation(n.value, (P + 1) / 4, P);

                SqrtResult::Two(
                    Self::Value {
                        value: positive_root,
                    },
                    Self::Value {
                        value: P - positive_root,
                    },
                )
            }
            0 => SqrtResult::One(Self::Value { value: 0 }),
            _ => SqrtResult::None,
        }
    }
}

impl<const P: u64> FieldValue<PrimeField<P>> for PrimeFieldValue<P> {
    fn is_identity_element(&self) -> bool {
        self.value == 0
    }
}

/// Calculate a + b under modulus without an overflow
/// This function assumes that a and b are within the bounds of modulus
#[inline]
fn modular_addition(a: u64, b: u64, modulus: u64) -> u64 {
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
/// This function assumes that a and b are within the bounds of modulus
#[inline]
fn modular_subtraction(a: u64, b: u64, modulus: u64) -> u64 {
    if a >= b {
        // This will not underflow since b is not larger than a
        a - b
    } else {
        // Overflow-safe alternative to a + modulus - b
        modulus - (b - a)
    }
}

/// This function assumes that a and b are within the bounds of modulus
#[inline]
fn modular_multiplication(a: u64, b: u64, modulus: u64) -> u64 {
    let mut result = 0;
    let mut a = a;
    let mut b = b; // <----- WHHHAAAAAAATTT?!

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

/// This function expects modulus to be at least 3.
fn legendre(a: u64, modulus: u64) -> i8 {
    match modular_exponentiation(a, (modulus - 1) / 2, modulus) {
        1 => 1,
        0 => 0,
        _ => -1,
    }
}
