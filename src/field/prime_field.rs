use super::{Field, FieldValue, SqrtResult};
use std::fmt::Display;
use std::ops::{Add, BitAnd, Div, Mul, Rem, ShrAssign, Sub};

// Workaround until feature(trait_alias) gets stabilized
macro_rules! define_trait_with_impl {
    ($name:ident, $($bounds:tt)+) => {
        trait $name: $($bounds)+ {}
        impl<T: $($bounds)+> $name for T {}
    };
}

define_trait_with_impl!(
    Integer,
    Add<Output = Self>
        + BitAnd<Output = Self>
        + Div<Output = Self>
        + From<u8>
        + Mul<Output = Self>
        + PartialOrd
        + Rem<Output = Self>
        + ShrAssign<u8>
        + Sub<Output = Self>
);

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

macro_rules! auto_integer_size_call {
    ($func:ident, $max:expr, $($arg:expr),+) => {
        if $max < u32::MAX.into() {
            $func($($arg as u32),+, $max as u32).into()
        } else {
            $func($($arg as u64),+, $max as u64).into()
        }
    };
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
            value: auto_integer_size_call!(modular_add, P, lhs.value, rhs.value),
        }
    }

    fn sub(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: auto_integer_size_call!(modular_subtract, P, lhs.value, rhs.value),
        }
    }

    fn mul(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: auto_integer_size_call!(modular_multiply, P, lhs.value, rhs.value),
        }
    }

    fn mul_factor(&self, factor: u32, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: auto_integer_size_call!(modular_multiply, P, factor as u64 % P, n.value),
        }
    }

    fn multiplicative_inverse(&self, n: &Self::Value) -> Option<Self::Value> {
        if n.value == 0 {
            return None;
        }

        #[inline(always)]
        fn extended_euclidian_algorithm<T: Integer + Copy + Display>(value: T, modulus: T) -> T {
            let mut a = modulus;
            let mut b = value;
            let mut quotient = a / b;
            let mut remainder = a - quotient * b;
            let mut s2 = T::from(1);
            let mut s3 = modulus - quotient;

            while remainder != T::from(0) {
                a = b;
                b = remainder;
                quotient = a / b;
                remainder = a - quotient * b;
                let s1 = s2;
                s2 = s3;
                s3 = modular_subtract(s1, modular_multiply(quotient, s2, modulus), modulus);
            }

            if b != T::from(1) {
                panic!("gcd({}, {}) must be 1 since p has to be prime. But the gcd is not 1, thus p is not prime", value, modulus);
            }

            s2
        }

        Some(Self::Value {
            value: auto_integer_size_call!(extended_euclidian_algorithm, P, n.value),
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

    fn sqrt(&self, n: &Self::Value) -> SqrtResult<Self> {
        if (((P + 1) / 2) % 2) != 0 {
            todo!();
        }

        match legendre(n.value, P) {
            1 => {
                let positive_root = modular_exponentiate(n.value, (P + 1) / 4, P);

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
fn modular_add<T: Integer + Copy>(a: T, b: T, modulus: T) -> T {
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
fn modular_subtract<T: Integer + Copy>(a: T, b: T, modulus: T) -> T {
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
fn modular_multiply<T: Integer + Copy>(a: T, b: T, modulus: T) -> T {
    let mut result = T::from(0);
    let mut a = a;
    let mut b = b; // <----- WHHHAAAAAAATTT?!

    while b > T::from(0) {
        if (b & T::from(1)) == T::from(1) {
            result = modular_add(result, a, modulus);
        }

        a = modular_add(a, a, modulus);
        b >>= 1;
    }

    result
}

fn modular_exponentiate(base: u64, exponent: u64, modulus: u64) -> u64 {
    let mut result = 1;
    let exponent_msb = std::mem::size_of_val(&exponent) as u32 * 8 - exponent.leading_zeros();

    for i in (0..exponent_msb).rev() {
        // Square
        result = modular_multiply(result, result, modulus);

        if (exponent & (1 << i)) != 0 {
            // Multiply
            result = modular_multiply(result, base, modulus);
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
        if modular_exponentiate(a, n - 1, n) != 1 {
            return false;
        }
    }

    true
}

/// This function expects modulus to be at least 3.
fn legendre(a: u64, modulus: u64) -> i8 {
    match modular_exponentiate(a, (modulus - 1) / 2, modulus) {
        1 => 1,
        0 => 0,
        _ => -1,
    }
}
