use super::{Field, FieldValue, SqrtResult};
use crate::bigint::U256;
use crate::impl_ops_forward;
use crate::modular_arithmetic::{
    legendre, modular_add, modular_cbrt, modular_multiplicative_inverse, modular_multiply,
    modular_sqrt, modular_subtract,
};
use crate::primes::fermat_primality_test;
use crate::random;
use std::fmt::{Display, LowerHex};
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

/// A prime field $\mathbb{F}_p$.
///
/// This type represents a finite field with p elements, where p is a prime number.
/// The field elements are integers modulo p.
///
/// # Type Parameters
///
/// * `P` - The prime modulus
#[derive(Clone, Copy, Debug, Hash, PartialEq, Eq)]
pub struct PrimeField<const P: U256>(());

/// An element of a prime field $\mathbb{F}_p$.
///
/// Represents an integer in the range [0, p-1] with arithmetic modulo p.
///
/// # Type Parameters
///
/// * `P` - The prime modulus
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct PrimeFieldValue<const P: U256> {
    value: U256,
}

impl<const P: U256> Display for PrimeFieldValue<P> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        Display::fmt(&self.value, f)
    }
}

impl<const P: U256> LowerHex for PrimeFieldValue<P> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        LowerHex::fmt(&self.value, f)
    }
}

/// Error returned when attempting to create a prime field with a non-prime modulus.
#[derive(Debug)]
pub struct NonPrimeModulusError;

impl Display for NonPrimeModulusError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameter p: not a prime number")
    }
}

impl std::error::Error for NonPrimeModulusError {}

impl<const P: U256> PrimeField<P> {
    pub const fn new() -> Result<Self, NonPrimeModulusError> {
        if !fermat_primality_test::<P>() {
            return Err(NonPrimeModulusError);
        }

        Ok(Self(()))
    }
}

impl<const P: U256> Field for PrimeField<P> {
    type Value = PrimeFieldValue<P>;

    fn value(&self, number: impl Into<U256>) -> Self::Value {
        Self::Value {
            value: number.into() % P,
        }
    }

    fn random_value(&self) -> Self::Value {
        Self::Value {
            value: random::random_u256() % P,
        }
    }

    fn characteristic() -> U256 {
        P
    }
}

impl<const P: U256> FieldValue<PrimeField<P>> for PrimeFieldValue<P> {
    const ADDITIVE_IDENTITY: Self = Self { value: U256::MIN };
    const MULTIPLICATIVE_IDENTITY: Self = Self { value: U256::ONE };

    fn is_additive_identity(&self) -> bool {
        self.value.is_zero()
    }

    fn is_multiplicative_identity(&self) -> bool {
        self.value == 1
    }

    fn multiplicative_inverse(&self) -> Option<Self> {
        if self.value.is_zero() {
            return None;
        }

        Some(Self {
            value: modular_multiplicative_inverse::<P>(self.value.clone()),
        })
    }

    fn sqrt(&self) -> SqrtResult<PrimeField<P>> {
        if let Some(pos_root) = modular_sqrt::<P>(self.value.clone()) {
            if pos_root.is_zero() {
                SqrtResult::One(Self::ADDITIVE_IDENTITY)
            } else {
                let neg_root = P - &pos_root;
                SqrtResult::Two(Self { value: pos_root }, Self { value: neg_root })
            }
        } else {
            SqrtResult::None
        }
    }

    fn is_square(&self) -> bool {
        legendre::<P>(self.value.clone()) >= 0
    }

    fn cbrt(&self) -> Self {
        Self {
            value: modular_cbrt::<P>(self.value.clone()),
        }
    }
}

const impl<const P: U256> Add<&PrimeFieldValue<P>> for &PrimeFieldValue<P> {
    type Output = PrimeFieldValue<P>;
    fn add(self, other: &PrimeFieldValue<P>) -> Self::Output {
        PrimeFieldValue::<P> {
            value: modular_add::<P>(&self.value, &other.value),
        }
    }
}

const impl<const P: U256> AddAssign<&Self> for PrimeFieldValue<P> {
    fn add_assign(&mut self, other: &Self) {
        self.value = modular_add::<P>(&self.value, &other.value);
    }
}

const impl<const P: U256> Sub<&PrimeFieldValue<P>> for &PrimeFieldValue<P> {
    type Output = PrimeFieldValue<P>;
    fn sub(self, other: &PrimeFieldValue<P>) -> Self::Output {
        PrimeFieldValue::<P> {
            value: modular_subtract::<P>(&self.value, &other.value),
        }
    }
}

const impl<const P: U256> SubAssign<&Self> for PrimeFieldValue<P> {
    fn sub_assign(&mut self, other: &Self) {
        self.value = modular_subtract::<P>(&self.value, &other.value);
    }
}

const impl<const P: U256> Neg for PrimeFieldValue<P> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::ADDITIVE_IDENTITY - self
    }
}

const impl<const P: U256> Neg for &PrimeFieldValue<P> {
    type Output = PrimeFieldValue<P>;
    fn neg(self) -> Self::Output {
        PrimeFieldValue::ADDITIVE_IDENTITY - self
    }
}

const impl<const P: U256> Mul<&PrimeFieldValue<P>> for &PrimeFieldValue<P> {
    type Output = PrimeFieldValue<P>;
    fn mul(self, other: &PrimeFieldValue<P>) -> Self::Output {
        PrimeFieldValue::<P> {
            value: modular_multiply::<P>(&self.value, &other.value),
        }
    }
}

const impl<const P: U256> MulAssign<&Self> for PrimeFieldValue<P> {
    fn mul_assign(&mut self, other: &Self) {
        self.value = modular_multiply::<P>(&self.value, &other.value);
    }
}

const impl<const P: U256> Mul<&u32> for &PrimeFieldValue<P> {
    type Output = PrimeFieldValue<P>;
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn mul(self, factor: &u32) -> Self::Output {
        PrimeFieldValue {
            value: modular_multiply::<P>(
                &(U256::new([(*factor).into(), 0, 0, 0]) % P),
                &self.value,
            ),
        }
    }
}

impl<const P: U256> Div<&PrimeFieldValue<P>> for &PrimeFieldValue<P> {
    type Output = Option<PrimeFieldValue<P>>;
    fn div(self, divisor: &PrimeFieldValue<P>) -> Self::Output {
        divisor.multiplicative_inverse().map(|inverse| self * inverse)
    }
}

impl_ops_forward!(commutative const PrimeFieldValue<P>, _, _, Add, add, AddAssign, add_assign, const P: U256);
impl_ops_forward!(const PrimeFieldValue<P>, _, _, Sub, sub, SubAssign, sub_assign, const P: U256);
impl_ops_forward!(commutative const PrimeFieldValue<P>, _, _, Mul, mul, MulAssign, mul_assign, const P: U256);
impl_ops_forward!(const PrimeFieldValue<P>, u32, _, Mul, mul, const P: U256);
impl_ops_forward!(PrimeFieldValue<P>, PrimeFieldValue<P>, Option<PrimeFieldValue<P>>, Div, div, const P: U256);
