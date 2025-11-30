use super::{Field, FieldValue, SqrtResult};
use crate::bigint::u256::U256;
use crate::impl_operator;
use crate::modular_arithmetic::{
    modular_add, modular_exponentiate, modular_multiplicative_inverse, modular_multiply,
    modular_subtract,
};
use crate::primes::fermat_primality_test;
use crate::random;
use std::fmt::Display;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

#[derive(Clone, Copy)]
pub struct PrimeField<const P: U256>(());

#[derive(Clone, PartialEq, Eq)]
pub struct PrimeFieldValue<const P: U256> {
    value: U256,
}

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

    fn add(&self, other: &Self) -> Self {
        Self {
            value: modular_add::<P>(&self.value, &other.value),
        }
    }

    fn sub(&self, rhs: &Self) -> Self {
        Self {
            value: modular_subtract::<P>(&self.value, &rhs.value),
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            value: modular_multiply::<P>(&self.value, &other.value),
        }
    }

    fn mul_factor(&self, factor: u32) -> Self {
        Self {
            value: modular_multiply::<P>(&(U256::new([factor.into(), 0, 0, 0]) % P), &self.value),
        }
    }

    fn multiplicative_inverse(&self) -> Option<Self> {
        if self.value.is_zero() {
            return None;
        }

        Some(Self {
            value: modular_multiplicative_inverse::<P>(self.value.clone()),
        })
    }

    fn div(&self, rhs: &Self) -> Option<Self> {
        rhs.multiplicative_inverse().map(|inverse| self * inverse)
    }

    fn sqrt(&self) -> SqrtResult<PrimeField<P>> {
        match legendre::<P>(self.value.clone()) {
            1 => {
                if P & 3 != 3 {
                    todo!("Tonelli-Shanks algorithm not yet implemented");
                } else {
                    let pos_root =
                        modular_exponentiate::<P>(self.value.clone(), &((P + 1u64) >> 2));
                    let neg_root = P - &pos_root;

                    SqrtResult::Two(Self { value: pos_root }, Self { value: neg_root })
                }
            }
            0 => SqrtResult::One(Self::ADDITIVE_IDENTITY),
            _ => SqrtResult::None,
        }
    }

    fn is_square(&self) -> bool {
        legendre::<P>(self.value.clone()) >= 0
    }

    fn cbrt(&self) -> Self {
        if self.value.is_zero() {
            todo!();
        }

        // https://www.sciencedirect.com/science/article/pii/S1877050921001022
        let result = match P % 3u32 {
            0 => modular_exponentiate::<P>(self.value.clone(), &(P / 3u32)),
            2 => modular_exponentiate::<P>(self.value.clone(), &(((P / 3u32) << 1) + 1u32)),
            /*1*/ _ => todo!(),
        };

        Self { value: result }
    }
}

impl_operator!(Add, add, FieldValue::add, PrimeFieldValue<P>, PrimeFieldValue<P>, const P: U256);
impl_operator!(Sub, sub, FieldValue::sub, PrimeFieldValue<P>, PrimeFieldValue<P>, const P: U256);
impl_operator!(Mul, mul, FieldValue::mul, PrimeFieldValue<P>, PrimeFieldValue<P>, const P: U256);
impl_operator!(Div, div, FieldValue::div, PrimeFieldValue<P>, Option<PrimeFieldValue<P>>, const P: U256);

impl<const P: U256> AddAssign for PrimeFieldValue<P> {
    fn add_assign(&mut self, other: Self) {
        self.value = modular_add::<P>(&self.value, &other.value);
    }
}

impl<const P: U256> AddAssign<&Self> for PrimeFieldValue<P> {
    fn add_assign(&mut self, other: &Self) {
        self.value = modular_add::<P>(&self.value, &other.value);
    }
}

impl<const P: U256> SubAssign for PrimeFieldValue<P> {
    fn sub_assign(&mut self, other: Self) {
        self.value = modular_subtract::<P>(&self.value, &other.value);
    }
}

impl<const P: U256> SubAssign<&Self> for PrimeFieldValue<P> {
    fn sub_assign(&mut self, other: &Self) {
        self.value = modular_subtract::<P>(&self.value, &other.value);
    }
}

impl<const P: U256> Neg for PrimeFieldValue<P> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::ADDITIVE_IDENTITY - self
    }
}

/// This function expects modulus to be at least 3.
fn legendre<const P: U256>(a: U256) -> i8 {
    match modular_exponentiate::<P>(a, &((P - 1u64) >> 1)) {
        U256::ONE => 1,
        U256::MIN => 0,
        _ => -1,
    }
}
