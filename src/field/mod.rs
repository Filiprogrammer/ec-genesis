use crate::bigint::u256::U256;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

pub enum SqrtResult<F: Field> {
    None,
    One(F::Value),
    Two(F::Value, F::Value),
}

pub enum DepressedCubicRoots<F: Field> {
    None,
    One(F::Value),
    Two(F::Value, F::Value),
    Three(F::Value, F::Value, F::Value),
}

pub trait Field: Sized + Copy {
    type Value: FieldValue<Self>;

    fn value(&self, value: impl Into<U256>) -> Self::Value;
    fn random_value(&self) -> Self::Value;
    fn characteristic() -> U256;
    fn solve_depressed_cubic(&self, a: &Self::Value, b: &Self::Value) -> DepressedCubicRoots<Self>;
}

pub trait FieldValue<F: Field>:
    Sized
    + Clone
    + PartialEq
    + Add<Self, Output = Self>
    + for<'a> Add<&'a Self, Output = Self>
    + AddAssign
    + for<'a> AddAssign<&'a Self>
    + Sub<Self, Output = Self>
    + for<'a> Sub<&'a Self, Output = Self>
    + SubAssign
    + for<'a> SubAssign<&'a Self>
    + Neg<Output = Self>
    + Mul<Self, Output = Self>
    + for<'a> Mul<&'a Self, Output = Self>
    + Div<Self, Output = Option<Self>>
    + for<'a> Div<&'a Self, Output = Option<Self>>
{
    fn additive_identity() -> Self;
    fn multiplicative_identity() -> Self;
    fn is_additive_identity(&self) -> bool;
    fn is_multiplicative_identity(&self) -> bool;
    fn add(&self, other: &Self) -> Self;
    fn sub(&self, rhs: &Self) -> Self;
    fn mul(&self, other: &Self) -> Self;
    fn mul_factor(&self, factor: u32) -> Self;
    fn multiplicative_inverse(&self) -> Option<Self>;
    fn div(&self, rhs: &Self) -> Option<Self>;
    fn sqrt(&self) -> SqrtResult<F>;
    fn is_square(&self) -> bool;
    fn cbrt(&self) -> Self;
}

pub mod prime_field;
pub mod real_field;
