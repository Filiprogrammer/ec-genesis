use std::ops::{Add, AddAssign, Div, Mul, Sub};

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
    type Value: FieldValue<Self>
        + Clone
        + PartialEq
        + Add<Self::Value, Output = Self::Value>
        + for<'a> Add<&'a Self::Value, Output = Self::Value>
        + AddAssign
        + for<'a> AddAssign<&'a Self::Value>
        + Sub<Self::Value, Output = Self::Value>
        + for<'a> Sub<&'a Self::Value, Output = Self::Value>
        + Mul<Self::Value, Output = Self::Value>
        + for<'a> Mul<&'a Self::Value, Output = Self::Value>
        + Div<Self::Value, Output = Option<Self::Value>>
        + for<'a> Div<&'a Self::Value, Output = Option<Self::Value>>;

    fn value(&self, value: u64) -> Self::Value;
    fn random_value(&self) -> Self::Value;
    fn characteristic() -> u64;
    fn solve_depressed_cubic(&self, a: &Self::Value, b: &Self::Value) -> DepressedCubicRoots<Self>;
}

pub trait FieldValue<F: Field>: Sized {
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
    fn cbrt(&self) -> Self;
}

pub mod prime_field;
pub mod real_field;
