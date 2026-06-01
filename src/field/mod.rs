use crate::bigint::U256;
use std::fmt::{Debug, Display};
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

pub enum SqrtResult<F: Field> {
    None,
    One(F::Value),
    Two(F::Value, F::Value),
}

// Hack adopted from the imply_hack crate.
// This works around the lack of Rust RFC 2089 (extended implied bounds).
trait Imply<T>: ImplyInner<T, Is = T> {}
impl<T, U> Imply<T> for U {}
trait ImplyInner<T> {
    type Is;
}
impl<T, U> ImplyInner<T> for U {
    type Is = T;
}

/// Trait defining a mathematical field.
///
/// A field is an algebraic structure with addition, subtraction, multiplication,
/// and division (except by zero) operations. This trait represents the field itself,
/// while field elements implement [`FieldValue`].
#[allow(private_bounds)]
pub trait Field:
    Sized
    + Copy
    + PartialEq
    + Eq
    + for<'a> Imply<&'a Self::Value, Is: Add<Self::Value, Output = Self::Value>>
    + for<'a> Imply<&'a Self::Value, Is: Add<&'a Self::Value, Output = Self::Value>>
    + for<'a> Imply<&'a Self::Value, Is: Sub<Self::Value, Output = Self::Value>>
    + for<'a> Imply<&'a Self::Value, Is: Sub<&'a Self::Value, Output = Self::Value>>
    + for<'a> Imply<&'a Self::Value, Is: Neg<Output = Self::Value>>
    + for<'a> Imply<&'a Self::Value, Is: Mul<Self::Value, Output = Self::Value>>
    + for<'a> Imply<&'a Self::Value, Is: Mul<&'a Self::Value, Output = Self::Value>>
    + for<'a> Imply<&'a Self::Value, Is: Div<Self::Value, Output = Option<Self::Value>>>
    + for<'a> Imply<&'a Self::Value, Is: Div<&'a Self::Value, Output = Option<Self::Value>>>
{
    /// Type representing elements of this field.
    type Value: FieldValue<Self>;

    /// Create a field element from a value.
    fn value(&self, value: impl Into<U256>) -> Self::Value;

    /// Generate a pseudo-random field element.
    fn random_value(&self) -> Self::Value;

    fn characteristic() -> U256;
}

/// Trait defining a field element.
///
/// This trait must be implemented by types representing elements of a field.
/// It defines all arithmetic operations and properties of field elements.
///
/// # Type Parameters
///
/// * `F` - The field type that this value belongs to
pub trait FieldValue<F: Field>:
    Sized
    + Clone
    + Debug
    + Display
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
    + MulAssign
    + for<'a> MulAssign<&'a Self>
    + Div<Self, Output = Option<Self>>
    + for<'a> Div<&'a Self, Output = Option<Self>>
{
    const ADDITIVE_IDENTITY: Self;
    const MULTIPLICATIVE_IDENTITY: Self;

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
