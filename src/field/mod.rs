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

pub trait Field: Sized {
    type Value: FieldValue<Self> + Clone + From<u64> + PartialEq;

    fn identity_element(&self) -> Self::Value;
    fn characteristic(&self) -> u64;
    fn add(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value;
    fn sub(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value;
    fn mul(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value;
    fn mul_factor(&self, factor: u32, n: &Self::Value) -> Self::Value;
    fn multiplicative_inverse(&self, n: &Self::Value) -> Option<Self::Value>;
    fn div(&self, lhs: &Self::Value, rhs: &Self::Value) -> Option<Self::Value>;
    fn sqrt(&self, n: &Self::Value) -> SqrtResult<Self>;
    fn cbrt(&self, n: &Self::Value) -> Self::Value;
    fn solve_depressed_cubic(&self, a: &Self::Value, b: &Self::Value) -> DepressedCubicRoots<Self>;
}

pub trait FieldValue<F: Field> {
    fn random() -> Self;
    fn is_identity_element(&self) -> bool;
}

pub mod prime_field;
pub mod real_field;
