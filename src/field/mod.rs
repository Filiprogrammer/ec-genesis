pub trait Field: Sized {
    type Value: FieldValue<Self> + Clone + From<u32>;

    fn identity_element(&self) -> Self::Value;
    fn characteristic(&self) -> u64;
    fn add(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value;
    fn sub(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value;
    fn mul(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value;
    fn mul_factor(&self, factor: u32, n: &Self::Value) -> Self::Value;
    fn multiplicative_inverse(&self, n: &Self::Value) -> Option<Self::Value>;
    fn div(&self, lhs: &Self::Value, rhs: &Self::Value) -> Option<Self::Value>;
    fn sqrt(&self, n: &Self::Value) -> Option<(Self::Value, Self::Value)>;
}

pub trait FieldValue<F: Field> {
    fn is_identity_element(&self) -> bool;
    fn equals(&self, other: &Self) -> bool;
}

pub mod prime_field;
pub mod real_field;
