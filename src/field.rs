pub trait FieldValue {
    fn add(&self, other: &Self) -> Self;
    fn sub(&self, rhs: &Self) -> Self;
    fn mul(&self, other: &Self) -> Self;
    fn mul_factor(&self, factor: u64) -> Self;
    fn multiplicative_inverse(&self) -> Option<Self>
    where
        Self: Sized;
    fn div(&self, rhs: &Self) -> Option<Self>
    where
        Self: Sized;
    fn sqrt(&self) -> Option<(Self, Self)>
    where
        Self: Sized;
    fn is_identity_element(&self) -> bool;
    fn equals(&self, other: &Self) -> bool;
}

pub trait Field<V> {
    fn identity_element(&self) -> V;
}
