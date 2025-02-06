pub trait FieldValue {
    fn add(&self, other: &Self) -> Self;
    fn mul(&self, other: &Self) -> Self;
    fn mul_factor(&self, factor: i64) -> Self;
    fn sqrt(&self) -> Option<(Self, Self)> where Self: Sized;
    fn is_identity_element(&self) -> bool;
}

pub trait Field<V> {
    fn identity_element(&self) -> V;
}
