pub trait FieldValue {
    fn add(&self, other: &Self) -> Self;
    fn mul(&self, other: &Self) -> Self;
    fn mul_factor(&self, factor: u64) -> Self;
    fn is_identity_element(&self) -> bool;
}

pub trait Field {
    fn add<V: FieldValue>(&self, lvalue: V, rvalue: V) -> V;
    fn sqrt<V: FieldValue>(&self, value: V) -> (V, V);
}
