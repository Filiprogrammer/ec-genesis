use std::error::Error;
use crate::field::{Field, FieldValue};

pub struct EllipticCurve<F, V> {
    field: F,
    a: V,
    b: V,
}

pub struct EllipticCurvePoint<F, V> {
    curve: EllipticCurve<F, V>,
    x: V,
    y: V,
}

pub struct InvalidEllipticCurveParams;

impl std::fmt::Display for InvalidEllipticCurveParams {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameters a and b: 4a^3 + 27b^2 must not equal 0")
    }
}

impl<F: Field, V: FieldValue> EllipticCurve<F, V> {
    pub fn new(field: F, a: V, b: V) -> Result<Self, InvalidEllipticCurveParams> {
        if a.mul_factor(4).mul(&a).mul(&a).add(&b.mul_factor(27).mul(&b)).is_identity_element() {
        //if (4 * a * a * a + 27 * b * b) == 0 {
            return Err(InvalidEllipticCurveParams);
        }

        let instance = Self {
            field: field,
            a: a,
            b: b,
        };

        Ok(instance)
    }
}
