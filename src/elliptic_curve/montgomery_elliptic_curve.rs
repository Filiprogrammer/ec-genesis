use super::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use super::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
use super::{EllipticCurve, EllipticCurvePoint, NonZeroU128WithInfinity};
use crate::field::{Field, FieldValue, SqrtResult};
use std::fmt::Display;

pub struct MontgomeryEllipticCurve<F: Field> {
    field: F,
    a: F::Value,
    b: F::Value,
}

#[derive(Debug)]
pub enum MontgomeryEllipticCurveConstructError {
    SingularCurve,
    InvalidFieldCharacteristic,
}

impl Display for MontgomeryEllipticCurveConstructError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            MontgomeryEllipticCurveConstructError::SingularCurve => write!(
                f,
                "Curve is singular: Invalid parameters A and B: A^2 must not be 4 and B must not be 0, so to satisfy the discriminant 16(A^2 - 4)B^2 not being 0."
            ),
            MontgomeryEllipticCurveConstructError::InvalidFieldCharacteristic => {
                write!(f, "Montgomery form is not compatible with a field of characteristic 2")
            }
        }
    }
}

impl<F: Field + Copy> MontgomeryEllipticCurve<F> {
    pub fn new(
        field: F,
        a: F::Value,
        b: F::Value,
    ) -> Result<Self, MontgomeryEllipticCurveConstructError> {
        if field.characteristic() == 2 {
            // Point doubling in Montgomery form involves division by 2*B*y.
            // When the characteristic of the field is 2, 2 becomes 0 because 2 mod 2 = 0.
            // This leads to division by zero, which is undefined.
            // Thus a field with characteristic 2 is incompatible with the Montgomery form.
            return Err(MontgomeryEllipticCurveConstructError::InvalidFieldCharacteristic);
        }

        // TODO: Unsure about characteristic 3
        if field.characteristic() == 3 {
            todo!();
        }

        if b.is_identity_element() || field.mul(&a, &a) == F::Value::from(4) {
            return Err(MontgomeryEllipticCurveConstructError::SingularCurve);
        }

        let instance = Self { field, a, b };

        Ok(instance)
    }

    pub fn field(&self) -> F {
        self.field
    }

    pub fn a(&self) -> &F::Value {
        &self.a
    }

    pub fn b(&self) -> &F::Value {
        &self.b
    }
}

impl<F: Field> TryFrom<WeierstrassEllipticCurve<F>> for MontgomeryEllipticCurve<F> {
    type Error = &'static str;

    fn try_from(weierstrass_curve: WeierstrassEllipticCurve<F>) -> Result<Self, Self::Error> {
        todo!();
    }
}

impl<F: Field> TryFrom<ShortWeierstrassEllipticCurve<F>> for MontgomeryEllipticCurve<F> {
    type Error = &'static str;

    fn try_from(
        short_weierstrass_curve: ShortWeierstrassEllipticCurve<F>,
    ) -> Result<Self, Self::Error> {
        todo!();
    }
}

impl<F: Field> EllipticCurve<F> for MontgomeryEllipticCurve<F>
where
    EllipticCurvePoint<F>: Clone,
{
    fn add(&self, p: &EllipticCurvePoint<F>, q: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        todo!();
    }

    fn mul(&self, factor: u64, p: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        todo!();
    }

    fn get_y(&self, x: &F::Value) -> SqrtResult<F> {
        todo!();
    }

    fn discriminant(&self) -> F::Value {
        let reduced_disc = self.field.sub(&self.field.mul(&self.a, &self.a), &F::Value::from(4));
        self.field
            .mul_factor(16, &self.field.mul(&self.field.mul(&self.b, &self.b), &reduced_disc))
    }

    fn is_point_on_curve(&self, p: &EllipticCurvePoint<F>) -> bool {
        todo!();
    }

    fn order(&self) -> NonZeroU128WithInfinity {
        todo!();
    }
}
