use super::{Coordinates, EllipticCurve, EllipticCurvePoint};
use crate::field::{Field, FieldValue};

pub struct ShortWeierstrassEllipticCurve<F: Field> {
    field: F,
    a: F::Value,
    b: F::Value,
}

#[derive(Debug)]
pub enum ShortWeierstrassEllipticCurveConstructError {
    DiscriminantWasZero,
    InvalidFieldCharacteristic,
}

impl std::fmt::Display for ShortWeierstrassEllipticCurveConstructError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            ShortWeierstrassEllipticCurveConstructError::DiscriminantWasZero => write!(
                f,
                "Invalid parameters a and b: The discriminant (4a^3 + 27b^2) must not equal 0"
            ),
            ShortWeierstrassEllipticCurveConstructError::InvalidFieldCharacteristic => {
                write!(f, "The characteristic of the field must not be 2 or 3")
            }
        }
    }
}

impl<F: Field> ShortWeierstrassEllipticCurve<F> {
    pub fn new(
        field: F,
        a: F::Value,
        b: F::Value,
    ) -> Result<Self, ShortWeierstrassEllipticCurveConstructError> {
        if matches!(field.characteristic(), 2 | 3) {
            return Err(ShortWeierstrassEllipticCurveConstructError::InvalidFieldCharacteristic);
        }

        //if (4 * a * a * a + 27 * b * b) == 0 {
        let acube = field.mul(&field.mul(&a, &a), &a);
        let bsquare = field.mul(&b, &b);
        let discriminant = field.add(&field.mul_factor(4, &acube), &field.mul_factor(27, &bsquare));
        if discriminant.is_identity_element() {
            return Err(ShortWeierstrassEllipticCurveConstructError::DiscriminantWasZero);
        }

        let instance = Self { field, a, b };

        Ok(instance)
    }
}

impl<F: Field> EllipticCurve<F> for ShortWeierstrassEllipticCurve<F>
where
    EllipticCurvePoint<F>: Clone,
{
    fn add(&self, p: &EllipticCurvePoint<F>, q: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        match (&p.coords, &q.coords) {
            (None, None) => EllipticCurvePoint { coords: None },
            (None, Some(_)) => q.clone(),
            (Some(_), None) => p.clone(),
            (Some(pc), Some(qc)) => {
                let s = if pc == qc {
                    self.field.div(
                        &self
                            .field
                            .add(&self.field.mul(&self.field.mul_factor(3, &pc.x), &pc.x), &self.a),
                        &self.field.mul_factor(2, &pc.y),
                    )
                } else {
                    self.field
                        .div(&self.field.sub(&qc.y, &pc.y), &self.field.sub(&qc.x, &pc.x))
                };

                match s {
                    Some(s) => {
                        let x = self
                            .field
                            .sub(&self.field.sub(&self.field.mul(&s, &s), &pc.x), &qc.x);
                        let y = self
                            .field
                            .sub(&self.field.mul(&s, &self.field.sub(&pc.x, &x)), &pc.y);

                        EllipticCurvePoint {
                            coords: Some(Coordinates { x, y }),
                        }
                    }
                    None => EllipticCurvePoint { coords: None },
                }
            }
        }
    }

    fn mul(&self, factor: u64, p: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        let mut r = if factor % 2 == 0 {
            EllipticCurvePoint::new(None)
        } else {
            p.clone()
        };

        let mut q = p.clone();
        let factor_msb = std::mem::size_of_val(&factor) as u32 * 8 - factor.leading_zeros();

        for i in 1..factor_msb {
            // Double
            q = self.add(&q, &q);

            if (factor & (1 << i)) != 0 {
                // and Add
                r = self.add(&r, &q);
            }
        }

        r
    }

    fn get_y(&self, x: &F::Value) -> Option<(F::Value, F::Value)> {
        // sqrt(x^3 + ax + b)
        let xcube = self.field.mul(&self.field.mul(x, x), x);
        let ax = self.field.mul(&self.a, x);
        let ysquare = self.field.add(&self.field.add(&xcube, &ax), &self.b);
        self.field.sqrt(&ysquare)
    }
}
