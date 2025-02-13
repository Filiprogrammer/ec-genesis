use crate::field::{Field, FieldValue};
use std::rc::Rc;

pub struct EllipticCurve<F: Field> {
    field: Rc<F>,
    a: F::Value,
    b: F::Value,
}

pub struct Coordinates<F: Field> {
    x: F::Value,
    y: F::Value,
}

impl<F: Field> Coordinates<F> {
    pub fn new(x: F::Value, y: F::Value) -> Self {
        Self { x, y }
    }

    pub fn x(&self) -> &F::Value {
        &self.x
    }

    pub fn y(&self) -> &F::Value {
        &self.y
    }
}

impl<F: Field> PartialEq for Coordinates<F> {
    fn eq(&self, other: &Self) -> bool {
        (self.x.equals(&other.x)) && (self.y.equals(&other.y))
    }
}

impl<F: Field> Eq for Coordinates<F> {}

impl<F: Field> Clone for Coordinates<F> {
    fn clone(&self) -> Self {
        Self {
            x: self.x.clone(),
            y: self.y.clone(),
        }
    }
}

pub struct EllipticCurvePoint<F: Field> {
    curve: Rc<EllipticCurve<F>>,
    coords: Option<Coordinates<F>>,
}

impl<F: Field> EllipticCurvePoint<F> {
    pub fn new(curve: Rc<EllipticCurve<F>>, coords: Option<Coordinates<F>>) -> Self {
        Self { curve, coords }
    }

    pub fn is_point_at_infinity(&self) -> bool {
        self.coords.is_none()
    }

    pub fn coords(&self) -> Option<&Coordinates<F>> {
        self.coords.as_ref()
    }
}

impl<F: Field> PartialEq for EllipticCurvePoint<F> {
    fn eq(&self, other: &Self) -> bool {
        match (self.coords.as_ref(), other.coords.as_ref()) {
            (None, None) => true,
            (Some(a), Some(b)) => a == b,
            _ => false,
        }
    }
}

impl<F: Field> Eq for EllipticCurvePoint<F> {}

impl<F: Field> Clone for EllipticCurvePoint<F> {
    fn clone(&self) -> Self {
        Self {
            curve: Rc::clone(&self.curve),
            coords: self.coords.as_ref().cloned(),
        }
    }
}

#[derive(Debug)]
pub struct InvalidEllipticCurveParams;

impl std::fmt::Display for InvalidEllipticCurveParams {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameters a and b: 4a^3 + 27b^2 must not equal 0")
    }
}

impl<F: Field> EllipticCurve<F> {
    pub fn new(field: Rc<F>, a: F::Value, b: F::Value) -> Result<Self, InvalidEllipticCurveParams> {
        //if (4 * a * a * a + 27 * b * b) == 0 {
        let acube = field.mul(&field.mul(&a, &a), &a);
        let bsquare = field.mul(&b, &b);
        if field
            .add(&field.mul_factor(4, &acube), &field.mul_factor(27, &bsquare))
            .is_identity_element()
        {
            return Err(InvalidEllipticCurveParams);
        }

        let instance = Self { field, a, b };

        Ok(instance)
    }

    pub fn add(
        &self,
        p: &EllipticCurvePoint<F>,
        q: &EllipticCurvePoint<F>,
    ) -> EllipticCurvePoint<F> {
        match (&p.coords, &q.coords) {
            (None, None) => EllipticCurvePoint {
                curve: Rc::clone(&p.curve),
                coords: None,
            },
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
                            curve: Rc::clone(&p.curve),
                            coords: Some(Coordinates { x, y }),
                        }
                    }
                    None => EllipticCurvePoint {
                        curve: Rc::clone(&p.curve),
                        coords: None,
                    },
                }
            }
        }
    }

    pub fn mul(&self, factor: u64, p: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        let mut r = if factor % 2 == 0 {
            EllipticCurvePoint::new(Rc::clone(&p.curve), None)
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

    pub fn get_y(&self, x: &F::Value) -> Option<(F::Value, F::Value)> {
        // sqrt(x^3 + ax + b)
        let xcube = self.field.mul(&self.field.mul(&x, &x), x);
        let ax = self.field.mul(&self.a, x);
        let ysquare = self.field.add(&self.field.add(&xcube, &ax), &self.b);
        self.field.sqrt(&ysquare)
    }
}
