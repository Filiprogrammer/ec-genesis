use crate::field::{Field, FieldValue};
use std::rc::Rc;

pub struct EllipticCurve<F, V> {
    field: Rc<F>,
    a: V,
    b: V,
}

pub struct Coordinates<V> {
    x: V,
    y: V,
}

impl<V> Coordinates<V> {
    pub fn new(x: V, y: V) -> Self {
        Self { x, y }
    }

    pub fn x(&self) -> &V {
        &self.x
    }

    pub fn y(&self) -> &V {
        &self.y
    }
}

impl<V: FieldValue> PartialEq for Coordinates<V> {
    fn eq(&self, other: &Self) -> bool {
        (self.x.equals(&other.x)) && (self.y.equals(&other.y))
    }
}

impl<V: FieldValue> Eq for Coordinates<V> {}

impl<V: Clone> Clone for Coordinates<V> {
    fn clone(&self) -> Self {
        Self {
            x: self.x.clone(),
            y: self.y.clone(),
        }
    }
}

pub struct EllipticCurvePoint<F, V> {
    curve: Rc<EllipticCurve<F, V>>,
    coords: Option<Coordinates<V>>,
}

impl<F, V> EllipticCurvePoint<F, V> {
    pub fn new(curve: Rc<EllipticCurve<F, V>>, coords: Option<Coordinates<V>>) -> Self {
        Self { curve, coords }
    }

    pub fn is_point_at_infinity(&self) -> bool {
        self.coords.is_none()
    }

    pub fn coords(&self) -> Option<&Coordinates<V>> {
        self.coords.as_ref()
    }
}

impl<F, V: FieldValue> PartialEq for EllipticCurvePoint<F, V> {
    fn eq(&self, other: &Self) -> bool {
        match (self.coords.as_ref(), other.coords.as_ref()) {
            (None, None) => true,
            (Some(a), Some(b)) => a == b,
            _ => false,
        }
    }
}

impl<F, V: FieldValue> Eq for EllipticCurvePoint<F, V> {}

impl<F, V: Clone> Clone for EllipticCurvePoint<F, V> {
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

impl<F: Field<V>, V: FieldValue + Clone> EllipticCurve<F, V> {
    pub fn new(field: Rc<F>, a: V, b: V) -> Result<Self, InvalidEllipticCurveParams> {
        //if (4 * a * a * a + 27 * b * b) == 0 {
        if a.mul_factor(4)
            .mul(&a)
            .mul(&a)
            .add(&b.mul_factor(27).mul(&b))
            .is_identity_element()
        {
            return Err(InvalidEllipticCurveParams);
        }

        let instance = Self { field, a, b };

        Ok(instance)
    }

    pub fn add(
        &self,
        p: &EllipticCurvePoint<F, V>,
        q: &EllipticCurvePoint<F, V>,
    ) -> EllipticCurvePoint<F, V> {
        match (&p.coords, &q.coords) {
            (None, None) => EllipticCurvePoint {
                curve: Rc::clone(&p.curve),
                coords: None,
            },
            (None, Some(_)) => q.clone(),
            (Some(_), None) => p.clone(),
            (Some(pc), Some(qc)) => {
                let s = if pc == qc {
                    pc.x.mul_factor(3)
                        .mul(&pc.x)
                        .add(&self.a)
                        .div(&pc.y.mul_factor(2))
                } else {
                    qc.y.sub(&pc.y).div(&qc.x.sub(&pc.x))
                };

                match s {
                    Some(s) => {
                        let x = s.mul(&s).sub(&pc.x).sub(&qc.x);
                        let y = s.mul(&pc.x.sub(&x)).sub(&pc.y);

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

    pub fn mul(&self, factor: u64, p: &EllipticCurvePoint<F, V>) -> EllipticCurvePoint<F, V> {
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

    pub fn get_y(&self, x: &V) -> Option<(V, V)> {
        // sqrt(x^3 + ax + b)
        x.mul(x).mul(x).add(&self.a.mul(x)).add(&self.b).sqrt()
    }
}
