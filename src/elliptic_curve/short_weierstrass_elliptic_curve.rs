use super::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use super::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
use super::{Coordinates, EllipticCurve, EllipticCurvePoint, NonZeroU128WithInfinity};
use crate::field::{Field, FieldValue, SqrtResult};
use std::fmt::Display;
use std::num::NonZeroU128;

pub struct ShortWeierstrassEllipticCurve<F: Field> {
    field: F,
    a: F::Value,
    b: F::Value,
}

#[derive(Debug)]
pub enum ShortWeierstrassEllipticCurveConstructError {
    SingularCurve,
    InvalidFieldCharacteristic,
}

impl Display for ShortWeierstrassEllipticCurveConstructError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            ShortWeierstrassEllipticCurveConstructError::SingularCurve => write!(
                f,
                "Curve is singular: Invalid parameters a and b: The discriminant -16(4a^3 + 27b^2) must not equal 0"
            ),
            ShortWeierstrassEllipticCurveConstructError::InvalidFieldCharacteristic => {
                write!(f, "The General Weierstrass Form cannot be transformed to the Short Weierstrass Form on a field of characteristic 2 or 3")
            }
        }
    }
}

impl<F: Field + Copy> ShortWeierstrassEllipticCurve<F> {
    pub fn new(
        field: F,
        a: F::Value,
        b: F::Value,
    ) -> Result<Self, ShortWeierstrassEllipticCurveConstructError> {
        if matches!(field.characteristic(), 2 | 3) {
            // Transforming the General Weierstrass Form to the Short Weierstrass Form involves division by 2 and 3.
            // Thus the characteristic of the field must not be divisible by 2 or 3, since that would lead to division by zero.
            // Since the characteristic of a finite field is always prime, the only characteristics divisible by 2 or 3 are 2 or 3 themselves.
            return Err(ShortWeierstrassEllipticCurveConstructError::InvalidFieldCharacteristic);
        }

        // If the discriminant is 0, then the curve is singular. Which means that it has a cusp or self-intersection.
        if depressed_cubic_reduced_discriminant(&field, &a, &b).is_identity_element() {
            return Err(ShortWeierstrassEllipticCurveConstructError::SingularCurve);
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

impl<F: Field> TryFrom<WeierstrassEllipticCurve<F>> for ShortWeierstrassEllipticCurve<F> {
    type Error = &'static str;

    fn try_from(weierstrass_curve: WeierstrassEllipticCurve<F>) -> Result<Self, Self::Error> {
        todo!();
    }
}

impl<F: Field> TryFrom<MontgomeryEllipticCurve<F>> for ShortWeierstrassEllipticCurve<F> {
    type Error = &'static str;

    fn try_from(montgomery_curve: MontgomeryEllipticCurve<F>) -> Result<Self, Self::Error> {
        todo!();
    }
}

impl<F: Field> EllipticCurve<F> for ShortWeierstrassEllipticCurve<F>
where
    EllipticCurvePoint<F>: Clone,
{
    fn add(&self, p: &EllipticCurvePoint<F>, q: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        match (p, q) {
            (EllipticCurvePoint::PointAtInfinity, EllipticCurvePoint::PointAtInfinity) => {
                EllipticCurvePoint::PointAtInfinity
            }
            (EllipticCurvePoint::PointAtInfinity, EllipticCurvePoint::Finite(_)) => q.clone(),
            (EllipticCurvePoint::Finite(_), EllipticCurvePoint::PointAtInfinity) => p.clone(),
            (EllipticCurvePoint::Finite(pc), EllipticCurvePoint::Finite(qc)) => {
                let s = if pc == qc {
                    self.field.div(
                        &self
                            .field
                            .add(&self.field.mul(&self.field.mul_factor(3, &pc.x), &pc.x), &self.a),
                        &self.field.mul_factor(2, &pc.y), // TODO: What if pc.y is 0? Then this would divide by zero, right? Should we return the point at infinity in such a case?
                    )
                } else {
                    self.field
                        .div(&self.field.sub(&qc.y, &pc.y), &self.field.sub(&qc.x, &pc.x))
                };

                match s {
                    Some(s) => {
                        let x =
                            self.field.sub(&self.field.sub(&self.field.mul(&s, &s), &pc.x), &qc.x);
                        let y =
                            self.field.sub(&self.field.mul(&s, &self.field.sub(&pc.x, &x)), &pc.y);

                        EllipticCurvePoint::Finite(Coordinates::new(x, y))
                    }
                    None => EllipticCurvePoint::PointAtInfinity,
                }
            }
        }
    }

    fn mul(&self, factor: u64, p: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        let mut r = if factor % 2 == 0 {
            EllipticCurvePoint::PointAtInfinity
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

    fn get_y(&self, x: &F::Value) -> SqrtResult<F> {
        // sqrt(x^3 + ax + b)
        let xcube = self.field.mul(&self.field.mul(x, x), x);
        let ax = self.field.mul(&self.a, x);
        let ysquare = self.field.add(&self.field.add(&xcube, &ax), &self.b);
        self.field.sqrt(&ysquare)
    }

    fn discriminant(&self) -> F::Value {
        let reduced_disc = depressed_cubic_reduced_discriminant(&self.field, &self.a, &self.b);
        self.field
            .mul_factor(16, &self.field.sub(&self.field.identity_element(), &reduced_disc))
    }

    fn is_point_on_curve(&self, p: &EllipticCurvePoint<F>) -> bool {
        match p {
            EllipticCurvePoint::PointAtInfinity => true,
            EllipticCurvePoint::Finite(coords) => {
                let x = &coords.x;
                let xcube = self.field.mul(&self.field.mul(x, x), x);
                let ax = self.field.mul(&self.a, x);
                let rhs = self.field.add(&self.field.add(&xcube, &ax), &self.b);

                let y = &coords.y;
                let lhs = self.field.mul(y, y);

                lhs == rhs
            }
        }
    }

    fn order(&self) -> NonZeroU128WithInfinity {
        if self.field.characteristic() == 0 {
            // The field is infinite, thus there is an infinite number of points on the curve, meaning the order is infinite.
            return NonZeroU128WithInfinity::Infinity;
        }

        // Naive approach
        let mut order = 1; // Start at 1, since this includes the point at infinity
        for x in 0..self.field.characteristic() {
            match self.get_y(&F::Value::from(x)) {
                SqrtResult::Two(_, _) => {
                    order += 2;
                }
                SqrtResult::One(_) => {
                    order += 1;
                }
                SqrtResult::None => {}
            }
        }

        NonZeroU128WithInfinity::Finite(unsafe { NonZeroU128::new_unchecked(order) })

        // TODO: Schoof–Elkies–Atkin algorithm
        // order = P + 1 - t
        // We need to find the Frobenius trace t
    }
}

/// 4*a^3 + 27*b^2
fn depressed_cubic_reduced_discriminant<F: Field>(
    field: &F,
    a: &F::Value,
    b: &F::Value,
) -> F::Value {
    let acube = field.mul(&field.mul(a, a), a);
    let bsquare = field.mul(b, b);
    field.add(&field.mul_factor(4, &acube), &field.mul_factor(27, &bsquare))
}
