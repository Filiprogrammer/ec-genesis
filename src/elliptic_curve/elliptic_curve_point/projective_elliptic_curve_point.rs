use super::affine_elliptic_curve_point::AffineEllipticCurvePoint;
use super::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use super::{EllipticCurvePoint, EllipticCurvePointOps};
use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use crate::elliptic_curve::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
use crate::field::{Field, FieldValue};

#[derive(Clone)]
pub struct ProjectiveEllipticCurvePoint<F: Field> {
    x: F::Value,
    y: F::Value,
    z: F::Value,
}

impl<F: Field> ProjectiveEllipticCurvePoint<F> {
    pub fn new(x: F::Value, y: F::Value, z: F::Value) -> Self {
        Self { x, y, z }
    }

    pub fn point_at_infinity() -> Self {
        Self {
            x: F::Value::additive_identity(),
            y: F::Value::multiplicative_identity(),
            z: F::Value::additive_identity(),
        }
    }

    pub fn x(&self) -> &F::Value {
        &self.x
    }

    pub fn y(&self) -> &F::Value {
        &self.y
    }

    pub fn z(&self) -> &F::Value {
        &self.z
    }
}

impl<F: Field> EllipticCurvePoint for ProjectiveEllipticCurvePoint<F> {
    fn is_point_at_infinity(&self) -> bool {
        self.z.is_additive_identity()
    }
}

impl<F: Field> PartialEq for ProjectiveEllipticCurvePoint<F> {
    fn eq(&self, other: &Self) -> bool {
        if self.z.is_additive_identity() && other.z.is_additive_identity() {
            return true;
        }

        self.x == other.x && self.y == other.y && self.z == other.z
    }
}

impl<F: Field> Eq for ProjectiveEllipticCurvePoint<F> {}

impl<F: Field> From<AffineEllipticCurvePoint<F>> for ProjectiveEllipticCurvePoint<F> {
    fn from(affine_point: AffineEllipticCurvePoint<F>) -> Self {
        match affine_point {
            AffineEllipticCurvePoint::PointAtInfinity => Self::point_at_infinity(),
            AffineEllipticCurvePoint::Finite(affine_coords) => Self {
                x: affine_coords.x().clone(),
                y: affine_coords.y().clone(),
                z: F::Value::multiplicative_identity(),
            },
        }
    }
}

impl<F: Field> From<JacobianEllipticCurvePoint<F>> for ProjectiveEllipticCurvePoint<F> {
    fn from(jacobian_point: JacobianEllipticCurvePoint<F>) -> Self {
        Self::from(AffineEllipticCurvePoint::from(jacobian_point))
    }
}

impl<F: Field + Copy> EllipticCurvePointOps<F, ShortWeierstrassEllipticCurve<F>>
    for ProjectiveEllipticCurvePoint<F>
{
    fn add(&self, other: &Self, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        todo!()
    }

    fn mul(&self, factor: u64, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        todo!()
    }

    fn is_on_curve(&self, curve: &ShortWeierstrassEllipticCurve<F>) -> bool {
        todo!()
    }
}

impl<F: Field + Copy> EllipticCurvePointOps<F, WeierstrassEllipticCurve<F>>
    for ProjectiveEllipticCurvePoint<F>
{
    fn add(&self, other: &Self, curve: &WeierstrassEllipticCurve<F>) -> Self {
        todo!()
    }

    fn mul(&self, factor: u64, curve: &WeierstrassEllipticCurve<F>) -> Self {
        todo!()
    }

    fn is_on_curve(&self, curve: &WeierstrassEllipticCurve<F>) -> bool {
        todo!()
    }
}
