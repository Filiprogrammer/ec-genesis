//! An elliptic curve point in projective coordinates but the y-coordinate is omitted.

use super::affine_elliptic_curve_point::AffineEllipticCurvePoint;
use super::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use super::projective_elliptic_curve_point::ProjectiveEllipticCurvePoint;
use super::{EllipticCurvePoint, EllipticCurvePointOps};
use crate::elliptic_curve::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use crate::field::{Field, FieldValue};

#[derive(Clone)]
pub struct ProjectiveXZEllipticCurvePoint<F: Field> {
    x: F::Value,
    z: F::Value,
}

impl<F: Field> ProjectiveXZEllipticCurvePoint<F> {
    pub fn new(x: F::Value, z: F::Value) -> Self {
        Self { x, z }
    }

    pub fn point_at_infinity() -> Self {
        Self {
            x: F::Value::additive_identity(),
            z: F::Value::additive_identity(),
        }
    }

    pub fn x(&self) -> &F::Value {
        &self.x
    }

    pub fn z(&self) -> &F::Value {
        &self.z
    }
}

impl<F: Field> EllipticCurvePoint for ProjectiveXZEllipticCurvePoint<F> {
    fn is_point_at_infinity(&self) -> bool {
        self.z.is_additive_identity()
    }
}

impl<F: Field> PartialEq for ProjectiveXZEllipticCurvePoint<F> {
    fn eq(&self, other: &Self) -> bool {
        if self.z.is_additive_identity() && other.z.is_additive_identity() {
            return true;
        }

        self.x == other.x && self.z == other.z
    }
}

impl<F: Field> Eq for ProjectiveXZEllipticCurvePoint<F> {}

impl<F: Field> From<ProjectiveEllipticCurvePoint<F>> for ProjectiveXZEllipticCurvePoint<F> {
    fn from(projective_point: ProjectiveEllipticCurvePoint<F>) -> Self {
        Self {
            x: projective_point.x().clone(),
            z: projective_point.z().clone(),
        }
    }
}

impl<F: Field> From<AffineEllipticCurvePoint<F>> for ProjectiveXZEllipticCurvePoint<F> {
    fn from(affine_point: AffineEllipticCurvePoint<F>) -> Self {
        Self::from(ProjectiveEllipticCurvePoint::from(affine_point))
    }
}

impl<F: Field> From<JacobianEllipticCurvePoint<F>> for ProjectiveXZEllipticCurvePoint<F> {
    fn from(jacobian_point: JacobianEllipticCurvePoint<F>) -> Self {
        Self::from(ProjectiveEllipticCurvePoint::from(jacobian_point))
    }
}

impl<F: Field + Copy> EllipticCurvePointOps<F, MontgomeryEllipticCurve<F>>
    for ProjectiveXZEllipticCurvePoint<F>
{
    fn add(&self, other: &Self, curve: &MontgomeryEllipticCurve<F>) -> Self {
        todo!()
    }

    fn mul(&self, factor: u64, curve: &MontgomeryEllipticCurve<F>) -> Self {
        todo!()
    }

    fn is_on_curve(&self, curve: &MontgomeryEllipticCurve<F>) -> bool {
        todo!()
    }
}
