//! An elliptic curve point in projective coordinates but the y-coordinate is omitted.

use super::affine_elliptic_curve_point::AffineEllipticCurvePoint;
use super::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use super::projective_elliptic_curve_point::ProjectiveEllipticCurvePoint;
use super::{EllipticCurve, EllipticCurvePoint, EllipticCurvePointOps};
use crate::elliptic_curve::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use crate::field::{Field, FieldValue};
use std::marker::PhantomData;

#[derive(Clone)]
pub struct ProjectiveXZEllipticCurvePoint<F: Field, C: EllipticCurve<F>> {
    x: F::Value,
    z: F::Value,
    _curve_marker: PhantomData<C>,
}

impl<F: Field, C: EllipticCurve<F>> ProjectiveXZEllipticCurvePoint<F, C> {
    pub fn new(x: F::Value, z: F::Value) -> Self {
        Self {
            x,
            z,
            _curve_marker: PhantomData,
        }
    }

    pub fn point_at_infinity() -> Self {
        Self {
            x: F::Value::additive_identity(),
            z: F::Value::additive_identity(),
            _curve_marker: PhantomData,
        }
    }

    pub fn x(&self) -> &F::Value {
        &self.x
    }

    pub fn z(&self) -> &F::Value {
        &self.z
    }
}

impl<F: Field, C: EllipticCurve<F>> EllipticCurvePoint for ProjectiveXZEllipticCurvePoint<F, C> {
    fn is_point_at_infinity(&self) -> bool {
        self.z.is_additive_identity()
    }
}

impl<F: Field, C: EllipticCurve<F>> PartialEq for ProjectiveXZEllipticCurvePoint<F, C> {
    fn eq(&self, other: &Self) -> bool {
        if self.z.is_additive_identity() && other.z.is_additive_identity() {
            return true;
        }

        self.x == other.x && self.z == other.z
    }
}

impl<F: Field, C: EllipticCurve<F>> Eq for ProjectiveXZEllipticCurvePoint<F, C> {}

impl<F: Field, C: EllipticCurve<F>> From<ProjectiveEllipticCurvePoint<F, C>>
    for ProjectiveXZEllipticCurvePoint<F, C>
{
    fn from(projective_point: ProjectiveEllipticCurvePoint<F, C>) -> Self {
        Self {
            x: projective_point.x().clone(),
            z: projective_point.z().clone(),
            _curve_marker: PhantomData,
        }
    }
}

impl<F: Field, C: EllipticCurve<F>> From<AffineEllipticCurvePoint<F, C>>
    for ProjectiveXZEllipticCurvePoint<F, C>
{
    fn from(affine_point: AffineEllipticCurvePoint<F, C>) -> Self {
        Self::from(ProjectiveEllipticCurvePoint::from(affine_point))
    }
}

impl<F: Field, C: EllipticCurve<F>> From<JacobianEllipticCurvePoint<F, C>>
    for ProjectiveXZEllipticCurvePoint<F, C>
{
    fn from(jacobian_point: JacobianEllipticCurvePoint<F, C>) -> Self {
        Self::from(ProjectiveEllipticCurvePoint::from(jacobian_point))
    }
}

impl<F: Field + Copy> EllipticCurvePointOps<F, MontgomeryEllipticCurve<F>>
    for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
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
