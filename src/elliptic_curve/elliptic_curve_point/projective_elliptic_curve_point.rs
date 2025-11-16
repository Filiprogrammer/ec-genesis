use super::affine_elliptic_curve_point::AffineEllipticCurvePoint;
use super::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use super::{EllipticCurve, EllipticCurvePoint, EllipticCurvePointOps};
use crate::bigint::u256::U256;
use crate::elliptic_curve::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use crate::elliptic_curve::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
use crate::field::{Field, FieldValue};
use std::marker::PhantomData;

#[derive(Clone)]
pub struct ProjectiveEllipticCurvePoint<F: Field, C: EllipticCurve<F>> {
    x: F::Value,
    y: F::Value,
    z: F::Value,
    _curve_marker: PhantomData<C>,
}

impl<F: Field, C: EllipticCurve<F>> ProjectiveEllipticCurvePoint<F, C> {
    pub fn new(x: F::Value, y: F::Value, z: F::Value) -> Self {
        Self {
            x,
            y,
            z,
            _curve_marker: PhantomData,
        }
    }

    pub fn point_at_infinity() -> Self {
        Self {
            x: F::Value::additive_identity(),
            y: F::Value::multiplicative_identity(),
            z: F::Value::additive_identity(),
            _curve_marker: PhantomData,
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

impl<F: Field, C: EllipticCurve<F>> EllipticCurvePoint for ProjectiveEllipticCurvePoint<F, C> {
    fn is_point_at_infinity(&self) -> bool {
        self.z.is_additive_identity()
    }
}

impl<F: Field, C: EllipticCurve<F>> PartialEq for ProjectiveEllipticCurvePoint<F, C> {
    fn eq(&self, other: &Self) -> bool {
        F::Value::mul(&self.x, &other.y) == F::Value::mul(&other.x, &self.y)
            && F::Value::mul(&self.x, &other.z) == F::Value::mul(&other.x, &self.z)
            && F::Value::mul(&self.y, &other.z) == F::Value::mul(&other.y, &self.z)
    }
}

impl<F: Field, C: EllipticCurve<F>> Eq for ProjectiveEllipticCurvePoint<F, C> {}

impl<F: Field, C: EllipticCurve<F>> From<AffineEllipticCurvePoint<F, C>>
    for ProjectiveEllipticCurvePoint<F, C>
{
    fn from(affine_point: AffineEllipticCurvePoint<F, C>) -> Self {
        match affine_point {
            AffineEllipticCurvePoint::PointAtInfinity(_) => Self::point_at_infinity(),
            AffineEllipticCurvePoint::Finite(affine_coords, _) => Self {
                x: affine_coords.x().clone(),
                y: affine_coords.y().clone(),
                z: F::Value::multiplicative_identity(),
                _curve_marker: PhantomData,
            },
        }
    }
}

impl<F: Field, C: EllipticCurve<F>> From<JacobianEllipticCurvePoint<F, C>>
    for ProjectiveEllipticCurvePoint<F, C>
{
    fn from(jacobian_point: JacobianEllipticCurvePoint<F, C>) -> Self {
        Self::from(AffineEllipticCurvePoint::from(jacobian_point))
    }
}

impl<F: Field> From<ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>>
    for ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(
        weierstrass_point: ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
    ) -> Self {
        // Both are Weierstrass, so nothing changes
        Self {
            x: weierstrass_point.x,
            y: weierstrass_point.y,
            z: weierstrass_point.z,
            _curve_marker: PhantomData,
        }
    }
}

impl<F: Field> From<ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>>
    for ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        short_weierstrass_point: ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
    ) -> Self {
        // Both are Weierstrass, so nothing changes
        Self {
            x: short_weierstrass_point.x,
            y: short_weierstrass_point.y,
            z: short_weierstrass_point.z,
            _curve_marker: PhantomData,
        }
    }
}

impl<F: Field> From<AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>>
    for ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(
        affine_weierstrass_point: AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
    ) -> Self {
        Self::from(ProjectiveEllipticCurvePoint::<F, WeierstrassEllipticCurve<F>>::from(
            affine_weierstrass_point,
        ))
    }
}

impl<F: Field> From<AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>>
    for ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        affine_short_weierstrass_point: AffineEllipticCurvePoint<
            F,
            ShortWeierstrassEllipticCurve<F>,
        >,
    ) -> Self {
        Self::from(ProjectiveEllipticCurvePoint::<F, ShortWeierstrassEllipticCurve<F>>::from(
            affine_short_weierstrass_point,
        ))
    }
}

impl<F: Field>
    From<(
        ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        args: (
            ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from(AffineEllipticCurvePoint::<F, WeierstrassEllipticCurve<F>>::from(args))
    }
}

impl<F: Field>
    From<(
        ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(
        args: (
            ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from(AffineEllipticCurvePoint::<F, ShortWeierstrassEllipticCurve<F>>::from(args))
    }
}

impl<F: Field> EllipticCurvePointOps<F, ShortWeierstrassEllipticCurve<F>>
    for ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn add(&self, other: &Self, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        todo!()
    }

    fn mul(&self, factor: &U256, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        todo!()
    }

    fn is_on_curve(&self, curve: &ShortWeierstrassEllipticCurve<F>) -> bool {
        todo!()
    }
}

impl<F: Field> EllipticCurvePointOps<F, WeierstrassEllipticCurve<F>>
    for ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn add(&self, other: &Self, curve: &WeierstrassEllipticCurve<F>) -> Self {
        todo!()
    }

    fn mul(&self, factor: &U256, curve: &WeierstrassEllipticCurve<F>) -> Self {
        todo!()
    }

    fn is_on_curve(&self, curve: &WeierstrassEllipticCurve<F>) -> bool {
        todo!()
    }
}
