use super::super::{
    MontgomeryEllipticCurve, ShortWeierstrassEllipticCurve, WeierstrassEllipticCurve,
};
use super::{AffineEllipticCurvePoint, ProjectiveEllipticCurvePoint};
use super::{EllipticCurve, EllipticCurvePoint, EllipticCurvePointOps};
use crate::bigint::u256::U256;
use crate::field::{Field, FieldValue};
use std::fmt::Display;
use std::marker::PhantomData;
use std::ops::Neg;

#[derive(Clone, Debug, Eq)]
pub struct JacobianEllipticCurvePoint<F: Field, C: EllipticCurve<F>> {
    x: F::Value,
    y: F::Value,
    z: F::Value,
    _curve_marker: PhantomData<C>,
}

impl<F: Field, C: EllipticCurve<F>> Display for JacobianEllipticCurvePoint<F, C> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "({} : {} : {})", self.x, self.y, self.z)
    }
}

#[derive(Debug)]
pub struct JacobianEllipticCurvePointConstructError;

impl Display for JacobianEllipticCurvePointConstructError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid Jacobian point (0 : 0 : 0)")
    }
}

impl std::error::Error for JacobianEllipticCurvePointConstructError {}

impl<F: Field, C: EllipticCurve<F>> JacobianEllipticCurvePoint<F, C> {
    pub fn new(
        x: F::Value,
        y: F::Value,
        z: F::Value,
    ) -> Result<Self, JacobianEllipticCurvePointConstructError> {
        // Enforcing this ensures that the PartialEq implementation is always valid.
        if x.is_additive_identity() && y.is_additive_identity() && z.is_additive_identity() {
            return Err(JacobianEllipticCurvePointConstructError);
        }

        Ok(Self {
            x,
            y,
            z,
            _curve_marker: PhantomData,
        })
    }

    pub fn point_at_infinity() -> Self {
        Self {
            x: F::Value::MULTIPLICATIVE_IDENTITY,
            y: F::Value::MULTIPLICATIVE_IDENTITY,
            z: F::Value::ADDITIVE_IDENTITY,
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

impl<F: Field, C: EllipticCurve<F>> EllipticCurvePoint for JacobianEllipticCurvePoint<F, C> {
    fn is_point_at_infinity(&self) -> bool {
        self.z.is_additive_identity()
    }
}

impl<F: Field, C: EllipticCurve<F>> PartialEq for JacobianEllipticCurvePoint<F, C> {
    fn eq(&self, other: &Self) -> bool {
        let self_z_squared = F::Value::mul(&self.z, &self.z);
        let self_z_cubed = F::Value::mul(&self_z_squared, &self.z);
        let other_z_squared = F::Value::mul(&other.z, &other.z);
        let other_z_cubed = F::Value::mul(&other_z_squared, &other.z);

        F::Value::mul(&self.x, &other_z_squared) == F::Value::mul(&other.x, &self_z_squared)
            && F::Value::mul(&self.y, &other_z_cubed) == F::Value::mul(&other.y, &self_z_cubed)
    }
}

impl<F: Field, C: EllipticCurve<F>> From<AffineEllipticCurvePoint<F, C>>
    for JacobianEllipticCurvePoint<F, C>
{
    fn from(affine_point: AffineEllipticCurvePoint<F, C>) -> Self {
        match affine_point {
            AffineEllipticCurvePoint::PointAtInfinity(_) => Self::point_at_infinity(),
            AffineEllipticCurvePoint::Finite(affine_coords, _) => Self {
                x: affine_coords.x().clone(),
                y: affine_coords.y().clone(),
                z: F::Value::MULTIPLICATIVE_IDENTITY,
                _curve_marker: PhantomData,
            },
        }
    }
}

impl<F: Field, C: EllipticCurve<F>> From<ProjectiveEllipticCurvePoint<F, C>>
    for JacobianEllipticCurvePoint<F, C>
{
    fn from(projective_point: ProjectiveEllipticCurvePoint<F, C>) -> Self {
        if projective_point.z().is_additive_identity() {
            return Self::point_at_infinity();
        }

        Self {
            x: FieldValue::mul(projective_point.x(), projective_point.z()),
            y: FieldValue::mul(projective_point.y(), projective_point.z()) * projective_point.z(),
            z: projective_point.z().clone(),
            _curve_marker: PhantomData,
        }
    }
}

impl<F: Field> From<JacobianEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>>
    for JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(weierstrass_point: JacobianEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>) -> Self {
        // Both are Weierstrass, so nothing changes
        Self {
            x: weierstrass_point.x,
            y: weierstrass_point.y,
            z: weierstrass_point.z,
            _curve_marker: PhantomData,
        }
    }
}

impl<F: Field> From<JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>>
    for JacobianEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        short_weierstrass_point: JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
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

impl<F: Field> From<ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>>
    for JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(
        projective_weierstrass_point: ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
    ) -> Self {
        Self::from(JacobianEllipticCurvePoint::<F, WeierstrassEllipticCurve<F>>::from(
            projective_weierstrass_point,
        ))
    }
}

impl<F: Field> From<ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>>
    for JacobianEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        projective_short_weierstrass_point: ProjectiveEllipticCurvePoint<
            F,
            ShortWeierstrassEllipticCurve<F>,
        >,
    ) -> Self {
        Self::from(JacobianEllipticCurvePoint::<F, ShortWeierstrassEllipticCurve<F>>::from(
            projective_short_weierstrass_point,
        ))
    }
}

impl<F: Field>
    From<(
        ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for JacobianEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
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
    )> for JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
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

impl<F: Field, C: EllipticCurve<F>> Neg for JacobianEllipticCurvePoint<F, C> {
    type Output = Self;

    fn neg(mut self) -> Self::Output {
        self.y = -self.y;
        self
    }
}

impl<F: Field> EllipticCurvePointOps<F, ShortWeierstrassEllipticCurve<F>>
    for JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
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
    for JacobianEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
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
