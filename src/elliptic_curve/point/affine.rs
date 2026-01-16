use super::super::{
    MontgomeryEllipticCurve, ShortWeierstrassEllipticCurve, WeierstrassEllipticCurve,
};
use super::{EllipticCurve, EllipticCurvePoint, EllipticCurvePointOps};
use super::{JacobianEllipticCurvePoint, ProjectiveEllipticCurvePoint};
use crate::bigint::u256::U256;
use crate::field::{Field, FieldValue};
use std::fmt::Display;
use std::marker::PhantomData;
use std::ops::Neg;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AffineCoordinates<F: Field> {
    x: F::Value,
    y: F::Value,
}

impl<F: Field> Display for AffineCoordinates<F> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "({}, {})", self.x, self.y)
    }
}

impl<F: Field> AffineCoordinates<F> {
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

#[derive(Clone, Debug)]
pub enum AffineEllipticCurvePoint<F: Field, C: EllipticCurve<F>> {
    PointAtInfinity(PhantomData<C>),
    Finite(AffineCoordinates<F>, PhantomData<C>),
}

impl<F: Field, C: EllipticCurve<F>> Display for AffineEllipticCurvePoint<F, C> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            AffineEllipticCurvePoint::PointAtInfinity(_) => write!(f, "PointAtInfinity"),
            AffineEllipticCurvePoint::Finite(coords, _) => write!(f, "{coords}"),
        }
    }
}

impl<F: Field, C: EllipticCurve<F>> EllipticCurvePoint for AffineEllipticCurvePoint<F, C> {
    fn is_point_at_infinity(&self) -> bool {
        matches!(self, Self::PointAtInfinity(_))
    }
}

impl<F: Field, C: EllipticCurve<F>> PartialEq for AffineEllipticCurvePoint<F, C> {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::PointAtInfinity(_), Self::PointAtInfinity(_)) => true,
            (Self::Finite(a, _), Self::Finite(b, _)) => a == b,
            _ => false,
        }
    }
}

impl<F: Field, C: EllipticCurve<F>> Eq for AffineEllipticCurvePoint<F, C> {}

impl<F: Field, C: EllipticCurve<F>> From<ProjectiveEllipticCurvePoint<F, C>>
    for AffineEllipticCurvePoint<F, C>
{
    fn from(projective_point: ProjectiveEllipticCurvePoint<F, C>) -> Self {
        if projective_point.z().is_additive_identity() {
            Self::PointAtInfinity(PhantomData)
        } else {
            Self::Finite(
                AffineCoordinates {
                    x: FieldValue::div(projective_point.x(), projective_point.z())
                        .expect("division by non-zero value must yield a result"),
                    y: FieldValue::div(projective_point.y(), projective_point.z())
                        .expect("division by non-zero value must yield a result"),
                },
                PhantomData,
            )
        }
    }
}

impl<F: Field, C: EllipticCurve<F>> From<JacobianEllipticCurvePoint<F, C>>
    for AffineEllipticCurvePoint<F, C>
{
    fn from(jacobian_point: JacobianEllipticCurvePoint<F, C>) -> Self {
        if jacobian_point.z().is_additive_identity() {
            Self::PointAtInfinity(PhantomData)
        } else {
            let jacobian_point_z_squared = FieldValue::mul(jacobian_point.z(), jacobian_point.z());
            let jacobian_point_z_cubed =
                FieldValue::mul(&jacobian_point_z_squared, jacobian_point.z());

            Self::Finite(
                AffineCoordinates {
                    x: FieldValue::div(jacobian_point.x(), &jacobian_point_z_squared)
                        .expect("division by non-zero value must yield a result"),
                    y: FieldValue::div(jacobian_point.y(), &jacobian_point_z_cubed)
                        .expect("division by non-zero value must yield a result"),
                },
                PhantomData,
            )
        }
    }
}

impl<F: Field> From<AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>>
    for AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(weierstrass_point: AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>) -> Self {
        // Both are Weierstrass, so nothing changes
        match weierstrass_point {
            AffineEllipticCurvePoint::Finite(coords, _) => {
                Self::Finite(AffineCoordinates::new(coords.x, coords.y), PhantomData)
            }
            AffineEllipticCurvePoint::PointAtInfinity(_) => Self::PointAtInfinity(PhantomData),
        }
    }
}

impl<F: Field> From<AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>>
    for AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        short_weierstrass_point: AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
    ) -> Self {
        // Both are Weierstrass, so nothing changes
        match short_weierstrass_point {
            AffineEllipticCurvePoint::Finite(coords, _) => {
                Self::Finite(AffineCoordinates::new(coords.x, coords.y), PhantomData)
            }
            AffineEllipticCurvePoint::PointAtInfinity(_) => Self::PointAtInfinity(PhantomData),
        }
    }
}

impl<F: Field> From<ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>>
    for AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(
        projective_weierstrass_point: ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
    ) -> Self {
        Self::from(AffineEllipticCurvePoint::<F, WeierstrassEllipticCurve<F>>::from(
            projective_weierstrass_point,
        ))
    }
}

impl<F: Field> From<ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>>
    for AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        projective_short_weierstrass_point: ProjectiveEllipticCurvePoint<
            F,
            ShortWeierstrassEllipticCurve<F>,
        >,
    ) -> Self {
        Self::from(AffineEllipticCurvePoint::<F, ShortWeierstrassEllipticCurve<F>>::from(
            projective_short_weierstrass_point,
        ))
    }
}

impl<F: Field>
    From<(
        ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        (projective_montgomery_point, montgomery_curve): (
            ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        if let (Some(x), Some(y)) = (
            F::Value::div(projective_montgomery_point.x(), projective_montgomery_point.z()),
            F::Value::div(projective_montgomery_point.y(), projective_montgomery_point.z()),
        ) {
            let alpha = F::Value::div(
                montgomery_curve.a(),
                &(F::Value::add(montgomery_curve.b(), montgomery_curve.b()) + montgomery_curve.b()),
            )
            .expect("3B must not be zero");
            let weierstrass_point_x =
                (x / montgomery_curve.b()).expect("B must not be zero") + alpha;
            let weierstrass_point_y = (y / montgomery_curve.b()).expect("B must not be zero");

            Self::Finite(
                AffineCoordinates {
                    x: weierstrass_point_x,
                    y: weierstrass_point_y,
                },
                PhantomData,
            )
        } else {
            Self::PointAtInfinity(PhantomData)
        }
    }
}

impl<F: Field>
    From<(
        ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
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

impl<F: Field, C: EllipticCurve<F>> Neg for AffineEllipticCurvePoint<F, C> {
    type Output = Self;

    fn neg(mut self) -> Self::Output {
        if let Self::Finite(ref mut coords, _) = self {
            coords.y = -coords.y.clone();
        }
        self
    }
}

impl<F: Field> EllipticCurvePointOps<F, ShortWeierstrassEllipticCurve<F>>
    for AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
where
    Self: Clone,
{
    fn add(&self, other: &Self, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        match (self, other) {
            (Self::PointAtInfinity(_), r) | (r, Self::PointAtInfinity(_)) => r.clone(),
            (Self::Finite(pc, _), Self::Finite(qc, _)) => {
                let s = if pc == qc {
                    (pc.x().mul_factor(3) * pc.x() + curve.a()) / F::Value::add(pc.y(), pc.y())
                } else {
                    F::Value::sub(qc.y(), pc.y()) / F::Value::sub(qc.x(), pc.x())
                };

                match s {
                    Some(s) => {
                        let x = F::Value::mul(&s, &s) - pc.x() - qc.x();
                        let y = F::Value::sub(pc.x(), &x) * s - pc.y();

                        Self::Finite(AffineCoordinates::new(x, y), PhantomData)
                    }
                    None => Self::PointAtInfinity(PhantomData),
                }
            }
        }
    }

    fn mul(&self, factor: &U256, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        let mut r = if !factor.bit(0) {
            Self::PointAtInfinity(PhantomData)
        } else {
            self.clone()
        };

        let mut q = self.clone();
        if let Some(factor_msb) = factor.checked_ilog2() {
            for i in 1..=factor_msb {
                // Double
                q = q.add(&q, curve);

                if factor.bit(i) {
                    // and Add
                    r = r.add(&q, curve);
                }
            }
        }

        r
    }

    fn is_on_curve(&self, curve: &ShortWeierstrassEllipticCurve<F>) -> bool {
        match self {
            Self::PointAtInfinity(_) => true,
            Self::Finite(coords, _) => {
                let x = coords.x();
                let xcube = F::Value::mul(x, x) * x;
                let ax = F::Value::mul(curve.a(), x);
                let rhs = xcube + ax + curve.b();

                let y = coords.y();
                let lhs = F::Value::mul(y, y);

                lhs == rhs
            }
        }
    }
}

impl<F: Field> EllipticCurvePointOps<F, WeierstrassEllipticCurve<F>>
    for AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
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
