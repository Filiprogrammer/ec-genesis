//! An elliptic curve point in projective coordinates but the y-coordinate is omitted.

use super::affine_elliptic_curve_point::AffineEllipticCurvePoint;
use super::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use super::projective_elliptic_curve_point::ProjectiveEllipticCurvePoint;
use super::{EllipticCurve, EllipticCurvePoint, EllipticCurvePointOps};
use crate::elliptic_curve::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use crate::elliptic_curve::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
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
        F::Value::mul(&self.x, &other.z) == F::Value::mul(&other.x, &self.z)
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

impl<F: Field> From<ProjectiveXZEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>>
    for ProjectiveXZEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(
        weierstrass_point: ProjectiveXZEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
    ) -> Self {
        // Both are Weierstrass, so nothing changes
        Self {
            x: weierstrass_point.x,
            z: weierstrass_point.z,
            _curve_marker: PhantomData,
        }
    }
}

impl<F: Field> From<ProjectiveXZEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>>
    for ProjectiveXZEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        short_weierstrass_point: ProjectiveXZEllipticCurvePoint<
            F,
            ShortWeierstrassEllipticCurve<F>,
        >,
    ) -> Self {
        // Both are Weierstrass, so nothing changes
        Self {
            x: short_weierstrass_point.x,
            z: short_weierstrass_point.z,
            _curve_marker: PhantomData,
        }
    }
}

impl<F: Field + Copy>
    From<(
        ProjectiveXZEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn from(
        (projectivexz_weierstrass_point, montgomery_curve): (
            ProjectiveXZEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        if let Some(x) = projectivexz_weierstrass_point.x / projectivexz_weierstrass_point.z {
            let alpha = F::Value::div(
                montgomery_curve.a(),
                &(F::Value::add(montgomery_curve.b(), montgomery_curve.b()) + montgomery_curve.b()),
            )
            .expect("3B must not be zero");
            let projectivexz_montgomery_point_x = (x - alpha) * montgomery_curve.b();

            Self {
                x: projectivexz_montgomery_point_x,
                z: F::Value::multiplicative_identity(),
                _curve_marker: PhantomData,
            }
        } else {
            Self::point_at_infinity()
        }
    }
}

impl<F: Field + Copy>
    From<(
        ProjectiveXZEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn from(
        (projectivexz_short_weierstrass_point, montgomery_curve): (
            ProjectiveXZEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from((
            ProjectiveXZEllipticCurvePoint::<F, WeierstrassEllipticCurve<F>>::from(
                projectivexz_short_weierstrass_point,
            ),
            montgomery_curve,
        ))
    }
}

impl<F: Field + Copy>
    From<(
        ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn from(
        (projective_weierstrass_point, montgomery_curve): (
            ProjectiveEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from((
            ProjectiveXZEllipticCurvePoint::from(projective_weierstrass_point),
            montgomery_curve,
        ))
    }
}

impl<F: Field + Copy>
    From<(
        ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn from(
        (projective_short_weierstrass_point, montgomery_curve): (
            ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from((
            ProjectiveXZEllipticCurvePoint::from(projective_short_weierstrass_point),
            montgomery_curve,
        ))
    }
}

impl<F: Field + Copy>
    From<(
        AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn from(
        (affine_weierstrass_point, montgomery_curve): (
            AffineEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from((
            ProjectiveXZEllipticCurvePoint::from(affine_weierstrass_point),
            montgomery_curve,
        ))
    }
}

impl<F: Field + Copy>
    From<(
        AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn from(
        (affine_short_weierstrass_point, montgomery_curve): (
            AffineEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from((
            ProjectiveXZEllipticCurvePoint::from(affine_short_weierstrass_point),
            montgomery_curve,
        ))
    }
}

impl<F: Field + Copy>
    From<(
        JacobianEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn from(
        (jacobian_weierstrass_point, montgomery_curve): (
            JacobianEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from((
            ProjectiveXZEllipticCurvePoint::from(jacobian_weierstrass_point),
            montgomery_curve,
        ))
    }
}

impl<F: Field + Copy>
    From<(
        JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn from(
        (jacobian_short_weierstrass_point, montgomery_curve): (
            JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from((
            ProjectiveXZEllipticCurvePoint::from(jacobian_short_weierstrass_point),
            montgomery_curve,
        ))
    }
}

impl<F: Field + Copy>
    From<(
        ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, WeierstrassEllipticCurve<F>>
{
    fn from(
        (projectivexz_montgomery_point, montgomery_curve): (
            ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        if let Some(x) = projectivexz_montgomery_point.x / projectivexz_montgomery_point.z {
            let alpha = F::Value::div(
                montgomery_curve.a(),
                &(F::Value::add(montgomery_curve.b(), montgomery_curve.b()) + montgomery_curve.b()),
            )
            .expect("3B must not be zero");
            let weierstrass_point_x =
                (x / montgomery_curve.b()).expect("B must not be zero") + alpha;

            Self {
                x: weierstrass_point_x,
                z: F::Value::multiplicative_identity(),
                _curve_marker: PhantomData,
            }
        } else {
            Self::point_at_infinity()
        }
    }
}

impl<F: Field + Copy>
    From<(
        ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
        &MontgomeryEllipticCurve<F>,
    )> for ProjectiveXZEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
{
    fn from(
        args: (
            ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        Self::from(ProjectiveXZEllipticCurvePoint::<F, WeierstrassEllipticCurve<F>>::from(args))
    }
}

impl<F: Field + Copy> EllipticCurvePointOps<F, MontgomeryEllipticCurve<F>>
    for ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn add(&self, other: &Self, curve: &MontgomeryEllipticCurve<F>) -> Self {
        if self != other {
            unimplemented!(
                "Montgomery curves do not support non-differential addition of two different points"
            )
        }

        montgomery_double(self, curve)
    }

    fn mul(&self, factor: u64, curve: &MontgomeryEllipticCurve<F>) -> Self {
        if factor == 0 {
            return Self::point_at_infinity();
        }

        let mut r0 = self.clone();
        let mut r1 = montgomery_double(self, curve);

        let factor_msb = std::mem::size_of_val(&factor) as u32 * 8 - factor.leading_zeros();

        for i in (0..(factor_msb - 1)).rev() {
            if (factor & (1 << i)) == 0 {
                r1 = montgomery_differential_add(&r1, &r0, &self.x, &self.z);
                r0 = montgomery_double(&r0, curve);
            } else {
                r0 = montgomery_differential_add(&r1, &r0, &self.x, &self.z);
                r1 = montgomery_double(&r1, curve);
            }
        }

        r0
    }

    fn is_on_curve(&self, curve: &MontgomeryEllipticCurve<F>) -> bool {
        todo!()
    }
}

fn montgomery_double<F: Field>(
    p: &ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
    curve: &MontgomeryEllipticCurve<F>,
) -> ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>> {
    // Based on https://eprint.iacr.org/2017/212.pdf (3.3 Pseudo-doubling)
    // x_double = (x + z)^2 * (x - z)^2
    // z_double = 4xz * ((x - z)^2 + ((A + 2) / 4) * 4xz)
    let v1 = F::Value::add(&p.x, &p.z);
    let v1 = F::Value::mul(&v1, &v1);
    let v2 = F::Value::sub(&p.x, &p.z);
    let v2 = F::Value::mul(&v2, &v2);
    let x = F::Value::mul(&v1, &v2);
    let v1 = v1 - &v2;
    let v3 = F::Value::mul(&curve.a_plus_2_div_4, &v1) + v2;
    let z = v1 * v3;

    ProjectiveXZEllipticCurvePoint {
        x,
        z,
        _curve_marker: PhantomData,
    }
}

fn montgomery_differential_add<F: Field>(
    lhs: &ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
    rhs: &ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
    diff_x: &F::Value,
    diff_z: &F::Value,
) -> ProjectiveXZEllipticCurvePoint<F, MontgomeryEllipticCurve<F>> {
    if diff_x.is_additive_identity() || diff_z.is_additive_identity() {
        return ProjectiveXZEllipticCurvePoint::point_at_infinity();
    }

    // Based on https://eprint.iacr.org/2017/212.pdf (3.2 Pseudo-addition)
    // x = diff_z * ((lhs.x - lhs.z) * (rhs.x + rhs.z) + (lhs.x + lhs.z) * (rhs.x - rhs.z))^2
    // z = diff_x * ((lhs.x - lhs.z) * (rhs.x + rhs.z) - (lhs.x + rhs.z) * (rhs.x - rhs.z))^2
    let v0 = F::Value::add(lhs.x(), lhs.z());
    let v1 = F::Value::sub(rhs.x(), rhs.z()) * v0;
    let v0 = F::Value::sub(lhs.x(), lhs.z());
    let v2 = F::Value::add(rhs.x(), rhs.z()) * v0;
    let v3 = F::Value::add(&v1, &v2);
    let v3 = F::Value::mul(&v3, &v3);
    let v4 = v1 - v2;
    let v4 = F::Value::mul(&v4, &v4);
    let x = v3 * diff_z;
    let z = v4 * diff_x;

    ProjectiveXZEllipticCurvePoint {
        x,
        z,
        _curve_marker: PhantomData,
    }
}
