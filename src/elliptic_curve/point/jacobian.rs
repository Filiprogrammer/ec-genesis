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

/// A point in Jacobian coordinates `(X : Y : Z)`.
///
/// The affine coordinates are recovered as:
/// $x = X / Z^2$, $y = Y / Z^3$.
///
/// The point at infinity is represented by $Z = 0$.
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
        let self_z_squared = self.z.mul(&self.z);
        let self_z_cubed = self_z_squared.mul(&self.z);
        let other_z_squared = other.z.mul(&other.z);
        let other_z_cubed = other_z_squared.mul(&other.z);

        other_z_squared * &self.x == self_z_squared * &other.x
            && other_z_cubed * &self.y == self_z_cubed * &other.y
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
            x: projective_point.x().mul(projective_point.z()),
            y: projective_point.y().mul(projective_point.z()) * projective_point.z(),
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
        if self.is_point_at_infinity() {
            other.clone()
        } else if other.is_point_at_infinity() {
            self.clone()
        } else if self == other {
            short_weierstrass_double(self, curve)
        } else {
            short_weierstrass_add(self, other)
        }
    }

    fn mul(&self, factor: &U256, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        let mut r = if !factor.bit(0) {
            Self::point_at_infinity()
        } else {
            self.clone()
        };

        let mut q = self.clone();
        if let Some(factor_msb) = factor.checked_ilog2() {
            for i in 1..=factor_msb {
                // Double
                q = short_weierstrass_double(&q, curve);

                if factor.bit(i) {
                    // and Add
                    r = r.add(&q, curve);
                }
            }
        }

        r
    }

    fn is_on_curve(&self, curve: &ShortWeierstrassEllipticCurve<F>) -> bool {
        todo!()
    }
}

// EC Jacobian point doubling based on the "dbl-2007-bl" formulas
// This function seems to handle any point as input just fine. (even the point at infinity)
fn short_weierstrass_double<F: Field>(
    p: &JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
    curve: &ShortWeierstrassEllipticCurve<F>,
) -> JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>> {
    let xx = p.x().mul(p.x());
    let yy = p.y().mul(p.y());
    let yyyy = yy.mul(&yy);
    let zz = p.z().mul(p.z());
    let x_plus_yy = p.x().add(&yy);
    let s_half = x_plus_yy.mul(&x_plus_yy) - &xx - &yyyy;
    let s = s_half.add(&s_half);
    let m = xx.add(&xx) + xx + zz.mul(&zz) * curve.a();
    let t = m.mul(&m) - &s - &s;
    let y_plus_z = p.y().add(p.z());

    JacobianEllipticCurvePoint {
        x: t.clone(),
        y: m * (s - t) - yyyy.mul_factor(8),
        z: y_plus_z.mul(&y_plus_z) - yy - zz,
        _curve_marker: PhantomData,
    }
}

// EC Jacobian point addition based on the "add-2007-bl" formulas
// This function expects finite points as input.
fn short_weierstrass_add<F: Field>(
    p: &JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
    q: &JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
) -> JacobianEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>> {
    let z1z1 = p.z().mul(p.z());
    let z2z2 = q.z().mul(q.z());
    let u1 = p.x().mul(&z2z2);
    let u2 = q.x().mul(&z1z1);
    let s1 = p.y().mul(q.z()) * &z2z2;
    let s2 = q.y().mul(p.z()) * &z1z1;
    let h = u2 - &u1;
    let h_double = h.add(&h);
    let i = h_double.mul(&h_double);
    let j = h.mul(&i);
    let s2_minus_s1 = s2 - &s1;
    let r = s2_minus_s1.add(&s2_minus_s1);
    let v = u1 * i;
    let s1j = s1 * &j;
    let z1_plus_z2 = p.z().add(q.z());
    let x3 = r.mul(&r) - &j - &v - &v;
    let y3 = r * (v - &x3) - &s1j - s1j;

    JacobianEllipticCurvePoint {
        x: x3,
        y: y3,
        z: (z1_plus_z2.mul(&z1_plus_z2) - z1z1 - z2z2) * h,
        _curve_marker: PhantomData,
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
