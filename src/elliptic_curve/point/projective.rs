use super::super::{
    MontgomeryEllipticCurve, ShortWeierstrassEllipticCurve, WeierstrassEllipticCurve,
};
use super::{AffineEllipticCurvePoint, JacobianEllipticCurvePoint};
use super::{EllipticCurve, EllipticCurvePoint, EllipticCurvePointOps};
use crate::bigint::u256::U256;
use crate::field::{Field, FieldValue};
use std::fmt::Display;
use std::marker::PhantomData;
use std::ops::Neg;

/// A point in Projective coordinates `(X : Y : Z)`.
///
/// The affine coordinates are recovered as:
/// $x = X / Z$, $y = Y / Z$.
///
/// The point at infinity is represented by $X = 0$ and $Z = 0$.
#[derive(Clone, Debug, Eq)]
pub struct ProjectiveEllipticCurvePoint<F: Field, C: EllipticCurve<F>> {
    x: F::Value,
    y: F::Value,
    z: F::Value,
    _curve_marker: PhantomData<C>,
}

impl<F: Field, C: EllipticCurve<F>> Display for ProjectiveEllipticCurvePoint<F, C> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "({} : {} : {})", self.x, self.y, self.z)
    }
}

#[derive(Debug)]
pub struct ProjectiveEllipticCurvePointConstructError;

impl Display for ProjectiveEllipticCurvePointConstructError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid Projective point (0 : 0 : 0)")
    }
}

impl std::error::Error for ProjectiveEllipticCurvePointConstructError {}

impl<F: Field, C: EllipticCurve<F>> ProjectiveEllipticCurvePoint<F, C> {
    pub fn new(
        x: F::Value,
        y: F::Value,
        z: F::Value,
    ) -> Result<Self, ProjectiveEllipticCurvePointConstructError> {
        // Enforcing this ensures that the PartialEq implementation is always valid.
        if x.is_additive_identity() && y.is_additive_identity() && z.is_additive_identity() {
            return Err(ProjectiveEllipticCurvePointConstructError);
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
            x: F::Value::ADDITIVE_IDENTITY,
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

impl<F: Field, C: EllipticCurve<F>> EllipticCurvePoint for ProjectiveEllipticCurvePoint<F, C> {
    fn is_point_at_infinity(&self) -> bool {
        self.z.is_additive_identity()
    }
}

impl<F: Field, C: EllipticCurve<F>> PartialEq for ProjectiveEllipticCurvePoint<F, C> {
    fn eq(&self, other: &Self) -> bool {
        self.x.mul(&other.y) == other.x.mul(&self.y)
            && self.x.mul(&other.z) == other.x.mul(&self.z)
            && self.y.mul(&other.z) == other.y.mul(&self.z)
    }
}

impl<F: Field, C: EllipticCurve<F>> From<AffineEllipticCurvePoint<F, C>>
    for ProjectiveEllipticCurvePoint<F, C>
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
        (projective_montgomery_point, montgomery_curve): (
            ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>,
            &MontgomeryEllipticCurve<F>,
        ),
    ) -> Self {
        let (mx, mz) = (projective_montgomery_point.x, projective_montgomery_point.z);

        Self {
            x: mx.mul_factor(3) + mz.mul(montgomery_curve.a()),
            y: projective_montgomery_point.y.mul_factor(3),
            z: mz * montgomery_curve.b().mul_factor(3),
            _curve_marker: PhantomData,
        }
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
        Self::from(ProjectiveEllipticCurvePoint::<F, WeierstrassEllipticCurve<F>>::from(args))
    }
}

impl<F: Field, C: EllipticCurve<F>> Neg for ProjectiveEllipticCurvePoint<F, C> {
    type Output = Self;

    fn neg(mut self) -> Self::Output {
        self.y = -self.y;
        self
    }
}

impl<F: Field> EllipticCurvePointOps<F, ShortWeierstrassEllipticCurve<F>>
    for ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>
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
                if !q.is_point_at_infinity() {
                    q = short_weierstrass_double(&q, curve);
                }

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

// EC Projective point doubling based on the "dbl-2007-bl" formulas
// This function expects a finite point as input.
fn short_weierstrass_double<F: Field>(
    p: &ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
    curve: &ShortWeierstrassEllipticCurve<F>,
) -> ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>> {
    let xx = p.x().mul(p.x());
    let zz = p.z().mul(p.z());
    let w = zz * curve.a() + &xx + &xx + &xx;
    let s = p.y().add(p.y()) * p.z();
    let ss = s.mul(&s);
    let sss = ss * &s;
    let r = s.mul(p.y());
    let rr = r.mul(&r);
    let x_plus_r = r + p.x();
    let b = x_plus_r.mul(&x_plus_r) - xx - &rr;
    let h = w.mul(&w) - &b - &b;

    ProjectiveEllipticCurvePoint {
        x: s * &h,
        y: w * (b - h) - &rr - rr,
        z: sss,
        _curve_marker: PhantomData,
    }
}

// EC Projective point addition based on the "add-1998-cmo-2" formulas
// This function expects finite points as input.
fn short_weierstrass_add<F: Field>(
    p: &ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
    q: &ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>>,
) -> ProjectiveEllipticCurvePoint<F, ShortWeierstrassEllipticCurve<F>> {
    let y1z2 = p.y().mul(q.z());
    let x1z2 = p.x().mul(q.z());
    let z1z2 = p.z().mul(q.z());
    let u = q.y().mul(p.z()) - &y1z2;
    let uu = u.mul(&u);
    let v = q.x().mul(p.z()) - &x1z2;
    let vv = v.mul(&v);
    let r = x1z2 * &vv;
    let vvv = vv * &v;
    let a = uu * &z1z2 - &vvv - &r - &r;

    ProjectiveEllipticCurvePoint {
        x: v * &a,
        y: u * (r - a) - y1z2 * &vvv,
        z: vvv * z1z2,
        _curve_marker: PhantomData,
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

impl<F: Field> EllipticCurvePointOps<F, MontgomeryEllipticCurve<F>>
    for ProjectiveEllipticCurvePoint<F, MontgomeryEllipticCurve<F>>
{
    fn add(&self, other: &Self, curve: &MontgomeryEllipticCurve<F>) -> Self {
        todo!()
    }

    fn mul(&self, factor: &U256, curve: &MontgomeryEllipticCurve<F>) -> Self {
        todo!()
    }

    fn is_on_curve(&self, curve: &MontgomeryEllipticCurve<F>) -> bool {
        todo!()
    }
}
