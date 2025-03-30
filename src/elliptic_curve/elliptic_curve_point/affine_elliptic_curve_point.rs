use super::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use super::projective_elliptic_curve_point::ProjectiveEllipticCurvePoint;
use super::{EllipticCurvePoint, EllipticCurvePointOps};
use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use crate::elliptic_curve::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
use crate::field::{Field, FieldValue};

#[derive(Clone)]
pub struct CoordinatesXY<F: Field> {
    x: F::Value,
    y: F::Value,
}

impl<F: Field> CoordinatesXY<F> {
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

impl<F: Field> PartialEq for CoordinatesXY<F> {
    fn eq(&self, other: &Self) -> bool {
        self.x == other.x && self.y == other.y
    }
}

impl<F: Field> Eq for CoordinatesXY<F> {}

#[derive(Clone)]
pub enum AffineEllipticCurvePoint<F: Field> {
    PointAtInfinity,
    Finite(CoordinatesXY<F>),
}

impl<F: Field> EllipticCurvePoint<F> for AffineEllipticCurvePoint<F> {
    fn is_point_at_infinity(&self) -> bool {
        matches!(self, Self::PointAtInfinity)
    }
}

impl<F: Field> PartialEq for AffineEllipticCurvePoint<F> {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::PointAtInfinity, Self::PointAtInfinity) => true,
            (Self::Finite(a), Self::Finite(b)) => a == b,
            _ => false,
        }
    }
}

impl<F: Field> Eq for AffineEllipticCurvePoint<F> {}

impl<F: Field> From<ProjectiveEllipticCurvePoint<F>> for AffineEllipticCurvePoint<F> {
    fn from(projective_point: ProjectiveEllipticCurvePoint<F>) -> Self {
        if projective_point.z().is_additive_identity() {
            Self::PointAtInfinity
        } else {
            Self::Finite(CoordinatesXY {
                x: FieldValue::div(projective_point.x(), projective_point.z())
                    .expect("division by non-zero value must yield a result"),
                y: FieldValue::div(projective_point.y(), projective_point.z())
                    .expect("division by non-zero value must yield a result"),
            })
        }
    }
}

impl<F: Field> From<JacobianEllipticCurvePoint<F>> for AffineEllipticCurvePoint<F> {
    fn from(jacobian_point: JacobianEllipticCurvePoint<F>) -> Self {
        if jacobian_point.z().is_additive_identity() {
            Self::PointAtInfinity
        } else {
            let jacobian_point_z_squared = FieldValue::mul(jacobian_point.z(), jacobian_point.z());
            let jacobian_point_z_cubed =
                FieldValue::mul(&jacobian_point_z_squared, jacobian_point.z());

            Self::Finite(CoordinatesXY {
                x: FieldValue::div(jacobian_point.x(), &jacobian_point_z_squared)
                    .expect("division by non-zero value must yield a result"),
                y: FieldValue::div(jacobian_point.y(), &jacobian_point_z_cubed)
                    .expect("division by non-zero value must yield a result"),
            })
        }
    }
}

impl<F: Field + Copy> EllipticCurvePointOps<F, ShortWeierstrassEllipticCurve<F>>
    for AffineEllipticCurvePoint<F>
where
    AffineEllipticCurvePoint<F>: Clone,
{
    fn add(&self, other: &Self, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        match (self, other) {
            (Self::PointAtInfinity, Self::PointAtInfinity) => Self::PointAtInfinity,
            (Self::PointAtInfinity, Self::Finite(_)) => other.clone(),
            (Self::Finite(_), Self::PointAtInfinity) => self.clone(),
            (Self::Finite(pc), Self::Finite(qc)) => {
                let s = if pc == qc {
                    (pc.x().mul_factor(3) * pc.x() + curve.a()) / F::Value::add(pc.y(), pc.y())
                } else {
                    F::Value::sub(qc.y(), pc.y()) / F::Value::sub(qc.x(), pc.x())
                };

                match s {
                    Some(s) => {
                        let x = F::Value::mul(&s, &s) - pc.x() - qc.x();
                        let y = F::Value::sub(pc.x(), &x) * s - pc.y();

                        Self::Finite(CoordinatesXY::new(x, y))
                    }
                    None => Self::PointAtInfinity,
                }
            }
        }
    }

    fn mul(&self, factor: u64, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        let mut r = if factor % 2 == 0 {
            Self::PointAtInfinity
        } else {
            self.clone()
        };

        let mut q = self.clone();
        let factor_msb = std::mem::size_of_val(&factor) as u32 * 8 - factor.leading_zeros();

        for i in 1..factor_msb {
            // Double
            q = q.add(&q, curve);

            if (factor & (1 << i)) != 0 {
                // and Add
                r = r.add(&q, curve);
            }
        }

        r
    }

    fn is_on_curve(&self, curve: &ShortWeierstrassEllipticCurve<F>) -> bool {
        match self {
            Self::PointAtInfinity => true,
            Self::Finite(coords) => {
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

impl<F: Field + Copy> EllipticCurvePointOps<F, WeierstrassEllipticCurve<F>>
    for AffineEllipticCurvePoint<F>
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
