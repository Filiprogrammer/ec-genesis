use super::EllipticCurve;
use super::{MontgomeryEllipticCurve, ShortWeierstrassEllipticCurve};
use crate::field::{Field, FieldValue, SqrtResult};

/// An elliptic curve in General Weierstrass form: $y^2 + a_1xy + a_3y = x^3 + a_2x^2 + a_4x + a_6$
///
/// # Type Parameters
///
/// * `F` - The field over which the curve is defined
#[derive(Clone, Debug)]
pub struct WeierstrassEllipticCurve<F: Field> {
    field: F,
    a1: F::Value,
    a2: F::Value,
    a3: F::Value,
    a4: F::Value,
    a6: F::Value,
}

impl<F: Field> WeierstrassEllipticCurve<F> {
    pub fn new(
        field: F,
        a1: F::Value,
        a2: F::Value,
        a3: F::Value,
        a4: F::Value,
        a6: F::Value,
    ) -> Self {
        Self {
            field,
            a1,
            a2,
            a3,
            a4,
            a6,
        }
    }

    /// Return the field over which this curve is defined.
    pub fn field(&self) -> F {
        self.field
    }

    /// Return the coefficient $a_1$ in the General Weierstrass equation.
    pub fn a1(&self) -> &F::Value {
        &self.a1
    }

    /// Return the coefficient $a_2$ in the General Weierstrass equation.
    pub fn a2(&self) -> &F::Value {
        &self.a2
    }

    /// Return the coefficient $a_3$ in the General Weierstrass equation.
    pub fn a3(&self) -> &F::Value {
        &self.a3
    }

    /// Return the coefficient $a_4$ in the General Weierstrass equation.
    pub fn a4(&self) -> &F::Value {
        &self.a4
    }

    /// Return the coefficient $a_6$ in the General Weierstrass equation.
    pub fn a6(&self) -> &F::Value {
        &self.a6
    }
}

impl<F: Field> From<ShortWeierstrassEllipticCurve<F>> for WeierstrassEllipticCurve<F> {
    fn from(short_weierstrass_curve: ShortWeierstrassEllipticCurve<F>) -> Self {
        Self {
            field: short_weierstrass_curve.field(),
            a1: F::Value::ADDITIVE_IDENTITY,
            a2: F::Value::ADDITIVE_IDENTITY,
            a3: F::Value::ADDITIVE_IDENTITY,
            a4: short_weierstrass_curve.a().clone(),
            a6: short_weierstrass_curve.b().clone(),
        }
    }
}

impl<F: Field> From<MontgomeryEllipticCurve<F>> for WeierstrassEllipticCurve<F> {
    fn from(montgomery_curve: MontgomeryEllipticCurve<F>) -> Self {
        Self {
            field: montgomery_curve.field(),
            a1: F::Value::ADDITIVE_IDENTITY,
            a2: montgomery_curve.a().mul(montgomery_curve.b()),
            a3: F::Value::ADDITIVE_IDENTITY,
            a4: montgomery_curve.b().mul(montgomery_curve.b()),
            a6: F::Value::ADDITIVE_IDENTITY,
        }
    }
}

impl<F: Field> EllipticCurve<F> for WeierstrassEllipticCurve<F> {
    fn get_y(&self, x: &F::Value) -> SqrtResult<F> {
        todo!();
    }

    fn discriminant(&self) -> F::Value {
        // -b_2^2 * b_8 - 8b_4^3 - 27b_6^2 + 9b_2 * b_4 * b_6
        todo!();
    }

    fn j_invariant(&self) -> F::Value {
        todo!();
    }
}
