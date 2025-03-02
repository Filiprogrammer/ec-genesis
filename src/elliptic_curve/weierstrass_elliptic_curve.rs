use super::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use super::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use super::{EllipticCurve, EllipticCurvePoint, NonZeroU128WithInfinity};
use crate::field::{Field, SqrtResult};

pub struct WeierstrassEllipticCurve<F: Field> {
    field: F,
    a: F::Value,
    b: F::Value,
    c: F::Value,
    d: F::Value,
    e: F::Value,
}

impl<F: Field + Copy> WeierstrassEllipticCurve<F> {
    pub fn new(field: F, a: F::Value, b: F::Value, c: F::Value, d: F::Value, e: F::Value) -> Self {
        Self {
            field,
            a,
            b,
            c,
            d,
            e,
        }
    }

    pub fn field(&self) -> F {
        self.field
    }

    pub fn a(&self) -> &F::Value {
        &self.a
    }

    pub fn b(&self) -> &F::Value {
        &self.b
    }

    pub fn c(&self) -> &F::Value {
        &self.c
    }

    pub fn d(&self) -> &F::Value {
        &self.d
    }

    pub fn e(&self) -> &F::Value {
        &self.e
    }
}

impl<F: Field> From<ShortWeierstrassEllipticCurve<F>> for WeierstrassEllipticCurve<F> {
    fn from(short_weierstrass_curve: ShortWeierstrassEllipticCurve<F>) -> Self {
        todo!();
    }
}

impl<F: Field> From<MontgomeryEllipticCurve<F>> for WeierstrassEllipticCurve<F> {
    fn from(montgomery_curve: MontgomeryEllipticCurve<F>) -> Self {
        todo!();
    }
}

impl<F: Field> EllipticCurve<F> for WeierstrassEllipticCurve<F>
where
    EllipticCurvePoint<F>: Clone,
{
    fn add(&self, p: &EllipticCurvePoint<F>, q: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        todo!();
    }

    fn mul(&self, factor: u64, p: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F> {
        todo!();
    }

    fn get_y(&self, x: &F::Value) -> SqrtResult<F> {
        todo!();
    }

    fn discriminant(&self) -> F::Value {
        // -b_2^2 * b_8 - 8b_4^3 - 27b_6^2 + 9b_2 * b_4 * b_6
        todo!();
    }

    fn is_point_on_curve(&self, p: &EllipticCurvePoint<F>) -> bool {
        todo!();
    }

    fn order(&self) -> NonZeroU128WithInfinity {
        todo!();
    }
}
