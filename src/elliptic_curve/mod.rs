use crate::bigint::u512::NonZeroU512WithInfinity;
use crate::field::{Field, SqrtResult};

pub trait EllipticCurve<F: Field> {
    fn get_y(&self, x: &F::Value) -> SqrtResult<F>;
    fn discriminant(&self) -> F::Value;
    fn j_invariant(&self) -> F::Value;

    // Find the total number of points on the curve.
    // On a finite field this number is within the interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
    fn order(&self) -> NonZeroU512WithInfinity;
}

pub mod elliptic_curve_point;

mod elliptic_curve_point_counting;

pub mod montgomery_elliptic_curve;
pub mod short_weierstrass_elliptic_curve;
pub mod weierstrass_elliptic_curve;
