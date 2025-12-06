use crate::bigint::u512::NonZeroU512WithInfinity;

pub trait EllipticCurveOrder {
    // Find the total number of points on the curve.
    // On a finite field this number is within the interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
    fn order(&self) -> NonZeroU512WithInfinity;
}

mod prime_field;
mod real_field;
