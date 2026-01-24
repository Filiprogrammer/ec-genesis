use crate::field::{Field, SqrtResult};

/// Trait defining operations common to all elliptic curves.
///
/// # Type Parameters
///
/// * `F` - The field over which the curve is defined
pub trait EllipticCurve<F: Field> {
    /// Compute the y-coordinate(s) for a given x-coordinate on the elliptic curve.
    fn get_y(&self, x: &F::Value) -> SqrtResult<F>;

    /// Compute the discriminant of the curve.
    fn discriminant(&self) -> F::Value;

    /// Compute the j-invariant of the curve.
    ///
    /// Over an algebraically closed field, two elliptic curves have the same j-invariant
    /// if and only if they are isomorphic.
    fn j_invariant(&self) -> F::Value;
}

mod montgomery;
pub use montgomery::{
    MontgomeryEllipticCurve, MontgomeryEllipticCurveConstructError,
    MontgomeryEllipticCurveFromWeierstrassError,
};

mod short_weierstrass;
pub use short_weierstrass::{
    ShortWeierstrassEllipticCurve, ShortWeierstrassEllipticCurveConstructError,
};

mod weierstrass;
pub use weierstrass::WeierstrassEllipticCurve;

pub mod point;

mod point_counting;
pub use point_counting::EllipticCurveOrder;
