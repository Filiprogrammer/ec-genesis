use super::EllipticCurve;
use crate::bigint::u256::U256;
use crate::field::Field;

pub trait EllipticCurvePoint {
    fn is_point_at_infinity(&self) -> bool;
}

pub trait EllipticCurvePointOps<F: Field, C: EllipticCurve<F>> {
    fn add(&self, other: &Self, curve: &C) -> Self;
    fn mul(&self, factor: &U256, curve: &C) -> Self;
    fn is_on_curve(&self, curve: &C) -> bool;
}

mod affine_elliptic_curve_point;
pub use affine_elliptic_curve_point::{AffineCoordinates, AffineEllipticCurvePoint};

mod jacobian_elliptic_curve_point;
pub use jacobian_elliptic_curve_point::{
    JacobianEllipticCurvePoint, JacobianEllipticCurvePointConstructError,
};

mod projective_elliptic_curve_point;
pub use projective_elliptic_curve_point::ProjectiveEllipticCurvePoint;

mod projectivexz_elliptic_curve_point;
pub use projectivexz_elliptic_curve_point::ProjectiveXZEllipticCurvePoint;
