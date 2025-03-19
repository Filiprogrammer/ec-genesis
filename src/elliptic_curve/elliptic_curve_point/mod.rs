use super::EllipticCurve;
use crate::field::Field;

pub trait EllipticCurvePoint<F: Field> {
    fn is_point_at_infinity(&self) -> bool;
}

pub trait EllipticCurvePointOps<F: Field + Copy, C: EllipticCurve<F>> {
    fn add(&self, other: &Self, curve: &C) -> Self;
    fn mul(&self, factor: u64, curve: &C) -> Self;
    fn is_on_curve(&self, curve: &C) -> bool;
}

pub mod affine_elliptic_curve_point;
pub mod jacobian_elliptic_curve_point;
pub mod montgomery_elliptic_curve_point;
pub mod projective_elliptic_curve_point;
