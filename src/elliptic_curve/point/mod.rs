use super::EllipticCurve;
use crate::bigint::u256::U256;
use crate::field::Field;
use std::ops::Neg;

pub trait EllipticCurvePoint {
    fn is_point_at_infinity(&self) -> bool;
}

pub trait EllipticCurvePointOps<F: Field, C: EllipticCurve<F>>: Neg {
    fn add(&self, other: &Self, curve: &C) -> Self;
    fn mul(&self, factor: &U256, curve: &C) -> Self;
    fn is_on_curve(&self, curve: &C) -> bool;
}

mod affine;
pub use affine::{AffineCoordinates, AffineEllipticCurvePoint};

mod jacobian;
pub use jacobian::{JacobianEllipticCurvePoint, JacobianEllipticCurvePointConstructError};

mod projective;
pub use projective::{ProjectiveEllipticCurvePoint, ProjectiveEllipticCurvePointConstructError};

mod projectivexz;
pub use projectivexz::ProjectiveXZEllipticCurvePoint;
