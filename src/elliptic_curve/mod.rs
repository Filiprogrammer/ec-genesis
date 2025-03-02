use crate::field::{Field, SqrtResult};
use std::num::NonZeroU128;

pub enum NonZeroU128WithInfinity {
    Finite(NonZeroU128),
    Infinity,
}

pub trait EllipticCurve<F: Field> {
    fn add(&self, p: &EllipticCurvePoint<F>, q: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F>;
    fn mul(&self, factor: u64, p: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F>;
    fn get_y(&self, x: &F::Value) -> SqrtResult<F>;
    fn discriminant(&self) -> F::Value;
    fn is_point_on_curve(&self, p: &EllipticCurvePoint<F>) -> bool;

    // Find the total number of points on the curve.
    // On a finite field this number is within the interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
    fn order(&self) -> NonZeroU128WithInfinity;
}

#[derive(Clone)]
pub struct Coordinates<F: Field> {
    x: F::Value,
    y: F::Value,
}

impl<F: Field> Coordinates<F> {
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

impl<F: Field> PartialEq for Coordinates<F> {
    fn eq(&self, other: &Self) -> bool {
        self.x == other.x && self.y == other.y
    }
}

impl<F: Field> Eq for Coordinates<F> {}

#[derive(Clone)]
pub enum EllipticCurvePoint<F: Field> {
    PointAtInfinity,
    Finite(Coordinates<F>),
}

impl<F: Field> EllipticCurvePoint<F> {
    pub fn is_point_at_infinity(&self) -> bool {
        matches!(self, Self::PointAtInfinity)
    }
}

impl<F: Field> PartialEq for EllipticCurvePoint<F> {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::PointAtInfinity, Self::PointAtInfinity) => true,
            (Self::Finite(a), Self::Finite(b)) => a == b,
            _ => false,
        }
    }
}

impl<F: Field> Eq for EllipticCurvePoint<F> {}

pub mod montgomery_elliptic_curve;
pub mod short_weierstrass_elliptic_curve;
pub mod weierstrass_elliptic_curve;
