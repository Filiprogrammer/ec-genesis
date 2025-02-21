use crate::field::{Field, FieldValue};

pub trait EllipticCurve<F: Field> {
    fn add(&self, p: &EllipticCurvePoint<F>, q: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F>;
    fn mul(&self, factor: u64, p: &EllipticCurvePoint<F>) -> EllipticCurvePoint<F>;
    fn get_y(&self, x: &F::Value) -> Option<(F::Value, F::Value)>;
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
        (self.x.equals(&other.x)) && (self.y.equals(&other.y))
    }
}

impl<F: Field> Eq for Coordinates<F> {}

pub struct EllipticCurvePoint<F: Field> {
    coords: Option<Coordinates<F>>,
}

impl<F: Field> EllipticCurvePoint<F> {
    pub fn new(coords: Option<Coordinates<F>>) -> Self {
        Self { coords }
    }

    pub fn is_point_at_infinity(&self) -> bool {
        self.coords.is_none()
    }

    pub fn coords(&self) -> Option<&Coordinates<F>> {
        self.coords.as_ref()
    }
}

impl<F: Field> PartialEq for EllipticCurvePoint<F> {
    fn eq(&self, other: &Self) -> bool {
        match (self.coords.as_ref(), other.coords.as_ref()) {
            (None, None) => true,
            (Some(a), Some(b)) => a == b,
            _ => false,
        }
    }
}

impl<F: Field> Eq for EllipticCurvePoint<F> {}

impl<F: Field> Clone for EllipticCurvePoint<F>
where
    Coordinates<F>: Clone,
{
    fn clone(&self) -> Self {
        Self {
            coords: self.coords.as_ref().cloned(),
        }
    }
}

pub mod montgomery_elliptic_curve;
pub mod short_weierstrass_elliptic_curve;
pub mod weierstrass_elliptic_curve;
