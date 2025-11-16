use super::elliptic_curve_point_counting::schoof;
use super::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use super::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
use super::EllipticCurve;
use crate::bigint::i512::I512;
use crate::bigint::u512::{NonZeroU512, NonZeroU512WithInfinity, U512};
use crate::field::{Field, FieldValue, SqrtResult};
use std::fmt::Display;

/// Minimum field characteristic at which the Schoof algorithm starts being used for point counting
const SCHOOF_THRESHOLD: u128 = 170000;

#[derive(Clone)]
pub struct ShortWeierstrassEllipticCurve<F: Field> {
    field: F,
    a: F::Value,
    b: F::Value,
}

#[derive(Debug)]
pub enum ShortWeierstrassEllipticCurveConstructError {
    SingularCurve,
    InvalidFieldCharacteristic,
}

impl Display for ShortWeierstrassEllipticCurveConstructError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Self::SingularCurve => write!(
                f,
                "Curve is singular: Invalid parameters a and b: The discriminant -16(4a^3 + 27b^2) must not equal 0"
            ),
            Self::InvalidFieldCharacteristic => {
                write!(f, "The General Weierstrass Form cannot be transformed to the Short Weierstrass Form on a field of characteristic 2 or 3")
            }
        }
    }
}

impl std::error::Error for ShortWeierstrassEllipticCurveConstructError {}

impl<F: Field> ShortWeierstrassEllipticCurve<F> {
    pub fn new(
        field: F,
        a: F::Value,
        b: F::Value,
    ) -> Result<Self, ShortWeierstrassEllipticCurveConstructError> {
        if F::characteristic() == 2 || F::characteristic() == 3 {
            // Transforming the General Weierstrass Form to the Short Weierstrass Form involves division by 2 and 3.
            // Thus the characteristic of the field must not be divisible by 2 or 3, since that would lead to division by zero.
            // Since the characteristic of a finite field is always prime, the only characteristics divisible by 2 or 3 are 2 or 3 themselves.
            return Err(ShortWeierstrassEllipticCurveConstructError::InvalidFieldCharacteristic);
        }

        // If the discriminant is 0, then the curve is singular. Which means that it has a cusp or self-intersection.
        if depressed_cubic_reduced_discriminant::<F>(&a, &b).is_additive_identity() {
            return Err(ShortWeierstrassEllipticCurveConstructError::SingularCurve);
        }

        Ok(Self { field, a, b })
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
}

impl<F: Field> TryFrom<WeierstrassEllipticCurve<F>> for ShortWeierstrassEllipticCurve<F> {
    type Error = ();

    fn try_from(weierstrass_curve: WeierstrassEllipticCurve<F>) -> Result<Self, Self::Error> {
        todo!();
    }
}

impl<F: Field> TryFrom<MontgomeryEllipticCurve<F>> for ShortWeierstrassEllipticCurve<F> {
    type Error = ();

    fn try_from(montgomery_curve: MontgomeryEllipticCurve<F>) -> Result<Self, Self::Error> {
        todo!();
    }
}

impl<F: Field> EllipticCurve<F> for ShortWeierstrassEllipticCurve<F> {
    fn get_y(&self, x: &F::Value) -> SqrtResult<F> {
        // sqrt(x^3 + ax + b)
        evaluate_depressed_cubic::<F>(&self.a, &self.b, x).sqrt()
    }

    fn discriminant(&self) -> F::Value {
        -depressed_cubic_reduced_discriminant::<F>(&self.a, &self.b).mul_factor(16)
    }

    fn j_invariant(&self) -> F::Value {
        let acube = F::Value::mul(&self.a, &self.a) * &self.a;
        let reduced_disc = depressed_cubic_reduced_discriminant::<F>(&self.a, &self.b);
        (acube.mul_factor(1728 * 4) / reduced_disc).expect("Curve must not be singular")
    }

    fn order(&self) -> NonZeroU512WithInfinity {
        if F::characteristic().is_zero() {
            // The field is infinite, thus there is an infinite number of points on the curve, meaning the order is infinite.
            return NonZeroU512WithInfinity::Infinity;
        }

        let order = if F::characteristic() < SCHOOF_THRESHOLD {
            // Use the naive approach on small order curves.
            count_points_naive(self).into()
        } else {
            // Use the Schoof algorithm on large order curves.
            let trace = schoof::frobenius_trace(self);
            U512::from(F::characteristic() + 1u64) - I512::from(trace)
        };

        NonZeroU512WithInfinity::Finite(NonZeroU512::new(order).expect("EC order must be positive"))
    }
}

/// 4*a^3 + 27*b^2
fn depressed_cubic_reduced_discriminant<F: Field>(a: &F::Value, b: &F::Value) -> F::Value {
    let acube = F::Value::mul(a, a) * a;
    let bsquare = F::Value::mul(b, b);
    acube.mul_factor(4) + bsquare.mul_factor(27)
}

/// x^3 + ax + b
fn evaluate_depressed_cubic<F: Field>(a: &F::Value, b: &F::Value, x: &F::Value) -> F::Value {
    F::Value::mul(x, x) * x + F::Value::mul(a, x) + b
}

// Naive point counting approach
// The return value is only 128 bits wide, since this is unsuited for large order curves anyway.
fn count_points_naive<F: Field>(curve: &ShortWeierstrassEllipticCurve<F>) -> u128 {
    let mut order = 1; // Start at 1, since this includes the point at infinity
    for x in 0..u128::try_from(F::characteristic()).unwrap() {
        let ysquare = evaluate_depressed_cubic::<F>(&curve.a, &curve.b, &curve.field.value(x));

        if ysquare.is_additive_identity() {
            order += 1;
        } else if ysquare.is_square() {
            order += 2;
        }
    }

    order
}
