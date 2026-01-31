use super::EllipticCurve;
use super::{MontgomeryEllipticCurve, WeierstrassEllipticCurve};
use crate::field::{Field, FieldValue, SqrtResult};
use std::fmt::Display;

/// An elliptic curve in Short Weierstrass form: $y^2 = x^3 + ax + b$
///
/// # Type Parameters
///
/// * `F` - The field over which the curve is defined
#[derive(Clone, Debug)]
pub struct ShortWeierstrassEllipticCurve<F: Field> {
    field: F,
    a: F::Value,
    b: F::Value,
}

/// Errors that can occur when constructing a Short Weierstrass curve.
#[derive(Debug)]
pub enum ShortWeierstrassEllipticCurveConstructError {
    /// The discriminant $-16(4a^3 + 27b^2)$ is zero, making the curve singular.
    ///
    /// A singular curve has either a cusp or a node (self-intersection) and does not qualify as an elliptic curve.
    SingularCurve,

    /// The field has characteristic 2 or 3.
    ///
    /// Transforming the General Weierstrass Form to the Short Weierstrass Form involves division by 2 and 3.
    /// Thus the characteristic of the field must not be divisible by 2 or 3, since that would lead to division by zero.
    /// Since the characteristic of a finite field is always prime, the only characteristics divisible by 2 or 3 are 2 or 3 themselves.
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
                write!(
                    f,
                    "The General Weierstrass Form cannot be transformed to the Short Weierstrass Form on a field of characteristic 2 or 3"
                )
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
            return Err(ShortWeierstrassEllipticCurveConstructError::InvalidFieldCharacteristic);
        }

        // If the discriminant is 0, then the curve is singular.
        if depressed_cubic_reduced_discriminant::<F>(&a, &b).is_additive_identity() {
            return Err(ShortWeierstrassEllipticCurveConstructError::SingularCurve);
        }

        Ok(Self { field, a, b })
    }

    /// Return the field over which this curve is defined.
    pub fn field(&self) -> F {
        self.field
    }

    /// Return the coefficient $a$ in the Short Weierstrass equation $y^2 = x^3 + ax + b$.
    pub fn a(&self) -> &F::Value {
        &self.a
    }

    /// Return the coefficient $b$ in the Short Weierstrass equation $y^2 = x^3 + ax + b$.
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

impl<F: Field> From<MontgomeryEllipticCurve<F>> for ShortWeierstrassEllipticCurve<F> {
    fn from(montgomery_curve: MontgomeryEllipticCurve<F>) -> Self {
        let (ma, mb) = (montgomery_curve.a(), montgomery_curve.b());
        let (masquare, mbsquare) = (ma.mul(ma), mb.mul(mb));
        let (macubed, mbcubed) = (masquare.mul(ma), mbsquare.mul(mb));
        let field = montgomery_curve.field();

        Self {
            field,
            a: ((field.value(3) - &masquare) / mbsquare.mul_factor(3))
                .expect("division by 3B^2 must yield a result"),
            b: ((macubed.mul_factor(2) - ma.mul_factor(9)) / (mbcubed.mul_factor(27)))
                .expect("division by 27B^3 must yield a result"),
        }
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
        let acube = self.a.mul(&self.a) * &self.a;
        let reduced_disc = depressed_cubic_reduced_discriminant::<F>(&self.a, &self.b);
        (acube.mul_factor(1728 * 4) / reduced_disc).expect("Curve must not be singular")
    }
}

/// 4*a^3 + 27*b^2
fn depressed_cubic_reduced_discriminant<F: Field>(a: &F::Value, b: &F::Value) -> F::Value {
    let acube = a.mul(a) * a;
    let bsquare = b.mul(b);
    acube.mul_factor(4) + bsquare.mul_factor(27)
}

/// x^3 + ax + b
fn evaluate_depressed_cubic<F: Field>(a: &F::Value, b: &F::Value, x: &F::Value) -> F::Value {
    x.mul(x) * x + a.mul(x) + b
}
