use super::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use super::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
use super::{EllipticCurve, NonZeroU256WithInfinity};
use crate::field::{DepressedCubicRoots, Field, FieldValue, SqrtResult};
use std::fmt::Display;

#[derive(Clone)]
pub struct MontgomeryEllipticCurve<F: Field> {
    field: F,
    a: F::Value,
    b: F::Value,
    /// Precomputed value of (A + 2) / 4 for efficiency during point doubling
    pub(crate) a_plus_2_div_4: F::Value,
}

#[derive(Debug)]
pub enum MontgomeryEllipticCurveConstructError {
    SingularCurve,
    InvalidFieldCharacteristic,
}

impl Display for MontgomeryEllipticCurveConstructError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Self::SingularCurve => write!(
                f,
                "Curve is singular: Invalid parameters A and B: A^2 must not be 4 and B must not be 0, so to satisfy the discriminant 16(A^2 - 4)B^2 not being 0."
            ),
            Self::InvalidFieldCharacteristic => {
                write!(f, "Montgomery form is not compatible with a field of characteristic 2")
            }
        }
    }
}

impl std::error::Error for MontgomeryEllipticCurveConstructError {}

impl<F: Field> MontgomeryEllipticCurve<F> {
    pub fn new(
        field: F,
        a: F::Value,
        b: F::Value,
    ) -> Result<Self, MontgomeryEllipticCurveConstructError> {
        if F::characteristic() == 2 {
            // Point doubling in Montgomery form involves division by 2*B*y.
            // When the characteristic of the field is 2, 2 becomes 0 because 2 mod 2 = 0.
            // This leads to division by zero, which is undefined.
            // Thus a field with characteristic 2 is incompatible with the Montgomery form.
            return Err(MontgomeryEllipticCurveConstructError::InvalidFieldCharacteristic);
        }

        // TODO: Unsure about characteristic 3
        if F::characteristic() == 3 {
            todo!();
        }

        if b.is_additive_identity() || F::Value::mul(&a, &a) == field.value(4) {
            return Err(MontgomeryEllipticCurveConstructError::SingularCurve);
        }

        Ok(Self::new_unchecked(field, a, b))
    }

    fn new_unchecked(field: F, a: F::Value, b: F::Value) -> Self {
        let a_plus_2_div_4 =
            ((field.value(2) + &a) / field.value(4)).expect("division by 4 must yield a result");

        Self {
            field,
            a,
            b,
            a_plus_2_div_4,
        }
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

#[derive(Debug)]
pub enum MontgomeryEllipticCurveFromWeierstrassError {
    OrderNotDivisibleBy4,
    NoValidAffine2TorsionPoint,
}

impl Display for MontgomeryEllipticCurveFromWeierstrassError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Self::OrderNotDivisibleBy4 => write!(f, "Order of the curve is not divisible by 4"),
            Self::NoValidAffine2TorsionPoint => write!(
                f,
                r#"No root of the polynomial (x^3 + ax + b) satisfies both conditions:,
                1. (3x^2 + a != 0), which is necessary for (3x^2 + a)^(-1) to exist
                2. (3x^2 + a) is a quadratic residue in the field"#
            ),
        }
    }
}

impl std::error::Error for MontgomeryEllipticCurveFromWeierstrassError {}

impl<F: Field> TryFrom<WeierstrassEllipticCurve<F>> for MontgomeryEllipticCurve<F> {
    type Error = MontgomeryEllipticCurveFromWeierstrassError;

    fn try_from(weierstrass_curve: WeierstrassEllipticCurve<F>) -> Result<Self, Self::Error> {
        todo!();
    }
}

impl<F: Field> TryFrom<ShortWeierstrassEllipticCurve<F>> for MontgomeryEllipticCurve<F> {
    type Error = MontgomeryEllipticCurveFromWeierstrassError;

    fn try_from(
        short_weierstrass_curve: ShortWeierstrassEllipticCurve<F>,
    ) -> Result<Self, Self::Error> {
        if let NonZeroU256WithInfinity::Finite(order) = short_weierstrass_curve.order() {
            // order must be divisible by 4
            if order.get() & 3u64 != 0 {
                return Err(Self::Error::OrderNotDivisibleBy4);
            }
        }

        let field = short_weierstrass_curve.field();
        let short_weierstrass_a = short_weierstrass_curve.a();
        let short_weierstrass_b = short_weierstrass_curve.b();

        let calculate_s = |x: &F::Value| {
            let quadratic_residue = F::Value::mul(x, x).mul_factor(3) + short_weierstrass_a;
            match quadratic_residue.multiplicative_inverse() {
                Some(v) => match v.sqrt() {
                    SqrtResult::Two(s1, _) => Some(s1), // Choose one result arbitrarily
                    SqrtResult::One(s) => Some(s),
                    SqrtResult::None => None,
                },
                None => None,
            }
        };

        let (x, s) = match field.solve_depressed_cubic(short_weierstrass_a, short_weierstrass_b) {
            DepressedCubicRoots::None => {
                panic!("An elliptic curve with even order must have at least one nontrivial 2-torsion point on a field with odd characteristic.")
                // A 2-torsion point on an elliptic curve is any point that, when added to itself, results in the point at infinity.
                // In the case of the short Weierstrass form, a nontrivial 2-torsion point has y = 0.
                // The trivial 2-torsion point is just the point at infinity.
            }
            DepressedCubicRoots::One(x) => calculate_s(&x)
                .map(|s| (x, s))
                .ok_or(Self::Error::NoValidAffine2TorsionPoint)?,
            DepressedCubicRoots::Two(_, _) => {
                panic!("Depressed cubic must not have exactly two roots when discriminant != 0")
            }
            DepressedCubicRoots::Three(x1, x2, x3) => [x1, x2, x3]
                .into_iter()
                .find_map(|x| calculate_s(&x).map(|s| (x, s)))
                .ok_or(Self::Error::NoValidAffine2TorsionPoint)?,
        };

        Ok(Self::new_unchecked(field, (x * &s).mul_factor(3), s))
    }
}

impl<F: Field> EllipticCurve<F> for MontgomeryEllipticCurve<F> {
    fn get_y(&self, x: &F::Value) -> SqrtResult<F> {
        todo!();
    }

    fn discriminant(&self) -> F::Value {
        let reduced_disc = F::Value::mul(&self.a, &self.a) - self.field.value(4);
        (reduced_disc * &self.b * &self.b).mul_factor(16)
    }

    fn j_invariant(&self) -> F::Value {
        let asquare = F::Value::mul(&self.a, &self.a);
        let asq_minus_3 = F::Value::sub(&asquare, &self.field.value(3));
        let t = (F::Value::mul(&asq_minus_3, &asq_minus_3) * asq_minus_3).mul_factor(256);
        (t / (asquare - self.field.value(4))).expect("Curve must not be singular")
    }

    fn order(&self) -> NonZeroU256WithInfinity {
        todo!();
    }
}
