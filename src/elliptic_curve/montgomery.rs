use super::{EllipticCurve, EllipticCurveOrder};
use super::{ShortWeierstrassEllipticCurve, WeierstrassEllipticCurve};
use crate::bigint::u512::NonZeroU512WithInfinity;
use crate::field::{Field, FieldValue, SqrtResult};
use crate::polynomial::univariate::{FindRoots, UnivariatePolynomial, UnivariatePolynomialRing};
use std::fmt::Display;

/// An elliptic curve in Montgomery form: $By^2 = x^3 + Ax^2 + x$
///
/// Montgomery curves are particularly fast for scalar multiplication
/// using the Montgomery ladder which is resistant to side-channel attacks.
///
/// # Type Parameters
///
/// * `F` - The field over which the curve is defined
#[derive(Clone, Debug)]
pub struct MontgomeryEllipticCurve<F: Field> {
    field: F,
    a: F::Value,
    b: F::Value,
    /// Precomputed value of (A + 2) / 4 for efficiency during point doubling
    pub(crate) a_plus_2_div_4: F::Value,
}

/// Errors that can occur when constructing a Montgomery curve.
#[derive(Debug)]
pub enum MontgomeryEllipticCurveConstructError {
    /// The discriminant $16((A-4) * B^2)$ is zero, making the curve singular.
    ///
    /// A singular curve has either a cusp or a node (self-intersection) and does not qualify as an elliptic curve.
    SingularCurve,

    /// The field has characteristic 2 or 3.
    ///
    /// Doubling affine points over Montgomery curves requires division by $2By$, which becomes 0 in characteristic 2.
    /// Mapping to Short Weierstrass form requires division by 3, which becomes 0 in characteristic 3.
    /// Both cases cause division by zero, making these characteristics incompatible with Montgomery curves.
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
                write!(f, "Montgomery form is not compatible with a field of characteristic 2 or 3")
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
        if F::characteristic() == 2 || F::characteristic() == 3 {
            return Err(MontgomeryEllipticCurveConstructError::InvalidFieldCharacteristic);
        }

        if b.is_additive_identity() || a.mul(&a) == field.value(4) {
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

    /// Return the field over which this curve is defined.
    pub fn field(&self) -> F {
        self.field
    }

    /// Return the coefficient $A$ in the Montgomery curve equation $By^2 = x^3 + Ax^2 + x$.
    pub fn a(&self) -> &F::Value {
        &self.a
    }

    /// Return the coefficient $B$ in the Montgomery curve equation $By^2 = x^3 + Ax^2 + x$.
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

impl<F: Field> TryFrom<ShortWeierstrassEllipticCurve<F>> for MontgomeryEllipticCurve<F>
where
    UnivariatePolynomial<F>: FindRoots<F>,
    ShortWeierstrassEllipticCurve<F>: EllipticCurveOrder,
{
    type Error = MontgomeryEllipticCurveFromWeierstrassError;

    fn try_from(
        short_weierstrass_curve: ShortWeierstrassEllipticCurve<F>,
    ) -> Result<Self, Self::Error> {
        if let NonZeroU512WithInfinity::Finite(order) = short_weierstrass_curve.order() {
            // order must be divisible by 4
            if order.get() & 3 != 0 {
                return Err(Self::Error::OrderNotDivisibleBy4);
            }
        }

        let calculate_s = |x: &F::Value| {
            let quadratic_residue = x.mul(x).mul_factor(3) + short_weierstrass_curve.a();
            match quadratic_residue.multiplicative_inverse() {
                Some(v) => match v.sqrt() {
                    SqrtResult::Two(s, _) | SqrtResult::One(s) => Some(s),
                    SqrtResult::None => None,
                },
                None => None,
            }
        };

        let field = short_weierstrass_curve.field();
        let poly_ring = UnivariatePolynomialRing::new(field);
        let y_squared = poly_ring.polynomial(vec![
            short_weierstrass_curve.b().clone(),
            short_weierstrass_curve.a().clone(),
            field.value(0),
            field.value(1),
        ]);
        let roots = y_squared.roots();

        let (x, s) = match &roots[..] {
            [] => {
                panic!(
                    "An elliptic curve with even order must have at least one nontrivial 2-torsion point on a field with odd characteristic."
                )
                // A 2-torsion point on an elliptic curve is any point that, when added to itself, results in the point at infinity.
                // In the case of the short Weierstrass form, a nontrivial 2-torsion point has y = 0.
                // The trivial 2-torsion point is just the point at infinity.
            }
            [x] => calculate_s(x)
                .map(|s| (x, s))
                .ok_or(Self::Error::NoValidAffine2TorsionPoint)?,
            [x1, x2, x3] => [x1, x2, x3]
                .into_iter()
                .find_map(|x| calculate_s(x).map(|s| (x, s)))
                .ok_or(Self::Error::NoValidAffine2TorsionPoint)?,
            _ => panic!("Depressed cubic must not have exactly two roots when discriminant != 0"),
        };

        Ok(Self::new_unchecked(field, x.mul(&s).mul_factor(3), s))
    }
}

impl<F: Field> EllipticCurve<F> for MontgomeryEllipticCurve<F> {
    // TODO: This is untested, test this please
    fn get_y(&self, x: &F::Value) -> SqrtResult<F> {
        // y = sqrt((x^3 + Ax^2 + x) / B)
        let xsquare = x.mul(x);
        ((xsquare.mul(x) + xsquare * self.a() + x) / self.b())
            .expect("B must not be 0")
            .sqrt()
    }

    fn discriminant(&self) -> F::Value {
        let reduced_disc = self.a.mul(&self.a) - self.field.value(4);
        (reduced_disc * &self.b * &self.b).mul_factor(16)
    }

    fn j_invariant(&self) -> F::Value {
        let asquare = self.a.mul(&self.a);
        let asq_minus_3 = asquare.sub(&self.field.value(3));
        let t = (asq_minus_3.mul(&asq_minus_3) * asq_minus_3).mul_factor(256);
        (t / (asquare - self.field.value(4))).expect("Curve must not be singular")
    }
}
