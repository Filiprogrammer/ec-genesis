use super::{UnivariatePolynomial, UnivariatePolynomialRing};
use crate::bigint::u256::U256;
use crate::field::Field;
use crate::impl_operator;
use std::fmt::Display;
use std::ops::{Add, Mul, Sub};
use std::rc::Rc;

struct UnivariatePolynomialQuotientRingData<F: Field> {
    polynomial_ring: UnivariatePolynomialRing<F>,
    modulus: UnivariatePolynomial<F>,
}

#[derive(Clone)]
pub struct UnivariatePolynomialQuotientRing<F: Field> {
    data: Rc<UnivariatePolynomialQuotientRingData<F>>,
}

#[derive(Debug)]
pub enum UnivariatePolynomialQuotientRingConstructError {
    ZeroModulus,
}

impl Display for UnivariatePolynomialQuotientRingConstructError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Self::ZeroModulus => {
                write!(f, "The modulus polynomial for a quotient ring cannot be zero.")
            }
        }
    }
}

impl std::error::Error for UnivariatePolynomialQuotientRingConstructError {}

impl<F: Field> UnivariatePolynomialQuotientRing<F> {
    pub fn new(
        polynomial_ring: UnivariatePolynomialRing<F>,
        modulus: UnivariatePolynomial<F>,
    ) -> Result<Self, UnivariatePolynomialQuotientRingConstructError> {
        if modulus.is_additive_identity() {
            return Err(UnivariatePolynomialQuotientRingConstructError::ZeroModulus);
        }

        Ok(Self {
            data: Rc::new(UnivariatePolynomialQuotientRingData {
                polynomial_ring,
                modulus,
            }),
        })
    }

    fn polynomial_ring(&self) -> &UnivariatePolynomialRing<F> {
        &self.data.polynomial_ring
    }

    fn modulus(&self) -> &UnivariatePolynomial<F> {
        &self.data.modulus
    }

    pub fn residue(&self, coefficients: Vec<F::Value>) -> UnivariatePolynomialResidue<F> {
        UnivariatePolynomialResidue {
            inner: self.polynomial_ring().polynomial(coefficients),
            quotient_ring: self.clone(),
        }
    }

    pub fn additive_identity(&self) -> UnivariatePolynomialResidue<F> {
        UnivariatePolynomialResidue {
            inner: self.polynomial_ring().additive_identity(),
            quotient_ring: self.clone(),
        }
    }

    pub fn multiplicative_identity(&self) -> UnivariatePolynomialResidue<F> {
        UnivariatePolynomialResidue {
            inner: self.polynomial_ring().multiplicative_identity(),
            quotient_ring: self.clone(),
        }
    }
}

#[derive(Clone)]
pub struct UnivariatePolynomialResidue<F: Field> {
    inner: UnivariatePolynomial<F>,
    quotient_ring: UnivariatePolynomialQuotientRing<F>,
}

impl<F: Field> UnivariatePolynomialResidue<F> {
    pub fn quotient_ring(&self) -> &UnivariatePolynomialQuotientRing<F> {
        &self.quotient_ring
    }

    pub fn is_additive_identity(&self) -> bool {
        self.inner.is_additive_identity()
    }

    pub fn is_multiplicative_identity(&self) -> bool {
        self.inner.is_multiplicative_identity()
    }

    fn sub(&self, other: &Self) -> Self {
        assert!(
            Rc::ptr_eq(&self.quotient_ring.data, &other.quotient_ring.data),
            "Cannot subtract residues from different quotient rings."
        );

        UnivariatePolynomialResidue {
            inner: &self.inner - &other.inner,
            quotient_ring: self.quotient_ring.clone(),
        }
    }

    fn mul(&self, other: &Self) -> Self {
        assert!(
            Rc::ptr_eq(&self.quotient_ring.data, &other.quotient_ring.data),
            "Cannot multiply residues from different quotient rings."
        );

        UnivariatePolynomialResidue {
            inner: (&self.inner * &other.inner) % self.quotient_ring.modulus(),
            quotient_ring: self.quotient_ring.clone(),
        }
    }

    pub fn mul_constant(&self, factor: &F::Value) -> Self {
        Self {
            inner: self.inner.mul_constant(factor),
            quotient_ring: self.quotient_ring.clone(),
        }
    }

    pub fn pow(&self, exponent: &U256) -> Self {
        Self {
            inner: self.inner.powmod(exponent, self.quotient_ring.modulus()),
            quotient_ring: self.quotient_ring.clone(),
        }
    }
}

macro_rules! impl_quotient_ring_op {
    ($trait:ident, $fn:ident) => {
        impl_quotient_ring_op!(@impl $trait, $fn, [], []);
        impl_quotient_ring_op!(@impl $trait, $fn, [], [&]);
        impl_quotient_ring_op!(@impl $trait, $fn, [&], []);
        impl_quotient_ring_op!(@impl $trait, $fn, [&], [&]);
    };

    (@impl $trait:ident, $fn:ident, [$($lhs_borrow:tt)?], [$($rhs_borrow:tt)?]) => {
        impl<F: Field> $trait<$($rhs_borrow)?UnivariatePolynomialResidue<F>>
            for $($lhs_borrow)?UnivariatePolynomialResidue<F>
        {
            type Output = UnivariatePolynomialResidue<F>;

            fn $fn(self, other: $($rhs_borrow)?UnivariatePolynomialResidue<F>) -> Self::Output {
                assert!(
                    Rc::ptr_eq(&self.quotient_ring.data, &other.quotient_ring.data),
                    "Residues must be from the same quotient ring."
                );

                UnivariatePolynomialResidue {
                    inner: ($($lhs_borrow)?self.inner).$fn($($rhs_borrow)?other.inner),
                    quotient_ring: self.quotient_ring.clone(),
                }
            }
        }
    };
}

impl_quotient_ring_op!(Add, add);
use UnivariatePolynomialResidue as UniPolyResidue;
impl_operator!(Sub, sub, UniPolyResidue::sub, UniPolyResidue<F>, UniPolyResidue<F>, F: Field);
impl_operator!(Mul, mul, UniPolyResidue::mul, UniPolyResidue<F>, UniPolyResidue<F>, F: Field);
