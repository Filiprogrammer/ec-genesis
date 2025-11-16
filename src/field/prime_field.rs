use super::{DepressedCubicRoots, Field, FieldValue, SqrtResult};
use crate::bigint::u256::U256;
use crate::impl_operator;
use crate::modular_arithmetic::{
    modular_add, modular_exponentiate, modular_multiplicative_inverse, modular_multiply,
    modular_subtract,
};
use crate::polynomial::univariate_polynomial::UnivariatePolynomialRing;
use crate::primes::fermat_primality_test;
use crate::random;
use std::fmt::Display;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

#[derive(Clone, Copy)]
pub struct PrimeField<const P: U256>(());

#[derive(Clone, PartialEq, Eq)]
pub struct PrimeFieldValue<const P: U256> {
    value: U256,
}

#[derive(Debug)]
pub struct NonPrimeModulusError;

impl Display for NonPrimeModulusError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameter p: not a prime number")
    }
}

impl std::error::Error for NonPrimeModulusError {}

impl<const P: U256> PrimeField<P> {
    pub const fn new() -> Result<Self, NonPrimeModulusError> {
        if !fermat_primality_test::<P>() {
            return Err(NonPrimeModulusError);
        }

        Ok(Self(()))
    }
}

impl<const P: U256> Field for PrimeField<P> {
    type Value = PrimeFieldValue<P>;

    fn value(&self, number: impl Into<U256>) -> Self::Value {
        Self::Value {
            value: number.into() % P,
        }
    }

    fn random_value(&self) -> Self::Value {
        Self::Value {
            value: random::random_u256() % P,
        }
    }

    fn characteristic() -> U256 {
        P
    }

    fn solve_depressed_cubic(&self, a: &Self::Value, b: &Self::Value) -> DepressedCubicRoots<Self> {
        if Self::characteristic() == 2 {
            todo!("Cantor-Zassenhaus algorithm on field with characteristic 2 not yet implemented");
        }

        // Check whether the depressed cubic is square-free,
        // if it is not, remove its repeated factors, to make it square-free.
        let acube = a * a * a;
        let bsquare = b * b;
        if (acube.mul_factor(4) + bsquare.mul_factor(27)).is_additive_identity() {
            // The depressed cubic is non-square-free
            // Make it square-free, so it can be used by the Cantor-Zassenhaus algorithm.
            // TODO: Make it square-free
            todo!();
        }

        // The Cantor-Zassenhaus algorithm can now be used on the square-free cubic.
        let polynomial_ring = UnivariatePolynomialRing::new(*self);
        // f(x) = x^3 + ax + b
        let f = polynomial_ring.polynomial(vec![
            b.clone(),
            a.clone(),
            Self::Value::additive_identity(),
            Self::Value::multiplicative_identity(),
        ]);

        let mut iteration_count = 0;

        let g = loop {
            // Choose a random polynomial with degree less than 3
            let rnd_poly = polynomial_ring.random_polynomial(1, 2);

            // Determine the exponent
            let e_double = Self::Value {
                value: modular_subtract::<P>(
                    &modular_exponentiate::<P>(P, &rnd_poly.degree().try_into().unwrap()),
                    &U256::ONE,
                ),
            };
            let exponent = (e_double / Self::Value { value: 2.into() })
                .expect("div by 2 must succeed")
                .value;

            // Compute the test polynomial
            let h = rnd_poly.powmod(&exponent, &f);

            // Compute a nontrivial factor
            let g = (h - polynomial_ring.multiplicative_identity()).gcd(&f);

            // Check whether g is a nontrivial factor. If not, try again.
            if g.degree() >= 1 && g.degree() < f.degree() {
                // Found a nontrivial factor
                break g;
            }

            // TODO: This is not the most elegant solution, since it is not deterministic.
            if iteration_count >= 50 {
                // Still did not find a nontrivial factor after 50 iterations.
                // Assuming that there is none.
                return DepressedCubicRoots::None;
            }

            iteration_count += 1;
        };

        let reduced_quadratic_formula = |p: &Self::Value, q: &Self::Value| {
            let p_half = (p / Self::Value { value: 2.into() }).expect("div by 2 must succeed");
            let p_half_squared = &p_half * &p_half;
            match (p_half_squared - q).sqrt() {
                SqrtResult::None => SqrtResult::<Self>::None,
                SqrtResult::One(v) => SqrtResult::One(v - &p_half),
                SqrtResult::Two(v1, v2) => SqrtResult::Two(v1 - &p_half, v2 - &p_half),
            }
        };

        let (x1, quadratic) = match g.degree() {
            1 => {
                let x1 = Self::Value::additive_identity() - &g.coefficients()[0];
                let q = f / &g;

                (x1, q)
            }
            2 => {
                let h = f / &g;
                assert_eq!(h.degree(), 1);
                let x1 = Self::Value::additive_identity() - &h.coefficients()[0];

                (x1, g)
            }
            _ => panic!("Unexpected degree of g"),
        };

        // Find the other roots
        match reduced_quadratic_formula(&quadratic.coefficients()[1], &quadratic.coefficients()[0])
        {
            SqrtResult::None => DepressedCubicRoots::One(x1),
            SqrtResult::One(x2) => DepressedCubicRoots::Two(x1, x2),
            SqrtResult::Two(x2, x3) => DepressedCubicRoots::Three(x1, x2, x3),
        }
    }
}

impl<const P: U256> FieldValue<PrimeField<P>> for PrimeFieldValue<P> {
    fn additive_identity() -> Self {
        Self { value: U256::MIN }
    }

    fn multiplicative_identity() -> Self {
        Self { value: U256::ONE }
    }

    fn is_additive_identity(&self) -> bool {
        self.value.is_zero()
    }

    fn is_multiplicative_identity(&self) -> bool {
        self.value == 1
    }

    fn add(&self, other: &Self) -> Self {
        Self {
            value: modular_add::<P>(&self.value, &other.value),
        }
    }

    fn sub(&self, rhs: &Self) -> Self {
        Self {
            value: modular_subtract::<P>(&self.value, &rhs.value),
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            value: modular_multiply::<P>(&self.value, &other.value),
        }
    }

    fn mul_factor(&self, factor: u32) -> Self {
        Self {
            value: modular_multiply::<P>(&(U256::new([factor.into(), 0, 0, 0]) % P), &self.value),
        }
    }

    fn multiplicative_inverse(&self) -> Option<Self> {
        if self.value.is_zero() {
            return None;
        }

        Some(Self {
            value: modular_multiplicative_inverse::<P>(self.value.clone()),
        })
    }

    fn div(&self, rhs: &Self) -> Option<Self> {
        rhs.multiplicative_inverse().map(|inverse| self * inverse)
    }

    fn sqrt(&self) -> SqrtResult<PrimeField<P>> {
        match legendre::<P>(self.value.clone()) {
            1 => {
                if P & 3 != 3 {
                    todo!("Tonelli-Shanks algorithm not yet implemented");
                } else {
                    let pos_root =
                        modular_exponentiate::<P>(self.value.clone(), &((P + 1u64) >> 2));
                    let neg_root = P - &pos_root;

                    SqrtResult::Two(Self { value: pos_root }, Self { value: neg_root })
                }
            }
            0 => SqrtResult::One(Self::additive_identity()),
            _ => SqrtResult::None,
        }
    }

    fn is_square(&self) -> bool {
        legendre::<P>(self.value.clone()) >= 0
    }

    fn cbrt(&self) -> Self {
        if self.value.is_zero() {
            todo!();
        }

        // https://www.sciencedirect.com/science/article/pii/S1877050921001022
        let result = match P % 3u32 {
            0 => modular_exponentiate::<P>(self.value.clone(), &(P / 3u32)),
            2 => modular_exponentiate::<P>(self.value.clone(), &(((P / 3u32) << 1) + 1u32)),
            /*1*/ _ => todo!(),
        };

        Self { value: result }
    }
}

impl_operator!(Add, add, FieldValue::add, PrimeFieldValue<P>, PrimeFieldValue<P>, const P: U256);
impl_operator!(Sub, sub, FieldValue::sub, PrimeFieldValue<P>, PrimeFieldValue<P>, const P: U256);
impl_operator!(Mul, mul, FieldValue::mul, PrimeFieldValue<P>, PrimeFieldValue<P>, const P: U256);
impl_operator!(Div, div, FieldValue::div, PrimeFieldValue<P>, Option<PrimeFieldValue<P>>, const P: U256);

impl<const P: U256> AddAssign for PrimeFieldValue<P> {
    fn add_assign(&mut self, other: Self) {
        self.value = modular_add::<P>(&self.value, &other.value);
    }
}

impl<const P: U256> AddAssign<&Self> for PrimeFieldValue<P> {
    fn add_assign(&mut self, other: &Self) {
        self.value = modular_add::<P>(&self.value, &other.value);
    }
}

impl<const P: U256> SubAssign for PrimeFieldValue<P> {
    fn sub_assign(&mut self, other: Self) {
        self.value = modular_subtract::<P>(&self.value, &other.value);
    }
}

impl<const P: U256> SubAssign<&Self> for PrimeFieldValue<P> {
    fn sub_assign(&mut self, other: &Self) {
        self.value = modular_subtract::<P>(&self.value, &other.value);
    }
}

impl<const P: U256> Neg for PrimeFieldValue<P> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::additive_identity() - self
    }
}

/// This function expects modulus to be at least 3.
fn legendre<const P: U256>(a: U256) -> i8 {
    match modular_exponentiate::<P>(a, &((P - 1u64) >> 1)) {
        U256::ONE => 1,
        U256::MIN => 0,
        _ => -1,
    }
}
