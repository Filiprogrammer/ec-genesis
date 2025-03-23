use super::{DepressedCubicRoots, Field, FieldValue, SqrtResult};
use crate::polynomial::Polynomial;
use crate::random;
use std::fmt::Display;
use std::ops::{Add, AddAssign, Div, Mul, Sub};

#[derive(Clone, Copy)]
pub struct PrimeField<const P: u64>(());

#[derive(Clone, PartialEq, Eq)]
pub struct PrimeFieldValue<const P: u64> {
    value: u64,
}

#[derive(Debug)]
pub struct NonPrimeModulusError;

impl Display for NonPrimeModulusError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameter p: not a prime number")
    }
}

impl<const P: u64> PrimeField<P> {
    pub const fn new() -> Result<Self, NonPrimeModulusError> {
        if !fermat_primality_test::<P>() {
            return Err(NonPrimeModulusError);
        }

        Ok(Self(()))
    }
}

impl<const P: u64> Field for PrimeField<P> {
    type Value = PrimeFieldValue<P>;

    fn identity_element(&self) -> Self::Value {
        Self::Value { value: 0 }
    }

    fn value(&self, number: u64) -> Self::Value {
        Self::Value { value: number % P }
    }

    fn random_value(&self) -> Self::Value {
        Self::Value {
            value: random::random() % P,
        }
    }

    fn characteristic(&self) -> u64 {
        P
    }

    fn solve_depressed_cubic(&self, a: &Self::Value, b: &Self::Value) -> DepressedCubicRoots<Self> {
        if self.characteristic() == 2 {
            // The Cantor-Zassenhaus algorithm does not work on fields with characteristic 2.
            todo!()
        }

        // Check whether the depressed cubic is square-free,
        // if it is not, remove its repeated factors, to make it square-free.
        let acube = a * a * a;
        let bsquare = b * b;
        if (acube.mul_factor(4) + bsquare.mul_factor(27)).is_identity_element() {
            // The depressed cubic is non-square-free
            // Make it square-free, so it can be used by the Cantor-Zassenhaus algorithm.
            // TODO: Make it square-free
            todo!();
        }

        // The Cantor-Zassenhaus algorithm can now be used on the square-free cubic.
        // f(x) = x^3 + ax + b
        let f = Polynomial::new(
            *self,
            vec![
                b.clone(),
                a.clone(),
                self.identity_element(),
                Self::Value { value: 1 },
            ],
        );

        let polynomial_pow = |base: Polynomial<Self>, exponent: u64| {
            let mut result = Polynomial::new(*self, vec![Self::Value { value: 1 }]);
            let exponent_msb =
                std::mem::size_of_val(&exponent) as u32 * 8 - exponent.leading_zeros();

            for i in (0..exponent_msb).rev() {
                // Square
                result = &result * &result;

                if (exponent & (1 << i)) != 0 {
                    // Multiply
                    result = &result * &base;
                }
            }

            result
        };

        let mut iteration_count = 0;

        let g = loop {
            // Choose a random polynomial with degree less than 3
            let rnd_poly = Polynomial::random(*self, 1, 2);

            // Determine the exponent
            let e_double = Self::Value {
                value: modular_subtract::<P>(
                    modular_exponentiate::<P>(P, rnd_poly.degree() as u64),
                    1,
                ),
            };
            let exponent = (e_double / Self::Value { value: 2 })
                .expect("div by 2 must succeed")
                .value;

            // Compute the test polynomial
            let rnd_poly_pow_e = polynomial_pow(rnd_poly, exponent);
            let h = rnd_poly_pow_e % &f;

            // Compute a nontrivial factor
            let g = (h - Polynomial::new(*self, vec![Self::Value { value: 1 }])).gcd(&f);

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
            let p_half = (p / Self::Value { value: 2 }).expect("div by 2 must succeed");
            let p_half_squared = &p_half * &p_half;
            match (p_half_squared - q).sqrt() {
                SqrtResult::None => SqrtResult::<Self>::None,
                SqrtResult::One(v) => SqrtResult::One(v - &p_half),
                SqrtResult::Two(v1, v2) => SqrtResult::Two(v1 - &p_half, v2 - &p_half),
            }
        };

        let (x1, quadratic) = match g.degree() {
            1 => {
                let x1 = self.identity_element() - &g.coefficients()[0];
                let q = f / &g;

                (x1, q)
            }
            2 => {
                let h = f / &g;
                assert_eq!(h.degree(), 1);
                let x1 = self.identity_element() - &h.coefficients()[0];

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

impl<const P: u64> FieldValue<PrimeField<P>> for PrimeFieldValue<P> {
    fn is_identity_element(&self) -> bool {
        self.value == 0
    }

    fn add(&self, other: &Self) -> Self {
        Self {
            value: modular_add::<P>(self.value, other.value),
        }
    }

    fn sub(&self, rhs: &Self) -> Self {
        Self {
            value: modular_subtract::<P>(self.value, rhs.value),
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            value: modular_multiply::<P>(self.value, other.value),
        }
    }

    fn mul_factor(&self, factor: u32) -> Self {
        Self {
            value: modular_multiply::<P>(factor as u64 % P, self.value),
        }
    }

    fn multiplicative_inverse(&self) -> Option<Self> {
        if self.value == 0 {
            return None;
        }

        Some(Self {
            value: extended_euclidian_algorithm::<P>(self.value),
        })
    }

    fn div(&self, rhs: &Self) -> Option<Self> {
        if rhs.is_identity_element() {
            return None;
        }

        Some(self * rhs.multiplicative_inverse().expect("rhs must not be zero"))
    }

    fn sqrt(&self) -> SqrtResult<PrimeField<P>> {
        if (((P + 1) / 2) % 2) != 0 {
            todo!();
        }

        match legendre::<P>(self.value) {
            1 => {
                let positive_root = modular_exponentiate::<P>(self.value, (P + 1) / 4);

                SqrtResult::Two(
                    Self {
                        value: positive_root,
                    },
                    Self {
                        value: P - positive_root,
                    },
                )
            }
            0 => SqrtResult::One(Self { value: 0 }),
            _ => SqrtResult::None,
        }
    }

    fn cbrt(&self) -> Self {
        if self.value == 0 {
            todo!();
        }

        // https://www.sciencedirect.com/science/article/pii/S1877050921001022
        let result = if P % 3 == 0 {
            let exponent = P / 3;
            modular_exponentiate::<P>(self.value, exponent)
        } else if P % 3 == 2 {
            let exponent = 2 * (P / 3) + 1;
            modular_exponentiate::<P>(self.value, exponent)
        } else {
            // if P % 3 == 1
            todo!()
        };

        Self { value: result }
    }
}

macro_rules! impl_prime_field_value_operator {
    ($trait:ident, $function:ident, $output:ty) => {
        impl_prime_field_value_operator! {
            $trait, $function, $output,
            (PrimeFieldValue<P>, PrimeFieldValue<P>),
            (PrimeFieldValue<P>, &PrimeFieldValue<P>),
            (&PrimeFieldValue<P>, PrimeFieldValue<P>),
            (&PrimeFieldValue<P>, &PrimeFieldValue<P>)
        }
    };
    ($trait:ident, $function:ident, $output:ty, $( ($LHS:ty, $RHS:ty) ),+ $(,)?) => {
        $(
            impl<const P: u64> $trait<$RHS> for $LHS {
                type Output = $output;
                fn $function(self, other: $RHS) -> Self::Output {
                    FieldValue::$function(&self, &other)
                }
            }
        )+
    };
}

impl_prime_field_value_operator!(Add, add, PrimeFieldValue<P>);
impl_prime_field_value_operator!(Sub, sub, PrimeFieldValue<P>);
impl_prime_field_value_operator!(Mul, mul, PrimeFieldValue<P>);
impl_prime_field_value_operator!(Div, div, Option<PrimeFieldValue<P>>);

impl<const P: u64> AddAssign for PrimeFieldValue<P> {
    fn add_assign(&mut self, other: Self) {
        self.value = modular_add::<P>(self.value, other.value);
    }
}

macro_rules! define_modular_arithmetic_functions {
    ($type:ty, $modadd_name:ident, $modsub_name:ident, $modmul_name:ident, $eea_name:ident) => {
        #[inline(always)]
        const fn $modadd_name<const P: u64>(a: $type, b: $type) -> $type {
            let modulus = P as $type;

            // Overflow-safe alternative to if (a + b) >= modulus
            if a >= (modulus - b) {
                // a + b % modulus would overflow
                a - (modulus - b)
            } else {
                // The numbers are small enough that this does not overflow
                (a + b) % modulus
            }
        }

        #[inline(always)]
        const fn $modsub_name<const P: u64>(a: $type, b: $type) -> $type {
            let modulus = P as $type;

            if a >= b {
                // This will not underflow since b is not larger than a
                a - b
            } else {
                // Overflow-safe alternative to a + modulus - b
                modulus - (b - a)
            }
        }

        #[inline(always)]
        const fn $modmul_name<const P: u64>(a: $type, b: $type) -> $type {
            let mut result = 0;

            // Swap a and b if b is larger.
            // This can reduce the number of loop iterations in the double and add algorithm.
            // On average this provides roughly a 300+% performance boost.
            let (mut a, mut b) = if b > a { (b, a) } else { (a, b) };

            while b > 0 {
                if (b & 1) == 1 {
                    // Add
                    result = $modadd_name::<P>(result, a);
                }

                // Double
                a = $modadd_name::<P>(a, a);
                b >>= 1;
            }

            result
        }

        #[inline(always)]
        fn $eea_name<const P: u64>(value: $type) -> $type {
            let modulus = P as $type;
            let mut a = modulus;
            let mut b = value;
            let mut quotient = a / b;
            let mut remainder = a - quotient * b;
            let mut s2 = <$type>::from(1u32);
            let mut s3 = modulus - quotient;

            while remainder != <$type>::from(0u32) {
                a = b;
                b = remainder;
                quotient = a / b;
                remainder = a - quotient * b;
                let s1 = s2;
                s2 = s3;
                s3 = $modsub_name::<P>(s1, $modmul_name::<P>(quotient, s2));
            }

            if b != <$type>::from(1u32) {
                panic!("gcd({}, {}) must be 1 since p has to be prime. But the gcd is not 1, thus p is not prime", value, modulus);
            }

            s2
        }
    }
}

define_modular_arithmetic_functions!(u32, modadd_u32, modsub_u32, modmul_u32, eea_u32);
define_modular_arithmetic_functions!(u64, modadd_u64, modsub_u64, modmul_u64, eea_u64);

macro_rules! auto_integer_size_call {
    ($func_u32:ident, $func_u64:ident, $max:expr, $($arg:expr),+) => {
        if $max < u32::MAX as u64 {
            $func_u32::<$max>($($arg as u32),+) as u64
        } else {
            $func_u64::<$max>($($arg),+)
        }
    };
}

/// Calculate a + b under modulus without an overflow
/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
const fn modular_add<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modadd_u32, modadd_u64, P, a, b)
}

/// Calculate a - b under modulus without an overflow or underflow
/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
const fn modular_subtract<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modsub_u32, modsub_u64, P, a, b)
}

/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
const fn modular_multiply<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modmul_u32, modmul_u64, P, a, b)
}

#[inline(always)]
fn extended_euclidian_algorithm<const P: u64>(value: u64) -> u64 {
    auto_integer_size_call!(eea_u32, eea_u64, P, value)
}

const fn modular_exponentiate<const P: u64>(base: u64, exponent: u64) -> u64 {
    let mut result = 1;
    let exponent_msb = std::mem::size_of_val(&exponent) as u32 * 8 - exponent.leading_zeros();

    let mut i = exponent_msb;
    while i > 0 {
        i -= 1;

        // Square
        result = modular_multiply::<P>(result, result);

        if (exponent & (1 << i)) != 0 {
            // Multiply
            result = modular_multiply::<P>(result, base);
        }
    }

    result
}

const fn fermat_primality_test<const P: u64>() -> bool {
    if P < 2 {
        return false;
    }

    let mut a = 2;
    let max_a = if P > 9 { 9 } else { P };
    while a < max_a {
        if modular_exponentiate::<P>(a, P - 1) != 1 {
            return false;
        }

        a += 1;
    }

    true
}

/// This function expects modulus to be at least 3.
fn legendre<const P: u64>(a: u64) -> i8 {
    match modular_exponentiate::<P>(a, (P - 1) / 2) {
        1 => 1,
        0 => 0,
        _ => -1,
    }
}
