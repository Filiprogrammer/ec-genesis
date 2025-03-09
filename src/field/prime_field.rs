use super::{DepressedCubicRoots, Field, FieldValue, SqrtResult};
use crate::polynomial::Polynomial;
use crate::random;
use std::fmt::Display;
use std::ops::{Add, BitAnd, Div, Mul, Rem, ShrAssign, Sub};

// Workaround until feature(trait_alias) gets stabilized
macro_rules! define_trait_with_impl {
    ($name:ident, $($bounds:tt)+) => {
        trait $name: $($bounds)+ {}
        impl<T: $($bounds)+> $name for T {}
    };
}

define_trait_with_impl!(
    Integer,
    Add<Output = Self>
        + BitAnd<Output = Self>
        + Div<Output = Self>
        + From<u8>
        + Mul<Output = Self>
        + PartialOrd
        + Rem<Output = Self>
        + ShrAssign<u8>
        + Sub<Output = Self>
);

#[derive(Clone, Copy)]
pub struct PrimeField<const P: u64>(());

#[derive(Clone, PartialEq, Eq)]
pub struct PrimeFieldValue<const P: u64> {
    value: u64,
}

impl<const P: u64> From<u64> for PrimeFieldValue<P> {
    fn from(number: u64) -> Self {
        Self { value: number % P }
    }
}

#[derive(Debug)]
pub struct NonPrimeModulusError;

impl Display for NonPrimeModulusError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Invalid parameter p: not a prime number")
    }
}

impl<const P: u64> PrimeField<P> {
    pub fn new() -> Result<Self, NonPrimeModulusError> {
        if !fermat_primality_test(P) {
            return Err(NonPrimeModulusError);
        }

        Ok(Self(()))
    }
}

macro_rules! auto_integer_size_call {
    ($func:ident, $max:expr, $($arg:expr),+) => {
        if $max < u32::MAX.into() {
            $func($($arg as u32),+, $max as u32).into()
        } else {
            $func($($arg as u64),+, $max as u64).into()
        }
    };
}

impl<const P: u64> Field for PrimeField<P> {
    type Value = PrimeFieldValue<P>;

    fn identity_element(&self) -> Self::Value {
        Self::Value { value: 0 }
    }

    fn characteristic(&self) -> u64 {
        P
    }

    fn add(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: auto_integer_size_call!(modular_add, P, lhs.value, rhs.value),
        }
    }

    fn sub(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: auto_integer_size_call!(modular_subtract, P, lhs.value, rhs.value),
        }
    }

    fn mul(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: auto_integer_size_call!(modular_multiply, P, lhs.value, rhs.value),
        }
    }

    fn mul_factor(&self, factor: u32, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: auto_integer_size_call!(modular_multiply, P, factor as u64 % P, n.value),
        }
    }

    fn multiplicative_inverse(&self, n: &Self::Value) -> Option<Self::Value> {
        if n.value == 0 {
            return None;
        }

        #[inline(always)]
        fn extended_euclidian_algorithm<T: Integer + Copy + Display>(value: T, modulus: T) -> T {
            let mut a = modulus;
            let mut b = value;
            let mut quotient = a / b;
            let mut remainder = a - quotient * b;
            let mut s2 = T::from(1);
            let mut s3 = modulus - quotient;

            while remainder != T::from(0) {
                a = b;
                b = remainder;
                quotient = a / b;
                remainder = a - quotient * b;
                let s1 = s2;
                s2 = s3;
                s3 = modular_subtract(s1, modular_multiply(quotient, s2, modulus), modulus);
            }

            if b != T::from(1) {
                panic!("gcd({}, {}) must be 1 since p has to be prime. But the gcd is not 1, thus p is not prime", value, modulus);
            }

            s2
        }

        Some(Self::Value {
            value: auto_integer_size_call!(extended_euclidian_algorithm, P, n.value),
        })
    }

    fn div(&self, lhs: &Self::Value, rhs: &Self::Value) -> Option<Self::Value> {
        if rhs.is_identity_element() {
            return None;
        }

        Some(self.mul(lhs, &self.multiplicative_inverse(rhs).expect("rhs must not be zero")))
    }

    fn sqrt(&self, n: &Self::Value) -> SqrtResult<Self> {
        if (((P + 1) / 2) % 2) != 0 {
            todo!();
        }

        match legendre(n.value, P) {
            1 => {
                let positive_root = modular_exponentiate(n.value, (P + 1) / 4, P);

                SqrtResult::Two(
                    Self::Value {
                        value: positive_root,
                    },
                    Self::Value {
                        value: P - positive_root,
                    },
                )
            }
            0 => SqrtResult::One(Self::Value { value: 0 }),
            _ => SqrtResult::None,
        }
    }

    fn cbrt(&self, n: &Self::Value) -> Self::Value {
        if n.value == 0 {
            todo!();
        }

        // https://pdf.sciencedirectassets.com/280203/1-s2.0-S1877050921X00026/1-s2.0-S1877050921001022/main.pdf?X-Amz-Security-Token=IQoJb3JpZ2luX2VjEFcaCXVzLWVhc3QtMSJIMEYCIQC3PbylJIVe1jODKVx6xN2AsEyc9jfGrcnVYD9a3EURqgIhAP9IuZmi18y7TeCx9fDSCCI6n5pQ4TJw6bsWHtQWh3n5KrwFCJD%2F%2F%2F%2F%2F%2F%2F%2F%2F%2FwEQBRoMMDU5MDAzNTQ2ODY1IgxCszhXGl3HLZIng8cqkAV6E8BklkkpOGyrRIF5gNMk8%2FD1YF381G%2FBdYaTAppo4Z02AfPBnqPb357rD44qAsOUGtzrDWeF0W%2BLpWTqbLmBzXDeFsYJIhRU1E1YIH0UZnAr2dTUE2HVe8CGRVLpktb0WP0xjExL7fYFO95MctsJQtqdTKK7Q1vthfjL6kryBXbkePwr142JAosbUPbSszLW0obtYfvqbNVZPSjUkGtsrsFR1FFeXgG5%2BmsZ6FAiQjc4WdN5nBdk0KuLnyRvVP4cwcQOJ5hgzkLxsIXknKama33pRoRKzAJ1zuySVbAu83QlHnRrWNj%2Bey%2Bz8kLDfBPiq%2F5qyLdPwmGuQ8P1cx2%2F0VXrDVjqK%2FoP0SVk248b1fNiQXOXLmTkBu%2BCJtB2FKnMqhDSmJCrWTLjh21ZzqGQafmWXQMXOhv7uvbLPZPDouIQZLg3U0N9zTZp8xIcRjm70yDCRJO5RsqLgNPvNV9%2FZ6YuScUwnzpOPmYXtyU0nZAiYDV32x8173NLMUm1fro9EO1Ag%2FI6oWjxENJfriRU8bCm%2BUI8%2B1SYy44E4iBKeUfrNy5sqbPHloWLrlwyn1dm2XRHVwCsXUlP4fw%2FqKrI0482VzwCT3IY5ZgLABP7txMIxJR9GQPRbCehDc%2FRYsO%2B3mm5gwMhobpHgEmT%2FnzX%2FAc17cM8Nw0cJP5xJfTle4jaJQdqTqQd1muEpxDghnzjQXKo5zRJOEx1PJvD4KPofkGIlTGvBGSQO6iL9v22Ml1VJdmhv4QwheY5hoaYJmiE1h9INA1du1qHGd00CU974D02%2FXC21dK5fAWHEb13DmDu6W8nAvwqpE5qm2wo2jumzM99ztCvTNfppDllSl5iOtM5QNjn1UMTN30XXo3LGzDIloe%2BBjqwATusclbPF5o4yLk8OQuqg3wmIRrQnfZ%2FTLPD4lpXxIri0SVPmt%2BS%2FQumQRZyBtnJDq%2BCuBnsoRaOdcXVvf48IZ4LZhQ14yqO3fLmkYbZ867P4cGIVZYkO7T3aoUozFUiCaOMij50gHBBU6TCoJ%2B8J57M6QdvNftgI5iSHorgZw0pvGvmWGkqY%2BBJK5vjcbme6%2B0HHReIPg1ioz0ECnUV7ZUm3KzvBAA2r6erfooUy1cJ&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Date=20250228T145807Z&X-Amz-SignedHeaders=host&X-Amz-Expires=300&X-Amz-Credential=ASIAQ3PHCVTYV45K4XRY%2F20250228%2Fus-east-1%2Fs3%2Faws4_request&X-Amz-Signature=c27c6e9a5971998c6b9de0bfec810d9a589dd5c292da00f853932326e453eb54&hash=483f8c92eabff4d24c2a2ead236b7ea0fe962ef0333375f58904270bea7b4835&host=68042c943591013ac2b2430a89b270f6af2c76d8dfd086a07176afe7c76c2c61&pii=S1877050921001022&tid=spdf-e5b08ff2-15ab-42ff-adfe-63749a13b9b7&sid=c71e306f329d16489e4882919365863acfc1gxrqb&type=client&tsoh=d3d3LnNjaWVuY2VkaXJlY3QuY29t&rh=d3d3LnNjaWVuY2VkaXJlY3QuY29t&ua=071a5f52595454505006&rr=9191455b2845d8dc&cc=at
        let result = if P % 3 == 0 {
            let exponent = P / 3;
            modular_exponentiate(n.value, exponent, P)
        } else if P % 3 == 2 {
            let exponent = 2 * (P / 3) + 1;
            modular_exponentiate(n.value, exponent, P)
        } else {
            // if P % 3 == 1
            todo!()
        };

        Self::Value { value: result }
    }

    fn solve_depressed_cubic(&self, a: &Self::Value, b: &Self::Value) -> DepressedCubicRoots<Self> {
        if self.characteristic() == 2 {
            // The Cantor-Zassenhaus algorithm does not work on fields with characteristic 2.
            todo!()
        }

        // Check whether the depressed cubic is square-free,
        // if it is not, remove its repeated factors, to make it square-free.
        let acube = self.mul(&self.mul(a, a), a);
        let bsquare = self.mul(b, b);
        if self
            .add(&self.mul_factor(4, &acube), &self.mul_factor(27, &bsquare))
            .is_identity_element()
        {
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
                value: modular_subtract(modular_exponentiate(P, rnd_poly.degree() as u64, P), 1, P),
            };
            let exponent = self
                .div(&e_double, &Self::Value { value: 2 })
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
            let p_half = self.div(p, &Self::Value { value: 2 }).expect("div by 2 must succeed");
            let p_half_squared = self.mul(&p_half, &p_half);
            match self.sqrt(&self.sub(&p_half_squared, q)) {
                SqrtResult::None => SqrtResult::<Self>::None,
                SqrtResult::One(v) => SqrtResult::One(self.sub(&v, &p_half)),
                SqrtResult::Two(v1, v2) => {
                    SqrtResult::Two(self.sub(&v1, &p_half), self.sub(&v2, &p_half))
                }
            }
        };

        let (x1, quadratic) = match g.degree() {
            1 => {
                let x1 = self.sub(&self.identity_element(), &g.coefficients()[0]);
                let q = f / &g;

                (x1, q)
            }
            2 => {
                let h = f / &g;
                assert_eq!(h.degree(), 1);
                let x1 = self.sub(&self.identity_element(), &h.coefficients()[0]);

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
    fn random() -> Self {
        Self {
            value: random::random() % P,
        }
    }

    fn is_identity_element(&self) -> bool {
        self.value == 0
    }
}

/// Calculate a + b under modulus without an overflow
/// This function assumes that a and b are within the bounds of modulus
#[inline]
fn modular_add<T: Integer + Copy>(a: T, b: T, modulus: T) -> T {
    // Overflow-safe alternative to if (a + b) >= modulus
    if a >= (modulus - b) {
        // a + b % modulus would overflow
        a - (modulus - b)
    } else {
        // The numbers are small enough that this does not overflow
        (a + b) % modulus
    }
}

/// Calculate a - b under modulus without an overflow or underflow
/// This function assumes that a and b are within the bounds of modulus
#[inline]
fn modular_subtract<T: Integer + Copy>(a: T, b: T, modulus: T) -> T {
    if a >= b {
        // This will not underflow since b is not larger than a
        a - b
    } else {
        // Overflow-safe alternative to a + modulus - b
        modulus - (b - a)
    }
}

/// This function assumes that a and b are within the bounds of modulus
#[inline]
fn modular_multiply<T: Integer + Copy>(a: T, b: T, modulus: T) -> T {
    let mut result = T::from(0);
    let mut a = a;
    let mut b = b; // <----- WHHHAAAAAAATTT?!

    while b > T::from(0) {
        if (b & T::from(1)) == T::from(1) {
            result = modular_add(result, a, modulus);
        }

        a = modular_add(a, a, modulus);
        b >>= 1;
    }

    result
}

fn modular_exponentiate(base: u64, exponent: u64, modulus: u64) -> u64 {
    let mut result = 1;
    let exponent_msb = std::mem::size_of_val(&exponent) as u32 * 8 - exponent.leading_zeros();

    for i in (0..exponent_msb).rev() {
        // Square
        result = modular_multiply(result, result, modulus);

        if (exponent & (1 << i)) != 0 {
            // Multiply
            result = modular_multiply(result, base, modulus);
        }
    }

    result
}

fn fermat_primality_test(n: u64) -> bool {
    if n < 2 {
        return false;
    }

    if n == 2 {
        return true;
    }

    for a in 2..std::cmp::min(10, n) {
        //if (a.pow((n - 1).try_into().unwrap()) % n) != 1 {
        if modular_exponentiate(a, n - 1, n) != 1 {
            return false;
        }
    }

    true
}

/// This function expects modulus to be at least 3.
fn legendre(a: u64, modulus: u64) -> i8 {
    match modular_exponentiate(a, (modulus - 1) / 2, modulus) {
        1 => 1,
        0 => 0,
        _ => -1,
    }
}
