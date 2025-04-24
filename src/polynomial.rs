use crate::field::{Field, FieldValue};
use crate::impl_operator;
use std::cmp::max;
use std::ops::{Add, Div, Mul, Rem, Sub};

// TODO: Rename to UnivariatePolynomial
#[derive(Clone, Debug)]
pub struct Polynomial<F: Field> {
    coefficients: Vec<F::Value>,
}

impl<F: Field + Copy> Polynomial<F> {
    // Coefficients are ordered by ascending exponents (x^0, x^1, x^2, x^3, ...)
    pub fn new(field: F, coefficients: Vec<F::Value>) -> Self {
        if coefficients.is_empty() {
            return Self::zero(field);
        }

        let mut coefficients = coefficients;
        prune_highest_zero_coefficients::<F>(&mut coefficients);

        Self { coefficients }
    }

    pub fn zero(_field: F) -> Self {
        Self {
            coefficients: vec![F::Value::additive_identity()],
        }
    }

    pub fn random(field: F, min_degree: usize, max_degree: usize) -> Self {
        let coefficients_len = max_degree + 1;
        let coefficients = loop {
            let mut coefficients = Vec::with_capacity(coefficients_len);

            for _ in 0..coefficients_len {
                coefficients.push(field.random_value());
            }

            prune_highest_zero_coefficients::<F>(&mut coefficients);

            if (coefficients.len() - 1) >= min_degree {
                break coefficients;
            }
        };

        Self { coefficients }
    }

    pub fn coefficients(&self) -> &Vec<F::Value> {
        &self.coefficients
    }

    pub fn degree(&self) -> usize {
        // TODO: a zero polynomial should not have a degree
        self.coefficients.len() - 1
    }

    pub fn is_zero(&self) -> bool {
        self.coefficients.len() == 1 && self.coefficients[0].is_additive_identity()
    }

    pub fn leading_coefficient(&self) -> &F::Value {
        &self.coefficients[self.degree()]
    }

    pub fn is_monic(&self) -> bool {
        self.leading_coefficient().is_multiplicative_identity()
    }

    pub fn divrem(&self, divisor: &Self) -> Option<(Self, Self)> {
        if divisor.is_zero() {
            // Cannot divide by zero
            return None;
        }

        let dividend_coeffs = &self.coefficients;
        let divisor_coeffs = &divisor.coefficients;

        if dividend_coeffs.len() < divisor_coeffs.len() {
            return Some((
                Self {
                    coefficients: vec![F::Value::additive_identity()],
                },
                self.clone(),
            ));
        }

        let quotient_degree = self.degree() - divisor.degree();
        let quotient_len = quotient_degree + 1;
        let mut quotient = Vec::with_capacity(quotient_len);
        quotient.resize(quotient_len, F::Value::additive_identity());

        let mut remainder = self.clone();

        while !remainder.is_zero() && remainder.degree() >= divisor.degree() {
            // t = lead(r) / lead(d)
            let t_coeff =
                FieldValue::div(remainder.leading_coefficient(), divisor.leading_coefficient())
                    .expect("divisor must not be zero");
            let t_degree = remainder.degree() - divisor.degree();

            // quotient += t
            quotient[t_degree] = FieldValue::add(&quotient[t_degree], &t_coeff);

            let mut t_coeffs = Vec::with_capacity(t_degree + 1);
            t_coeffs.resize(t_degree, F::Value::additive_identity());
            t_coeffs.push(t_coeff);
            let t = Self {
                coefficients: t_coeffs,
            };

            // remainder = remainder - t * divisor
            remainder = remainder - t * divisor;
        }

        Some((
            Self {
                coefficients: quotient,
            },
            remainder,
        ))
    }

    pub fn normalize(&self) -> Self {
        let lead_coeff = self.leading_coefficient();
        let normalization_factor = match lead_coeff.multiplicative_inverse() {
            Some(inverse) => inverse,
            None => return self.clone(),
        };
        let mut result = Vec::with_capacity(self.coefficients.len());

        for coeff in &self.coefficients {
            result.push(FieldValue::mul(coeff, &normalization_factor));
        }

        Self {
            coefficients: result,
        }
    }

    pub fn gcd(&self, other: &Self) -> Self {
        match (self.is_zero(), other.is_zero()) {
            (true, true) => return self.clone(),
            (true, false) => return other.normalize(),
            (false, true) => return self.normalize(),
            _ => {}
        }

        let mut f = self.normalize();
        let mut g = other.normalize();

        while !f.is_zero() {
            let r = g % &f;
            g = f;
            f = r;
        }

        g.normalize()
    }

    pub fn pow(&self, exponent: u64) -> Self {
        let mut result = Self {
            coefficients: vec![F::Value::multiplicative_identity()],
        };
        let exponent_msb = std::mem::size_of_val(&exponent) as u32 * 8 - exponent.leading_zeros();

        for i in (0..exponent_msb).rev() {
            // Square
            result = &result * &result;

            if (exponent & (1 << i)) != 0 {
                // Multiply
                result = &result * self;
            }
        }

        result
    }

    pub fn powmod(&self, exponent: u64, modulus: &Self) -> Self {
        let mut result = Self {
            coefficients: vec![F::Value::multiplicative_identity()],
        };
        let base = self % modulus;
        let exponent_msb = std::mem::size_of_val(&exponent) as u32 * 8 - exponent.leading_zeros();

        for i in (0..exponent_msb).rev() {
            // Square
            result = (&result * &result) % modulus;

            if (exponent & (1 << i)) != 0 {
                // Multiply
                result = (&result * &base) % modulus;
            }
        }

        result
    }
}

impl_operator!(Add, add, add, Polynomial<F>, Polynomial<F>, F: Field + Copy);
impl_operator!(Sub, sub, sub, Polynomial<F>, Polynomial<F>, F: Field + Copy);
impl_operator!(Mul, mul, mul, Polynomial<F>, Polynomial<F>, F: Field + Copy);
impl_operator!(Div, div, div, Polynomial<F>, Polynomial<F>, F: Field + Copy);
impl_operator!(Rem, rem, rem, Polynomial<F>, Polynomial<F>, F: Field + Copy);

fn prune_highest_zero_coefficients<F: Field>(coeffs: &mut Vec<F::Value>) {
    let mut new_length = coeffs.len();

    for a in coeffs[1..].iter().rev() {
        if a.is_additive_identity() {
            new_length -= 1;
        } else {
            break;
        }
    }

    coeffs.truncate(new_length);
}

fn add<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    let result_len = max(lhs.coefficients.len(), rhs.coefficients.len());
    let mut result = Vec::with_capacity(result_len);

    let (acoeffs, bcoeffs) = if lhs.coefficients.len() < rhs.coefficients.len() {
        (&lhs.coefficients, &rhs.coefficients)
    } else {
        (&rhs.coefficients, &lhs.coefficients)
    };

    for (a, b) in acoeffs.iter().zip(bcoeffs.iter()) {
        result.push(a.add(b));
    }

    result.extend_from_slice(&bcoeffs[acoeffs.len()..]);

    prune_highest_zero_coefficients::<F>(&mut result);

    Polynomial {
        coefficients: result,
    }
}

fn sub<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    let result_len = max(lhs.coefficients.len(), rhs.coefficients.len());
    let mut result = Vec::with_capacity(result_len);

    let lcoeffs = &lhs.coefficients;
    let rcoeffs = &rhs.coefficients;

    for (l, r) in lcoeffs.iter().zip(rcoeffs.iter()) {
        result.push(FieldValue::sub(l, r));
    }

    if lcoeffs.len() < rcoeffs.len() {
        for r in &rcoeffs[lcoeffs.len()..] {
            result.push(F::Value::additive_identity() - r);
        }
    } else {
        result.extend_from_slice(&lcoeffs[rcoeffs.len()..]);
    }

    prune_highest_zero_coefficients::<F>(&mut result);

    Polynomial {
        coefficients: result,
    }
}

fn mul<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    let result_degree = lhs.degree() + rhs.degree();
    let result_len = result_degree + 1;
    let mut result = Vec::with_capacity(result_len);
    result.resize(result_len, F::Value::additive_identity());

    for (a_exp, a) in lhs.coefficients.iter().enumerate() {
        for (b_exp, b) in rhs.coefficients.iter().enumerate() {
            // Multiplying powers of x = Adding the exponents
            let res_exp = a_exp + b_exp;

            // Multiply the coefficients
            result[res_exp] += FieldValue::mul(a, b);
        }
    }

    prune_highest_zero_coefficients::<F>(&mut result);

    Polynomial {
        coefficients: result,
    }
}

fn div<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    lhs.divrem(rhs).expect("must not divide by zero").0
}

fn rem<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    lhs.divrem(rhs).expect("must not divide by zero").1
}
