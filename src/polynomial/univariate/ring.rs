use crate::bigint::u256::U256;
use crate::field::{Field, FieldValue};
use crate::impl_operator;
use std::cmp::max;
use std::ops::{Add, Div, Mul, Rem, Sub};

/// Coefficient count at which Karatsuba algorithm starts being faster for multiplication
const KARATSUBA_THRESHOLD: usize = 64;

#[derive(Clone, Copy)]
pub struct UnivariatePolynomialRing<F: Field> {
    field: F,
}

impl<F: Field> UnivariatePolynomialRing<F> {
    pub fn new(field: F) -> Self {
        Self { field }
    }

    pub fn field(&self) -> F {
        self.field
    }

    // Coefficients are ordered by ascending exponents (x^0, x^1, x^2, x^3, ...)
    pub fn polynomial(&self, coefficients: Vec<F::Value>) -> UnivariatePolynomial<F> {
        if coefficients.is_empty() {
            return self.additive_identity();
        }

        let mut coefficients = coefficients;
        prune_highest_zero_coefficients::<F>(&mut coefficients);

        UnivariatePolynomial { coefficients }
    }

    pub fn additive_identity(&self) -> UnivariatePolynomial<F> {
        UnivariatePolynomial {
            coefficients: vec![F::Value::ADDITIVE_IDENTITY],
        }
    }

    pub fn multiplicative_identity(&self) -> UnivariatePolynomial<F> {
        UnivariatePolynomial {
            coefficients: vec![F::Value::MULTIPLICATIVE_IDENTITY],
        }
    }

    pub fn random_polynomial(
        &self,
        min_degree: usize,
        max_degree: usize,
    ) -> UnivariatePolynomial<F> {
        let coefficients_len = max_degree + 1;
        let coefficients = loop {
            let mut coefficients = Vec::with_capacity(coefficients_len);

            for _ in 0..coefficients_len {
                coefficients.push(self.field.random_value());
            }

            prune_highest_zero_coefficients::<F>(&mut coefficients);

            if (coefficients.len() - 1) >= min_degree {
                break coefficients;
            }
        };

        UnivariatePolynomial { coefficients }
    }
}

#[derive(Clone, Debug)]
pub struct UnivariatePolynomial<F: Field> {
    coefficients: Vec<F::Value>,
}

impl<F: Field> UnivariatePolynomial<F> {
    pub fn coefficients(&self) -> &Vec<F::Value> {
        &self.coefficients
    }

    pub fn degree(&self) -> usize {
        // TODO: a zero polynomial should not have a degree
        self.coefficients.len() - 1
    }

    pub fn is_additive_identity(&self) -> bool {
        self.coefficients.len() == 1 && self.coefficients[0].is_additive_identity()
    }

    pub fn is_multiplicative_identity(&self) -> bool {
        self.coefficients.len() == 1 && self.coefficients[0].is_multiplicative_identity()
    }

    pub fn leading_coefficient(&self) -> &F::Value {
        &self.coefficients[self.degree()]
    }

    pub fn is_monic(&self) -> bool {
        self.leading_coefficient().is_multiplicative_identity()
    }

    fn add(&self, other: &Self) -> Self {
        Self {
            coefficients: add_slice::<F>(self.coefficients(), other.coefficients()),
        }
    }

    fn sub(&self, other: &Self) -> Self {
        Self {
            coefficients: sub_slice::<F>(self.coefficients(), other.coefficients()),
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            coefficients: mul_slice::<F>(self.coefficients(), other.coefficients()),
        }
    }

    pub fn mul_constant(&self, factor: &F::Value) -> Self {
        Self {
            coefficients: mul_slice::<F>(std::slice::from_ref(factor), self.coefficients()),
        }
    }

    pub fn divrem(&self, divisor: &Self) -> Option<(Self, Self)> {
        if divisor.is_additive_identity() {
            // Cannot divide by zero
            return None;
        }

        let dividend_coeffs = &self.coefficients;
        let divisor_coeffs = &divisor.coefficients;

        if dividend_coeffs.len() < divisor_coeffs.len() {
            return Some((
                Self {
                    coefficients: vec![F::Value::ADDITIVE_IDENTITY],
                },
                self.clone(),
            ));
        }

        let quotient_degree = self.degree() - divisor.degree();
        let quotient_len = quotient_degree + 1;
        let mut quotient = Vec::with_capacity(quotient_len);
        quotient.resize(quotient_len, F::Value::ADDITIVE_IDENTITY);

        let mut remainder = self.clone();

        while !remainder.is_additive_identity() && remainder.degree() >= divisor.degree() {
            // t = lead(r) / lead(d)
            let t_coeff =
                FieldValue::div(remainder.leading_coefficient(), divisor.leading_coefficient())
                    .expect("divisor must not be zero");
            let t_degree = remainder.degree() - divisor.degree();

            // quotient += t
            quotient[t_degree] = FieldValue::add(&quotient[t_degree], &t_coeff);

            // remainder -= t * divisor
            for (rem_coeff, div_coeff) in
                remainder.coefficients[t_degree..].iter_mut().zip(divisor_coeffs)
            {
                *rem_coeff -= FieldValue::mul(&t_coeff, div_coeff);
            }
            prune_highest_zero_coefficients::<F>(&mut remainder.coefficients);
        }

        Some((
            Self {
                coefficients: quotient,
            },
            remainder,
        ))
    }

    fn div(&self, other: &Self) -> Self {
        self.divrem(other).expect("must not divide by zero").0
    }

    fn rem(&self, other: &Self) -> Self {
        self.divrem(other).expect("must not divide by zero").1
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
        match (self.is_additive_identity(), other.is_additive_identity()) {
            (true, true) => return self.clone(),
            (true, false) => return other.normalize(),
            (false, true) => return self.normalize(),
            _ => {}
        }

        let mut f = self.normalize();
        let mut g = other.normalize();

        while !f.is_additive_identity() {
            let r = g % &f;
            g = f;
            f = r;
        }

        g.normalize()
    }

    pub fn pow(&self, exponent: &U256) -> Self {
        let mut result = Self {
            coefficients: vec![F::Value::MULTIPLICATIVE_IDENTITY],
        };

        if let Some(exponent_msb) = exponent.checked_ilog2() {
            for i in (0..=exponent_msb).rev() {
                // Square
                result = &result * &result;

                if exponent.bit(i) {
                    // Multiply
                    result = &result * self;
                }
            }
        }

        result
    }

    pub fn powmod(&self, exponent: &U256, modulus: &Self) -> Self {
        let mut result = Self {
            coefficients: vec![F::Value::MULTIPLICATIVE_IDENTITY],
        };

        if let Some(exponent_msb) = exponent.checked_ilog2() {
            let base = self % modulus;

            for i in (0..=exponent_msb).rev() {
                // Square
                result = (&result * &result) % modulus;

                if exponent.bit(i) {
                    // Multiply
                    result = (&result * &base) % modulus;
                }
            }
        }

        result
    }

    pub fn derivative(&self) -> Self {
        let mut result = Vec::with_capacity(max(self.coefficients.len() - 1, 1));

        for (i, coeff) in self.coefficients.iter().enumerate().skip(1) {
            result.push(coeff.mul_factor(i as u32));
        }

        if result.is_empty() {
            result.push(F::Value::ADDITIVE_IDENTITY);
        } else {
            prune_highest_zero_coefficients::<F>(&mut result);
        }

        Self {
            coefficients: result,
        }
    }

    pub fn evaluate(&self, x: &F::Value) -> F::Value {
        let mut result = F::Value::ADDITIVE_IDENTITY;
        let mut xpower = F::Value::MULTIPLICATIVE_IDENTITY;

        for coeff in &self.coefficients {
            result += FieldValue::mul(coeff, &xpower);
            xpower = xpower * x;
        }

        result
    }
}

use UnivariatePolynomial as UniPoly;
impl_operator!(Add, add, UniPoly::add, UniPoly<F>, UniPoly<F>, F: Field);
impl_operator!(Sub, sub, UniPoly::sub, UniPoly<F>, UniPoly<F>, F: Field);
impl_operator!(Mul, mul, UniPoly::mul, UniPoly<F>, UniPoly<F>, F: Field);
impl_operator!(Div, div, UniPoly::div, UniPoly<F>, UniPoly<F>, F: Field);
impl_operator!(Rem, rem, UniPoly::rem, UniPoly<F>, UniPoly<F>, F: Field);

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

fn add_slice<F: Field>(lhs: &[F::Value], rhs: &[F::Value]) -> Vec<F::Value> {
    let result_len = max(lhs.len(), rhs.len());
    let mut result = Vec::with_capacity(result_len);

    let (acoeffs, bcoeffs) = if lhs.len() < rhs.len() {
        (lhs, rhs)
    } else {
        (rhs, lhs)
    };

    for (a, b) in acoeffs.iter().zip(bcoeffs.iter()) {
        result.push(a.add(b));
    }

    result.extend_from_slice(&bcoeffs[acoeffs.len()..]);

    prune_highest_zero_coefficients::<F>(&mut result);

    result
}

fn sub_slice<F: Field>(lhs: &[F::Value], rhs: &[F::Value]) -> Vec<F::Value> {
    let result_len = max(lhs.len(), rhs.len());
    let mut result = Vec::with_capacity(result_len);

    for (l, r) in lhs.iter().zip(rhs.iter()) {
        result.push(FieldValue::sub(l, r));
    }

    if lhs.len() < rhs.len() {
        for r in &rhs[lhs.len()..] {
            result.push(F::Value::ADDITIVE_IDENTITY - r);
        }
    } else {
        result.extend_from_slice(&lhs[rhs.len()..]);
    }

    prune_highest_zero_coefficients::<F>(&mut result);

    result
}

fn naive_mul<F: Field>(lhs: &[F::Value], rhs: &[F::Value]) -> Vec<F::Value> {
    let result_len = lhs.len() + rhs.len() - 1;
    let mut result = Vec::with_capacity(result_len);
    result.resize(result_len, F::Value::ADDITIVE_IDENTITY);

    for (a_exp, a) in lhs.iter().enumerate() {
        for (b_exp, b) in rhs.iter().enumerate() {
            // Multiplying powers of x = Adding the exponents
            let res_exp = a_exp + b_exp;

            // Multiply the coefficients
            result[res_exp] += FieldValue::mul(a, b);
        }
    }

    prune_highest_zero_coefficients::<F>(&mut result);

    result
}

fn karatsuba_mul<F: Field>(lhs: &[F::Value], rhs: &[F::Value]) -> Vec<F::Value> {
    let n = max(lhs.len(), rhs.len());
    let m = n.div_ceil(2);

    let (lhs_low, lhs_high) = if lhs.len() > m {
        lhs.split_at(m)
    } else {
        (lhs, &[F::Value::ADDITIVE_IDENTITY] as &[_])
    };

    let (rhs_low, rhs_high) = if rhs.len() > m {
        rhs.split_at(m)
    } else {
        (rhs, &[F::Value::ADDITIVE_IDENTITY] as &[_])
    };

    let z0 = mul_slice::<F>(lhs_low, rhs_low);
    let z2 = mul_slice::<F>(lhs_high, rhs_high);
    let z3 = mul_slice::<F>(&add_slice::<F>(lhs_low, lhs_high), &add_slice::<F>(rhs_low, rhs_high));
    let z1 = sub_slice::<F>(&z3, &add_slice::<F>(&z2, &z0));

    // Combine the terms: result = z2 * x^(2m) + z1 * x^m + z0
    let m_plus_z2_len = m + z2.len();
    let mut result = Vec::with_capacity(m + max(m_plus_z2_len, z1.len()));
    result.extend_from_slice(&z0);
    result.resize(2 * m, F::Value::ADDITIVE_IDENTITY);
    result.extend_from_slice(&z2);

    for (z1_exp, z1_coeff) in z1.iter().enumerate().take(m_plus_z2_len) {
        result[m + z1_exp] += z1_coeff;
    }

    if z1.len() > m_plus_z2_len {
        result.extend_from_slice(&z1[m_plus_z2_len..]);
    }

    // No need to prune_highest_zero_coefficients, since it is already pruned.
    result
}

fn mul_slice<F: Field>(lhs: &[F::Value], rhs: &[F::Value]) -> Vec<F::Value> {
    // If either polynomial is zero, the result is zero.
    if (lhs.len() == 1 && lhs[0].is_additive_identity())
        || (rhs.len() == 1 && rhs[0].is_additive_identity())
    {
        return vec![F::Value::ADDITIVE_IDENTITY];
    }

    if lhs.len().max(rhs.len()) > 2 * lhs.len().min(rhs.len())
        || lhs.len() * rhs.len() < KARATSUBA_THRESHOLD
    {
        // Use naive multiplication for small degree polynomials.
        naive_mul::<F>(lhs, rhs)
    } else {
        // Use the Karatsuba algorithm for efficiently multiplying large degree polynomials.
        karatsuba_mul::<F>(lhs, rhs)
    }
}
