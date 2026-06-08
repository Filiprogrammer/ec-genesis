use crate::bigint::U256;
use crate::field::{Field, FieldValue};
use crate::impl_ops_forward;
use std::cmp::{Ordering, max};
use std::ops::{Add, Div, Mul, Rem, Sub};

/// Coefficient count at which Karatsuba algorithm starts being faster for multiplication
const KARATSUBA_THRESHOLD: usize = 16;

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
    pub fn polynomial(&self, mut coefficients: Vec<F::Value>) -> UnivariatePolynomial<F> {
        if coefficients.is_empty() {
            return self.additive_identity();
        }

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
            let mut coefficients = std::iter::repeat_with(|| self.field.random_value())
                .take(coefficients_len)
                .collect();

            prune_highest_zero_coefficients::<F>(&mut coefficients);

            if (coefficients.len() - 1) >= min_degree {
                break coefficients;
            }
        };

        UnivariatePolynomial { coefficients }
    }
}

/// Univariate polynomial
///
/// Coefficients are ordered by ascending exponents:
/// [a_0, a_1, a_2, ...] represents a_0 + a_1*x + a_2*x^2 + ...
///
/// # Type Parameters
///
/// * `F` - The field over which the polynomial is defined
#[derive(Clone, Debug)]
pub struct UnivariatePolynomial<F: Field> {
    coefficients: Vec<F::Value>,
}

impl<F: Field> UnivariatePolynomial<F> {
    pub fn coefficients(&self) -> &[F::Value] {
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

    pub fn mul_constant(&self, factor: &F::Value) -> Self {
        Self {
            coefficients: mul_slice_entry::<F>(std::slice::from_ref(factor), self.coefficients()),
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
        let divisor_lead_mulinv = divisor
            .leading_coefficient()
            .multiplicative_inverse()
            .expect("divisor must not be zero");

        while !remainder.is_additive_identity() && remainder.degree() >= divisor.degree() {
            // t = lead(r) / lead(d)
            let t_coeff = remainder.leading_coefficient() * &divisor_lead_mulinv;
            let t_degree = remainder.degree() - divisor.degree();

            // quotient += t
            quotient[t_degree] += &t_coeff;

            // remainder -= t * divisor
            for (rem_coeff, div_coeff) in
                remainder.coefficients[t_degree..].iter_mut().zip(divisor_coeffs)
            {
                *rem_coeff -= div_coeff * &t_coeff;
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

    pub fn normalize(&self) -> Self {
        let lead_coeff = self.leading_coefficient();
        let Some(normalization_factor) = lead_coeff.multiplicative_inverse() else {
            return self.clone();
        };
        let result = self.coefficients.iter().map(|c| c * &normalization_factor).collect();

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
                    result = result * self;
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
                    result = (result * &base) % modulus;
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
        self.coefficients
            .iter()
            .rev()
            .fold(F::Value::ADDITIVE_IDENTITY, |acc, coeff| acc * x + coeff)
    }
}

impl<F: Field> Add for UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;

    fn add(self, rhs: UnivariatePolynomial<F>) -> Self::Output {
        if self.coefficients.len() < rhs.coefficients.len() {
            rhs + &self
        } else {
            self + &rhs
        }
    }
}

impl<F: Field> Add<&UnivariatePolynomial<F>> for UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;

    fn add(mut self, rhs: &UnivariatePolynomial<F>) -> Self::Output {
        if self.coefficients.len() < rhs.coefficients.len()
            && self.coefficients.capacity() < rhs.coefficients.len()
        {
            return &self + rhs;
        }

        for (l, r) in self.coefficients.iter_mut().zip(&rhs.coefficients) {
            *l += r;
        }

        if self.coefficients.len() < rhs.coefficients.len() {
            self.coefficients
                .extend_from_slice(&rhs.coefficients[self.coefficients.len()..]);
        } else if self.coefficients.len() == rhs.coefficients.len() {
            prune_highest_zero_coefficients::<F>(&mut self.coefficients);
        }

        self
    }
}

impl<F: Field> Add<UnivariatePolynomial<F>> for &UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;

    fn add(self, rhs: UnivariatePolynomial<F>) -> Self::Output {
        rhs + self
    }
}

impl<F: Field> Add<&UnivariatePolynomial<F>> for &UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;

    fn add(self, rhs: &UnivariatePolynomial<F>) -> Self::Output {
        let (shorter, longer) = if self.coefficients.len() < rhs.coefficients.len() {
            (&self.coefficients, &rhs.coefficients)
        } else {
            (&rhs.coefficients, &self.coefficients)
        };
        let mut result = Vec::with_capacity(longer.len());
        result.extend(shorter.iter().zip(longer).map(|(a, b)| a + b));
        result.extend_from_slice(&longer[shorter.len()..]);
        prune_highest_zero_coefficients::<F>(&mut result);

        UnivariatePolynomial {
            coefficients: result,
        }
    }
}

impl<F: Field> Sub for UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;

    fn sub(self, rhs: UnivariatePolynomial<F>) -> Self::Output {
        if self.coefficients.len() < rhs.coefficients.len() {
            &self - rhs
        } else {
            self - &rhs
        }
    }
}

impl<F: Field> Sub<&UnivariatePolynomial<F>> for UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;

    fn sub(mut self, rhs: &UnivariatePolynomial<F>) -> Self::Output {
        if self.coefficients.len() < rhs.coefficients.len()
            && self.coefficients.capacity() < rhs.coefficients.len()
        {
            return &self - rhs;
        }

        for (l, r) in self.coefficients.iter_mut().zip(&rhs.coefficients) {
            *l -= r;
        }

        if self.coefficients.len() < rhs.coefficients.len() {
            self.coefficients
                .extend(rhs.coefficients[self.coefficients.len()..].iter().map(|r| -r.clone()));
        } else if self.coefficients.len() == rhs.coefficients.len() {
            prune_highest_zero_coefficients::<F>(&mut self.coefficients);
        }

        self
    }
}

impl<F: Field> Sub<UnivariatePolynomial<F>> for &UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;

    fn sub(self, mut rhs: UnivariatePolynomial<F>) -> Self::Output {
        if rhs.coefficients.len() < self.coefficients.len()
            && rhs.coefficients.capacity() < self.coefficients.len()
        {
            return self - &rhs;
        }

        for (r, l) in rhs.coefficients.iter_mut().zip(&self.coefficients) {
            *r = l - &*r;
        }

        match rhs.coefficients.len().cmp(&self.coefficients.len()) {
            Ordering::Less => rhs
                .coefficients
                .extend_from_slice(&self.coefficients[rhs.coefficients.len()..]),
            Ordering::Greater => rhs.coefficients[self.coefficients.len()..]
                .iter_mut()
                .for_each(|r| *r = -r.clone()),
            Ordering::Equal => prune_highest_zero_coefficients::<F>(&mut rhs.coefficients),
        }

        rhs
    }
}

impl<F: Field> Sub<&UnivariatePolynomial<F>> for &UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;

    fn sub(self, rhs: &UnivariatePolynomial<F>) -> Self::Output {
        let result_len = max(self.coefficients.len(), rhs.coefficients.len());
        let mut result = Vec::with_capacity(result_len);

        result.extend(self.coefficients.iter().zip(&rhs.coefficients).map(|(l, r)| l - r));

        if self.coefficients.len() < rhs.coefficients.len() {
            result.extend(rhs.coefficients[self.coefficients.len()..].iter().map(|r| -r.clone()));
        } else {
            result.extend_from_slice(&self.coefficients[rhs.coefficients.len()..]);
        }

        prune_highest_zero_coefficients::<F>(&mut result);

        UnivariatePolynomial {
            coefficients: result,
        }
    }
}

impl<F: Field> Mul<&UnivariatePolynomial<F>> for &UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;
    fn mul(self, other: &UnivariatePolynomial<F>) -> Self::Output {
        UnivariatePolynomial {
            coefficients: mul_slice_entry::<F>(self.coefficients(), other.coefficients()),
        }
    }
}

impl<F: Field> Div<&UnivariatePolynomial<F>> for &UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;
    fn div(self, other: &UnivariatePolynomial<F>) -> Self::Output {
        self.divrem(other).expect("must not divide by zero").0
    }
}

impl<F: Field> Rem<&UnivariatePolynomial<F>> for &UnivariatePolynomial<F> {
    type Output = UnivariatePolynomial<F>;
    fn rem(self, other: &UnivariatePolynomial<F>) -> Self::Output {
        self.divrem(other).expect("must not divide by zero").1
    }
}

impl_ops_forward!(UnivariatePolynomial<F>, _, _, Mul, mul, F: Field);
impl_ops_forward!(UnivariatePolynomial<F>, _, _, Div, div, F: Field);
impl_ops_forward!(UnivariatePolynomial<F>, _, _, Rem, rem, F: Field);

fn prune_highest_zero_coefficients_slice<F: Field>(coeffs: &[F::Value]) -> &[F::Value] {
    coeffs[1..]
        .iter()
        .rposition(|c| !c.is_additive_identity())
        .map_or(&coeffs[..1], |pos| &coeffs[..=pos + 1])
}

fn prune_highest_zero_coefficients_mut_slice<F: Field>(coeffs: &mut [F::Value]) -> &mut [F::Value] {
    let new_length = prune_highest_zero_coefficients_slice::<F>(coeffs).len();
    &mut coeffs[..new_length]
}

fn prune_highest_zero_coefficients<F: Field>(coeffs: &mut Vec<F::Value>) {
    let new_length = prune_highest_zero_coefficients_slice::<F>(coeffs).len();
    coeffs.truncate(new_length);
}

fn add_mut_slice_noprune<'a, F: Field>(
    a: &[F::Value],
    b: &[F::Value],
    out: &'a mut [F::Value],
) -> &'a mut [F::Value] {
    for (o, (l, r)) in out.iter_mut().zip(a.iter().zip(b)) {
        *o = l + r;
    }

    let (short, long) = if a.len() < b.len() { (a, b) } else { (b, a) };
    out[short.len()..long.len()].clone_from_slice(&long[short.len()..]);

    &mut out[..long.len()]
}

fn naive_mul<F: Field>(lhs: &[F::Value], rhs: &[F::Value], out: &mut [F::Value]) {
    for (a_exp, a) in lhs.iter().enumerate().filter(|(_, a)| !a.is_additive_identity()) {
        for (out_coeff, b) in out[a_exp..].iter_mut().zip(rhs) {
            *out_coeff += a * b;
        }
    }
}

fn karatsuba_mul<F: Field>(lhs: &[F::Value], rhs: &[F::Value], out: &mut [F::Value]) {
    let n = max(lhs.len(), rhs.len());
    let m = n.div_ceil(2);

    let zero_polynomial = &[F::Value::ADDITIVE_IDENTITY];
    let (lhs_low, lhs_high) = lhs.split_at_checked(m).unwrap_or((lhs, zero_polynomial));
    let lhs_low = prune_highest_zero_coefficients_slice::<F>(lhs_low);
    let (rhs_low, rhs_high) = rhs.split_at_checked(m).unwrap_or((rhs, zero_polynomial));
    let rhs_low = prune_highest_zero_coefficients_slice::<F>(rhs_low);

    // t1 = lhs_low + lhs_high
    // t2 = rhs_low + rhs_high
    //
    //           0        m       2m       3m       4m
    //           |        |        |        |        |
    // result: [ |---t1---|---t2---|                   ]
    let (t1, t2) = out.split_at_mut(m);
    let t1 = add_mut_slice_noprune::<F>(lhs_low, lhs_high, t1);
    let t2 = add_mut_slice_noprune::<F>(rhs_low, rhs_high, t2);

    // Allocate temp buffer with size 2m
    let z3_max_len = t1.len() + t2.len() - 1;
    let mut z3 = Vec::with_capacity(z3_max_len);
    z3.resize(z3_max_len, F::Value::ADDITIVE_IDENTITY);

    // z3 = t1 * t2
    //
    //           0        m       2m
    //           |        |        |
    // temp:   [ |-------z_3-------| ]
    mul_slice::<F>(t1, t2, &mut z3);

    // Clean up leftovers from t1 and t2
    t1.fill(F::Value::ADDITIVE_IDENTITY);
    t2.fill(F::Value::ADDITIVE_IDENTITY);

    // z0 = lhs_low * rhs_low
    // z2 = lhs_high * rhs_high
    //
    //           0        m       2m       3m       4m
    //           |        |        |        |        |
    // result: [ |-------z_0-------|-------z_2-------| ]
    let (z0, z2) = out.split_at_mut(2 * m);
    let z0 = &*mul_slice::<F>(lhs_low, rhs_low, z0);
    let z2 = &*mul_slice::<F>(lhs_high, rhs_high, z2);

    // z1 = z3 - z0 - z2
    //
    //           0        m       2m
    //           |        |        |
    // temp:   [ |-------z_1-------| ]
    z3.iter_mut().zip(z0).for_each(|(z3c, z0c)| *z3c -= z0c);
    z3.iter_mut().zip(z2).for_each(|(z3c, z2c)| *z3c -= z2c);
    let z1 = prune_highest_zero_coefficients_slice::<F>(&z3);

    // Combine the terms:
    // result = z2 * x^(2m) + z1 * x^m + z0
    //
    //           0        m       2m       3m       4m
    //           |        |        |        |        |
    //         / |-------z_0-------|-------z_2-------| \
    // result: |                   +                   |
    //         \          |-------z_1-------|          /
    out[m..].iter_mut().zip(z1).for_each(|(outc, z1c)| *outc += z1c);
}

fn mul_slice<'a, F: Field>(
    lhs: &[F::Value],
    rhs: &[F::Value],
    out: &'a mut [F::Value],
) -> &'a mut [F::Value] {
    // If either polynomial is zero, the result is zero.
    if (lhs.len() == 1 && lhs[0].is_additive_identity())
        || (rhs.len() == 1 && rhs[0].is_additive_identity())
    {
        out[0] = F::Value::ADDITIVE_IDENTITY;
        return &mut out[..1];
    }

    let result_max_len = lhs.len() + rhs.len() - 1;
    let out = &mut out[..result_max_len];

    if lhs.len().max(rhs.len()) > 2 * lhs.len().min(rhs.len())
        || lhs.len() + rhs.len() < KARATSUBA_THRESHOLD
    {
        // Use naive multiplication for small degree polynomials.
        naive_mul::<F>(lhs, rhs, out);
    } else {
        // Use the Karatsuba algorithm for efficiently multiplying large degree polynomials.
        karatsuba_mul::<F>(lhs, rhs, out);
    }

    prune_highest_zero_coefficients_mut_slice::<F>(out)
}

fn mul_slice_entry<F: Field>(lhs: &[F::Value], rhs: &[F::Value]) -> Vec<F::Value> {
    let result_len = lhs.len() + rhs.len() - 1;
    let mut result = Vec::with_capacity(result_len);
    result.resize(result_len, F::Value::ADDITIVE_IDENTITY);
    let result_len = mul_slice::<F>(lhs, rhs, &mut result).len();
    result.truncate(result_len);
    result
}
