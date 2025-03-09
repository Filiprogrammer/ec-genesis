use crate::field::{Field, FieldValue};
use std::cmp::max;
use std::ops::{Add, Div, Mul, Rem, Sub};

// TODO: Rename to UnivariatePolynomial
#[derive(Clone, Debug)]
pub struct Polynomial<F: Field> {
    field: F,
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

        Self {
            field,
            coefficients,
        }
    }

    pub fn zero(field: F) -> Self {
        Self {
            field,
            coefficients: vec![field.identity_element()],
        }
    }

    pub fn random(field: F, min_degree: usize, max_degree: usize) -> Self {
        let coefficients_len = max_degree + 1;
        let coefficients = loop {
            let mut coefficients = Vec::with_capacity(coefficients_len);

            for _ in 0..coefficients_len {
                coefficients.push(F::Value::random());
            }

            prune_highest_zero_coefficients::<F>(&mut coefficients);

            if (coefficients.len() - 1) >= min_degree {
                break coefficients;
            }
        };

        Self {
            field,
            coefficients,
        }
    }

    pub fn coefficients(&self) -> &Vec<F::Value> {
        &self.coefficients
    }

    pub fn degree(&self) -> usize {
        // TODO: a zero polynomial should not have a degree
        self.coefficients.len() - 1
    }

    pub fn is_zero(&self) -> bool {
        self.coefficients.len() == 1 && self.coefficients[0].is_identity_element()
    }

    pub fn leading_coefficient(&self) -> &F::Value {
        &self.coefficients[self.degree()]
    }

    pub fn is_monic(&self) -> bool {
        self.leading_coefficient() == &F::Value::from(1)
    }

    pub fn divrem(&self, divisor: &Self) -> Option<(Self, Self)> {
        if divisor.is_zero() {
            // Cannot divide by zero
            return None;
        }

        let field = self.field;
        let dividend_coeffs = &self.coefficients;
        let divisor_coeffs = &divisor.coefficients;

        if dividend_coeffs.len() < divisor_coeffs.len() {
            return Some((
                Self {
                    field,
                    coefficients: vec![field.identity_element()],
                },
                self.clone(),
            ));
        }

        let quotient_degree = self.degree() - divisor.degree();
        let quotient_len = quotient_degree + 1;
        let mut quotient = Vec::with_capacity(quotient_len);
        quotient.resize(quotient_len, field.identity_element());

        let mut remainder = self.clone();

        while !remainder.is_zero() && remainder.degree() >= divisor.degree() {
            // t = lead(r) / lead(d)
            let t_coeff = field
                .div(remainder.leading_coefficient(), divisor.leading_coefficient())
                .expect("divisor must not be zero");
            let t_degree = remainder.degree() - divisor.degree();

            // quotient += t
            quotient[t_degree] = field.add(&quotient[t_degree], &t_coeff);

            let mut t_coeffs = Vec::with_capacity(t_degree + 1);
            t_coeffs.resize(t_degree, field.identity_element());
            t_coeffs.push(t_coeff);
            let t = Self {
                field,
                coefficients: t_coeffs,
            };

            // remainder = remainder - t * divisor
            remainder = remainder - t * divisor;
        }

        Some((
            Self {
                field,
                coefficients: quotient,
            },
            remainder,
        ))
    }

    pub fn normalize(&self) -> Self {
        let lead_coeff = self.leading_coefficient();
        let normalization_factor = match self.field.multiplicative_inverse(lead_coeff) {
            Some(inverse) => inverse,
            None => return self.clone(),
        };
        let mut result = Vec::with_capacity(self.coefficients.len());

        for coeff in &self.coefficients {
            result.push(self.field.mul(coeff, &normalization_factor));
        }

        Self {
            field: self.field,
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
}

macro_rules! impl_polynomial_operator {
    ($trait:ident, $function:ident) => {
        impl_polynomial_operator! {
            $trait, $function,
            (Polynomial<F>, Polynomial<F>),
            (Polynomial<F>, &Polynomial<F>),
            (&Polynomial<F>, Polynomial<F>),
            (&Polynomial<F>, &Polynomial<F>)
        }
    };
    ($trait:ident, $function:ident, $( ($LHS:ty, $RHS:ty) ),+ $(,)?) => {
        $(
            impl<F: Field + Copy> $trait<$RHS> for $LHS {
                type Output = Polynomial<F>;
                fn $function(self, other: $RHS) -> Self::Output {
                    $function(&self, &other)
                }
            }
        )+
    };
}

impl_polynomial_operator!(Add, add);
impl_polynomial_operator!(Sub, sub);
impl_polynomial_operator!(Mul, mul);
impl_polynomial_operator!(Div, div);
impl_polynomial_operator!(Rem, rem);

fn prune_highest_zero_coefficients<F: Field>(coeffs: &mut Vec<F::Value>) {
    let mut new_length = coeffs.len();

    for a in coeffs[1..].iter().rev() {
        if a.is_identity_element() {
            new_length -= 1;
        } else {
            break;
        }
    }

    coeffs.truncate(new_length);
}

fn add<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    let field = lhs.field;
    let result_len = max(lhs.coefficients.len(), rhs.coefficients.len());
    let mut result = Vec::with_capacity(result_len);

    let (acoeffs, bcoeffs) = if lhs.coefficients.len() < rhs.coefficients.len() {
        (&lhs.coefficients, &rhs.coefficients)
    } else {
        (&rhs.coefficients, &lhs.coefficients)
    };

    for (a, b) in acoeffs.iter().zip(bcoeffs.iter()) {
        result.push(field.add(a, b));
    }

    result.extend_from_slice(&bcoeffs[acoeffs.len()..]);

    prune_highest_zero_coefficients::<F>(&mut result);

    Polynomial {
        field,
        coefficients: result,
    }
}

fn sub<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    let field = lhs.field;
    let result_len = max(lhs.coefficients.len(), rhs.coefficients.len());
    let mut result = Vec::with_capacity(result_len);

    let lcoeffs = &lhs.coefficients;
    let rcoeffs = &rhs.coefficients;

    for (l, r) in lcoeffs.iter().zip(rcoeffs.iter()) {
        result.push(field.sub(l, r));
    }

    if lcoeffs.len() < rcoeffs.len() {
        for r in &rcoeffs[lcoeffs.len()..] {
            result.push(field.sub(&field.identity_element(), r));
        }
    } else {
        result.extend_from_slice(&lcoeffs[rcoeffs.len()..]);
    }

    prune_highest_zero_coefficients::<F>(&mut result);

    Polynomial {
        field,
        coefficients: result,
    }
}

fn mul<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    let field = lhs.field;
    let result_degree = lhs.degree() + rhs.degree();
    let result_len = result_degree + 1;
    let mut result = Vec::with_capacity(result_len);
    result.resize(result_len, field.identity_element());

    for (a_exp, a) in lhs.coefficients.iter().enumerate() {
        for (b_exp, b) in rhs.coefficients.iter().enumerate() {
            // Multiplying powers of x = Adding the exponents
            let res_exp = a_exp + b_exp;

            // Multiply the coefficients
            result[res_exp] = field.add(&result[res_exp], &field.mul(a, b));
        }
    }

    prune_highest_zero_coefficients::<F>(&mut result);

    Polynomial {
        field,
        coefficients: result,
    }
}

fn div<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    lhs.divrem(rhs).expect("must not divide by zero").0
}

fn rem<F: Field + Copy>(lhs: &Polynomial<F>, rhs: &Polynomial<F>) -> Polynomial<F> {
    lhs.divrem(rhs).expect("must not divide by zero").1
}
