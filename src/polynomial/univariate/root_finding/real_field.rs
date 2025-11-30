use super::super::UnivariatePolynomial;
use super::FindRoots;
use crate::field::real_field::{RealField, RealFieldValue};
use crate::field::{FieldValue, SqrtResult};
use std::f64::consts::FRAC_PI_3;

impl FindRoots<RealField> for UnivariatePolynomial<RealField> {
    fn roots(&self) -> Vec<RealFieldValue> {
        let field = RealField::new();

        match &self.coefficients()[..] {
            [c] => {
                if c.is_additive_identity() {
                    vec![RealFieldValue::ADDITIVE_IDENTITY]
                } else {
                    vec![]
                }
            }
            // 0 = bx + c
            [c, b] => vec![-(c / b).expect("leading coefficient of polynomial must not be zero")],
            [c, b, a] => {
                // 0 = ax^2 + bx + c
                // x = (-b +- sqrt(b^2 - 4ac)) / 2a
                let two_a_inv = (a + a)
                    .multiplicative_inverse()
                    .expect("leading coefficient of polynomial must not be zero");

                match ((b * b) - (a * c).mul_factor(4)).sqrt() {
                    SqrtResult::Two(v1, v2) => vec![(v1 - b) * &two_a_inv, (v2 - b) * two_a_inv],
                    SqrtResult::One(v) => vec![(v - b) * two_a_inv],
                    SqrtResult::None => vec![],
                }
            }
            [q, p, RealFieldValue::ADDITIVE_IDENTITY, leading_coefficient] => {
                let leading_coefficient_inverse = leading_coefficient
                    .multiplicative_inverse()
                    .expect("leading coefficient of polynomial must not be zero");
                let q = q * &leading_coefficient_inverse;
                let p = p * leading_coefficient_inverse;
                // Use Cardano's formula to solve the equation:
                // delta = (p/3)^3 + (q/2)^2
                let third = (RealFieldValue::MULTIPLICATIVE_IDENTITY / field.value(3.0)).unwrap();
                let half = (RealFieldValue::MULTIPLICATIVE_IDENTITY / field.value(2.0)).unwrap();
                let p_third = &p * &third;
                let q_half = &q * half;
                let delta = &p_third * &p_third * &p_third + &q_half * &q_half;

                match delta.sqrt() {
                    SqrtResult::Two(delta_sqrt, _) => {
                        // delta > 0
                        vec![(&delta_sqrt - &q_half).cbrt() + (-delta_sqrt - q_half).cbrt()]
                    }
                    SqrtResult::One(_) => {
                        // delta = 0
                        let x2 = q_half.cbrt();
                        let x1 = -x2.mul_factor(2);

                        if p.is_additive_identity() && q.is_additive_identity() {
                            // x = -2 * cbrt(q/2)
                            vec![x1]
                        } else {
                            // x1 = -2 * cbrt(q/2)
                            // x2 = cbrt(q/2)
                            vec![x1, x2]
                        }
                    }
                    SqrtResult::None => {
                        // delta < 0 (Casus irreducibilis)
                        // x1 = 2 * sqrt(-p/3) * cos(1/3 * acos((3q)/(2p) * sqrt(-3/p)))
                        // x2 = 2 * sqrt(-p/3) * cos(1/3 * acos((3q)/(2p) * sqrt(-3/p)) + (2/3)*pi)
                        // x3 = 2 * sqrt(-p/3) * cos(1/3 * acos((3q)/(2p) * sqrt(-3/p)) - (2/3)*pi)
                        let temp1 = match (-p_third).sqrt() {
                            SqrtResult::Two(v, _) | SqrtResult::One(v) => v.mul_factor(2),
                            SqrtResult::None => unreachable!(),
                        };
                        let temp2 = match (field.value(-3.0) / &p).expect("p != 0").sqrt() {
                            SqrtResult::Two(v, _) | SqrtResult::One(v) => {
                                (v * (q.mul_factor(3) / p.mul_factor(2)).expect("p != 0")).acos()
                            }
                            SqrtResult::None => unreachable!(),
                        };
                        vec![
                            &temp1 * (&third * &temp2).cos(),
                            &temp1 * (&third * &temp2 + field.value(2.0 * FRAC_PI_3)).cos(),
                            temp1 * (third * temp2 - field.value(2.0 * FRAC_PI_3)).cos(),
                        ]
                    }
                }
            }
            _ => todo!(),
        }
    }
}
