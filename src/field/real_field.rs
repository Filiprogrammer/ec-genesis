use super::{DepressedCubicRoots, Field, FieldValue, SqrtResult};
use crate::random;

#[derive(Clone, Copy)]
pub struct RealField(());

#[derive(Clone, PartialEq)]
pub struct RealFieldValue {
    value: f64,
}

impl From<u64> for RealFieldValue {
    fn from(number: u64) -> Self {
        Self {
            value: number as f64,
        }
    }
}

impl From<f64> for RealFieldValue {
    fn from(value: f64) -> Self {
        Self { value }
    }
}

impl RealField {
    pub fn new() -> Self {
        Self(())
    }
}

impl Default for RealField {
    fn default() -> Self {
        Self::new()
    }
}

impl Field for RealField {
    type Value = RealFieldValue;

    fn identity_element(&self) -> Self::Value {
        RealFieldValue { value: 0.0 }
    }

    fn characteristic(&self) -> u64 {
        0
    }

    fn add(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: lhs.value + rhs.value,
        }
    }

    fn sub(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: lhs.value - rhs.value,
        }
    }

    fn mul(&self, lhs: &Self::Value, rhs: &Self::Value) -> Self::Value {
        Self::Value {
            value: lhs.value * rhs.value,
        }
    }

    fn mul_factor(&self, factor: u32, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: factor as f64 * n.value,
        }
    }

    fn multiplicative_inverse(&self, n: &Self::Value) -> Option<Self::Value> {
        if n.value == 0.0 {
            None
        } else {
            Some(Self::Value {
                value: 1.0 / n.value,
            })
        }
    }

    fn div(&self, lhs: &Self::Value, rhs: &Self::Value) -> Option<Self::Value> {
        if rhs.is_identity_element() {
            None
        } else {
            Some(Self::Value {
                value: lhs.value / rhs.value,
            })
        }
    }

    fn sqrt(&self, n: &Self::Value) -> SqrtResult<Self> {
        if n.value == 0.0 {
            return SqrtResult::One(Self::Value { value: 0.0 });
        }

        let positive_root = n.value.sqrt();

        if positive_root.is_nan() {
            SqrtResult::None
        } else {
            SqrtResult::Two(
                Self::Value {
                    value: positive_root,
                },
                Self::Value {
                    value: -positive_root,
                },
            )
        }
    }

    fn cbrt(&self, n: &Self::Value) -> Self::Value {
        Self::Value {
            value: n.value.cbrt(),
        }
    }

    // Find all values of x so that the following equation applies: 0 = x^3 + a*x + b
    fn solve_depressed_cubic(&self, a: &Self::Value, b: &Self::Value) -> DepressedCubicRoots<Self> {
        let a = a.value;
        let b = b.value;

        // Use Cardano's formula to solve the equation:
        // delta = (a/3)^3 + (b/2)^2
        let delta = (a / 3.0) * (a / 3.0) * (a / 3.0) + (b / 2.0) * (b / 2.0);

        if delta > 0.0 {
            // x = cbrt(-b/2 + sqrt(delta)) + cbrt(-b/2 - sqrt(delta))
            let delta_sqrt = delta.sqrt();
            let x = (-b / 2.0 + delta_sqrt).cbrt() + (-b / 2.0 - delta_sqrt).cbrt();
            DepressedCubicRoots::One(Self::Value { value: x })
        } else if delta == 0.0 {
            let temp = (b / 2.0).cbrt();

            if a == 0.0 && b == 0.0 {
                // x = -2 * cbrt(b/2)
                DepressedCubicRoots::One(Self::Value { value: -2.0 * temp })
            } else {
                // x1 = -2 * cbrt(b/2)
                // x2 = cbrt(b/2)
                DepressedCubicRoots::Two(
                    Self::Value { value: -2.0 * temp },
                    Self::Value { value: temp },
                )
            }
        } else {
            // if delta < 0
            // Casus irreducibilis
            // x1 = 2 * sqrt(-a/3) * cos(1/3 * acos((3b)/(2a) * sqrt(-3/a)))
            // x2 = 2 * sqrt(-a/3) * cos(1/3 * acos((3b)/(2a) * sqrt(-3/a)) + (2/3)*pi)
            // x3 = 2 * sqrt(-a/3) * cos(1/3 * acos((3b)/(2a) * sqrt(-3/a)) - (2/3)*pi)
            let temp1 = 2.0 * (-a / 3.0).sqrt();
            let temp2 = (((3.0 * b) / (2.0 * a)) * (-3.0 / a).sqrt()).acos();
            DepressedCubicRoots::Three(
                Self::Value {
                    value: temp1 * ((1.0 / 3.0) * temp2).cos(),
                },
                Self::Value {
                    value: temp1 * ((1.0 / 3.0) * temp2 + 2.0 * std::f64::consts::FRAC_PI_3).cos(),
                },
                Self::Value {
                    value: temp1 * ((1.0 / 3.0) * temp2 - 2.0 * std::f64::consts::FRAC_PI_3).cos(),
                },
            )
        }
    }
}

impl FieldValue<RealField> for RealFieldValue {
    fn random() -> Self {
        Self {
            value: random::random() as f64,
        }
    }

    fn is_identity_element(&self) -> bool {
        self.value == 0.0
    }
}
