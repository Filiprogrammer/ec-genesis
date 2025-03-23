use super::{DepressedCubicRoots, Field, FieldValue, SqrtResult};
use crate::random;
use std::ops::{Add, AddAssign, Div, Mul, Sub};

#[derive(Clone, Copy)]
pub struct RealField(());

#[derive(Clone, PartialEq)]
pub struct RealFieldValue {
    value: f64,
}

impl RealField {
    pub const fn new() -> Self {
        Self(())
    }

    pub fn value(&self, number: f64) -> RealFieldValue {
        RealFieldValue { value: number }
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
        Self::Value { value: 0.0 }
    }

    fn value(&self, number: u64) -> Self::Value {
        Self::Value {
            value: number as f64,
        }
    }

    fn random_value(&self) -> Self::Value {
        Self::Value {
            value: random::random() as f64,
        }
    }

    fn characteristic(&self) -> u64 {
        0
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
    fn is_identity_element(&self) -> bool {
        self.value == 0.0
    }

    fn add(&self, other: &Self) -> Self {
        Self {
            value: self.value + other.value,
        }
    }

    fn sub(&self, rhs: &Self) -> Self {
        Self {
            value: self.value - rhs.value,
        }
    }

    fn mul(&self, other: &Self) -> Self {
        Self {
            value: self.value * other.value,
        }
    }

    fn mul_factor(&self, factor: u32) -> Self {
        Self {
            value: factor as f64 * self.value,
        }
    }

    fn multiplicative_inverse(&self) -> Option<Self> {
        if self.value == 0.0 {
            None
        } else {
            Some(Self {
                value: 1.0 / self.value,
            })
        }
    }

    fn div(&self, rhs: &Self) -> Option<Self> {
        if rhs.is_identity_element() {
            None
        } else {
            Some(Self {
                value: self.value / rhs.value,
            })
        }
    }

    fn sqrt(&self) -> SqrtResult<RealField> {
        if self.value == 0.0 {
            return SqrtResult::One(Self { value: 0.0 });
        }

        let positive_root = self.value.sqrt();

        if positive_root.is_nan() {
            SqrtResult::None
        } else {
            SqrtResult::Two(
                Self {
                    value: positive_root,
                },
                Self {
                    value: -positive_root,
                },
            )
        }
    }

    fn cbrt(&self) -> Self {
        Self {
            value: self.value.cbrt(),
        }
    }
}

macro_rules! impl_real_field_value_operator {
    ($trait:ident, $function:ident, $output:ty) => {
        impl_real_field_value_operator! {
            $trait, $function, $output,
            (RealFieldValue, RealFieldValue),
            (RealFieldValue, &RealFieldValue)
        }
    };
    ($trait:ident, $function:ident, $output:ty, $( ($LHS:ty, $RHS:ty) ),+ $(,)?) => {
        $(
            impl $trait<$RHS> for $LHS {
                type Output = $output;
                fn $function(self, other: $RHS) -> Self::Output {
                    FieldValue::$function(&self, &other)
                }
            }
        )+
    };
}

impl_real_field_value_operator!(Add, add, RealFieldValue);
impl_real_field_value_operator!(Sub, sub, RealFieldValue);
impl_real_field_value_operator!(Mul, mul, RealFieldValue);
impl_real_field_value_operator!(Div, div, Option<RealFieldValue>);

impl AddAssign for RealFieldValue {
    fn add_assign(&mut self, other: Self) {
        self.value += other.value;
    }
}
