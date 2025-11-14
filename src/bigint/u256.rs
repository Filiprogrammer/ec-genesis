use super::uint::UInt;
use super::uint::{additive_op, impl_bigint_op};
use std::cmp::Ordering;
use std::ops::{Mul, MulAssign, Sub, SubAssign};

pub type U256 = UInt<4>;

macro_rules! divrem_128_q128 {
    ($dividend:expr, $divisor:expr, $mu:expr) => {{
        let (lo, hi) = $dividend.into();
        assert!(hi < $divisor);

        if $dividend < &$divisor {
            return (0, lo);
        }

        // q_hat = (x * mu) >> 256
        // q_hat is guaranteed to fit within 128 bits due to the earlier assert!(hi < DIVISOR).
        let (mut q, _) = $dividend.widening_mul(&$mu).1.into();

        // r_hat = x - q_hat * divisor
        let mut r = $dividend - Self::from(q.widening_mul($divisor));

        // In case of an approximation error, r_hat will be in the interval [divisor, 2*divisor).
        if r >= $divisor {
            // Subtract divisor to bring remainder into the interval [0, divisor).
            r -= $divisor;
            // Increment quotient
            q += 1;
        }

        let (r, _) = r.into();
        (q, r)
    }};
}

impl U256 {
    pub const fn widening_mul(&self, other: &Self) -> (Self, Self) {
        let mut result = [0u128; 4];
        let mut i = 0;
        while i < 2 {
            let mut carry = 0;
            let mut j = 0;
            while j < 2 {
                let a = self.0[i * 2] as u128 | ((self.0[i * 2 + 1] as u128) << 64);
                let b = other.0[j * 2] as u128 | ((other.0[j * 2 + 1] as u128) << 64);
                let (lo, hi) = a.widening_mul(b);
                let (t1, overflow1) = result[i + j].overflowing_add(lo);
                let (t2, overflow2) = t1.overflowing_add(carry);
                result[i + j] = t2;
                carry = hi + overflow1 as u128 + overflow2 as u128;

                j += 1;
            }

            result[2 + i] += carry;
            i += 1;
        }

        let [a, b, c, d] = result;
        ((a, b).into(), (c, d).into())
    }

    pub const fn wrapping_mul(&self, other: &Self) -> Self {
        self.widening_mul(other).0
    }

    pub const fn checked_mul(&self, other: &Self) -> Option<Self> {
        let (lo, hi) = self.widening_mul(other);
        if hi.is_zero() {
            Some(lo)
        } else {
            None
        }
    }

    // Narrowing Barrett reduction/division with precalculated mu
    pub const fn divrem_128_q128_const<const DIVISOR: u128>(&self) -> (u128, u128) {
        let mu = const { U256DivisorU128::from(DIVISOR).mu };
        divrem_128_q128!(self, DIVISOR, mu)
    }

    pub const fn divrem_128_q128(&self, divisor: &U256DivisorU128) -> (u128, u128) {
        let mu = &divisor.mu;
        let divisor = divisor.divisor;
        divrem_128_q128!(self, divisor, mu)
    }
}

const impl From<U256> for (u128, u128) {
    fn from(value: U256) -> Self {
        (&value).into()
    }
}

const impl From<&U256> for (u128, u128) {
    fn from(value: &U256) -> Self {
        (
            value.0[0] as u128 | ((value.0[1] as u128) << 64),
            value.0[2] as u128 | ((value.0[3] as u128) << 64),
        )
    }
}

const impl PartialOrd<u128> for U256 {
    fn partial_cmp(&self, other: &u128) -> Option<Ordering> {
        let mut i = 4;
        while i > 2 {
            i -= 1;

            if self.0[i] > 0 {
                return Some(Ordering::Greater);
            }
        }

        (self.0[0] as u128 | ((self.0[1] as u128) << 64)).partial_cmp(other)
    }
}

const impl Sub<&U256> for &U256 {
    type Output = U256;
    fn sub(self, other: &U256) -> Self::Output {
        self.checked_sub(other).expect("subtraction must not overflow")
    }
}

const impl SubAssign<&u128> for U256 {
    fn sub_assign(&mut self, other: &u128) {
        let borrow = additive_op!(u128, borrowing_sub, self, *other).1;
        assert!(!borrow, "subtraction must not overflow");
    }
}

impl_bigint_op!(U256, u128, Sub, sub, SubAssign, sub_assign);
impl_bigint_op!(U256, U256, Sub, sub, SubAssign, sub_assign);

const impl Mul<&U256> for &U256 {
    type Output = U256;
    fn mul(self, other: &U256) -> Self::Output {
        self.checked_mul(other).expect("multiplication must not overflow")
    }
}

const impl MulAssign<&Self> for U256 {
    fn mul_assign(&mut self, other: &Self) {
        // TODO: Implement this efficiently without allocating a new U256
        *self = &*self * other;
    }
}

impl_bigint_op!(U256, U256, Mul, mul, MulAssign, mul_assign);

pub struct U256DivisorU128 {
    divisor: u128,
    mu: U256,
}

const impl From<u128> for U256DivisorU128 {
    fn from(divisor: u128) -> Self {
        Self {
            divisor,
            mu: div_2pow256_u128(divisor),
        }
    }
}

// mu = floor(2^256 / m)
const fn div_2pow256_u128(m: u128) -> U256 {
    assert!(m > 1);

    // mu_hi = 2^128 / m
    let mut mu_hi = u128::MAX / m;
    if (u128::MAX % m) + 1 == m {
        mu_hi += 1;
    }

    let mut mu = U256::from((0, mu_hi));

    // Use the Newton-Raphson method to find mu_lo.
    loop {
        // error = 2^256 - m * mu_approx
        let error = mu.wrapping_mul(&m.into()).wrapping_neg();

        // correction = (error * mu_approx) >> 256
        let (correction, _) = error.widening_mul(&mu).1.into();

        if correction == 0 {
            break;
        }

        // mu_approx += correction
        mu += correction;
    }

    mu
}

#[derive(Clone, Eq, PartialEq)]
pub struct NonZeroU256(U256);

impl NonZeroU256 {
    pub const fn new(n: U256) -> Option<Self> {
        if n.is_zero() {
            None
        } else {
            Some(Self(n))
        }
    }

    pub const fn get(self) -> U256 {
        self.0
    }
}

pub enum NonZeroU256WithInfinity {
    Finite(NonZeroU256),
    Infinity,
}
