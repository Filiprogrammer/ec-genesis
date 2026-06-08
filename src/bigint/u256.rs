use super::u512::U512;
use super::uint::{NonZeroUInt, NonZeroUIntWithInfinity, UInt};
use crate::impl_ops_forward;
use std::ops::{Mul, MulAssign};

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
        let (mut q, _) = $dividend.carrying_mul(&$mu, &Self::MIN).1.into();

        // r_hat = x - q_hat * divisor
        let mut r = $dividend - Self::from(q.carrying_mul($divisor, 0));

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
    #[inline(always)]
    pub const fn carrying_mul(&self, other: &Self, carry: &Self) -> (Self, Self) {
        let (carry_lo, carry_hi) = carry.into();
        let mut result = [carry_lo, carry_hi, 0, 0];
        for i in 0..2 {
            let a = self.0[i * 2] as u128 | ((self.0[i * 2 + 1] as u128) << 64);
            let mut carry = 0;
            for j in 0..2 {
                let b = other.0[j * 2] as u128 | ((other.0[j * 2 + 1] as u128) << 64);
                (result[i + j], carry) = a.carrying_mul_add(b, carry, result[i + j]);
            }

            result[2 + i] += carry;
        }

        let [a, b, c, d] = result;
        ((a, b).into(), (c, d).into())
    }

    #[inline]
    pub const fn widening_mul(&self, other: &Self) -> U512 {
        self.carrying_mul(other, &Self::MIN).into()
    }

    pub const fn wrapping_mul(&self, other: &Self) -> Self {
        self.carrying_mul(other, &Self::MIN).0
    }

    pub const fn checked_mul(&self, other: &Self) -> Option<Self> {
        let (lo, hi) = self.carrying_mul(other, &Self::MIN);
        if hi.is_zero() { Some(lo) } else { None }
    }

    // Narrowing Barrett reduction/division with precalculated mu
    pub const fn divrem_128_q128_const<const DIVISOR: U256>(&self) -> (u128, u128) {
        let mu = const { U256DivisorU128::from(<(_, _)>::from(DIVISOR).0).mu };
        divrem_128_q128!(self, u128::try_from(DIVISOR).ok().unwrap(), mu)
    }

    pub const fn divrem_128_q128(&self, divisor: &U256DivisorU128) -> (u128, u128) {
        let mu = &divisor.mu;
        let divisor = divisor.divisor;
        divrem_128_q128!(self, divisor, mu)
    }

    pub const fn isqrt(&self) -> u128 {
        // TODO: Simplify to `let mut op = self.clone();` once array has [const] Clone
        let mut op = Self::from(<(u128, u128)>::from(self));
        let mut result = U256::MIN;
        let mut one = U256::ONE << (self.ilog2() & !1);

        while !one.is_zero() {
            if op >= &result + &one {
                op -= &result + &one;
                result = (result >> 1) + &one;
            } else {
                result >>= 1;
            }
            one >>= 2;
        }

        result.try_into().ok().unwrap()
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

impl_ops_forward!(commutative const U256, _, _, Mul, mul, MulAssign, mul_assign);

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
        let (correction, _) = error.carrying_mul(&mu, &U256::MIN).1.into();

        if correction == 0 {
            break;
        }

        // mu_approx += correction
        mu += correction;
    }

    mu
}

pub type NonZeroU256 = NonZeroUInt<4>;
pub type NonZeroU256WithInfinity = NonZeroUIntWithInfinity<4>;
