use super::u256::U256;
use super::uint::UInt;
use super::uint::{additive_op, impl_bigint_op};
use std::cmp::Ordering;
use std::ops::{Add, AddAssign, Mul, MulAssign, Sub, SubAssign};

pub type U512 = UInt<8>;

macro_rules! divrem_256_q256 {
    ($dividend:expr, $divisor:expr, $mu:expr) => {{
        let (lo, hi) = $dividend.into();
        assert!(&hi < $divisor);

        if $dividend < $divisor {
            return (U256::MIN, lo);
        }

        // q_hat = (x * mu) >> 512
        // q_hat is guaranteed to fit within 256 bits due to the earlier assert!(hi < DIVISOR).
        let (mut q, _) = $dividend.widening_mul(&$mu).1.into();

        // r_hat = x - q_hat * divisor
        let mut r = $dividend - Self::from(q.widening_mul($divisor));

        // In case of an approximation error, r_hat will be in the interval [divisor, 2*divisor).
        if &r >= $divisor {
            // Subtract divisor to bring remainder into the interval [0, divisor).
            r -= $divisor;
            // Increment quotient
            q += 1u64;
        }

        let (r, _) = r.into();
        (q, r)
    }};
}

impl U512 {
    // Wide multiplication using Karatsuba's algorithm for better performance
    pub const fn widening_mul(&self, other: &Self) -> (Self, Self) {
        let (al, ah) = self.into();
        let (bl, bh) = other.into();

        // z0 = al * bl
        let z0 = Self::from(al.widening_mul(&bl));

        // z2 = ah * bh
        let mut z2 = Self::from(ah.widening_mul(&bh));

        // z3 = (al + ah) * (bl + bh)
        let (al_plus_ah, acarry) = al.overflowing_add(&ah);
        let (bl_plus_bh, bcarry) = bl.overflowing_add(&bh);
        let mut z3 = al_plus_ah.widening_mul(&bl_plus_bh);
        if acarry {
            z3.1 = z3.1.wrapping_add(&bl_plus_bh);
        }
        if bcarry {
            z3.1 = z3.1.wrapping_add(&al_plus_ah);
        }

        // z1 = z3 - z2 - z0
        let (z1l, z1h) = Self::from(z3).wrapping_sub(&z2).wrapping_sub(&z0).into();

        // result = (z2 << 256) + (z1 << 128) + z0
        let (z0l, z0h) = z0.into();
        let (z0h, carry) = z0h.overflowing_add(&z1l);
        z2 += z1h + carry as u64;

        ((z0l, z0h).into(), z2)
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
    pub const fn divrem_256_q256_const<const DIVISOR: U256>(&self) -> (U256, U256) {
        let mu = const { U512DivisorU256::from(DIVISOR).mu };
        divrem_256_q256!(self, &DIVISOR, mu)
    }

    pub const fn divrem_256_q256(&self, divisor: &U512DivisorU256) -> (U256, U256) {
        let mu = &divisor.mu;
        let divisor = &divisor.divisor;
        divrem_256_q256!(self, divisor, mu)
    }
}

impl const From<U256> for U512 {
    fn from(value: U256) -> Self {
        let (a, b) = value.into();
        (a, b, 0, 0).into()
    }
}

impl const From<&U256> for U512 {
    fn from(value: &U256) -> Self {
        let (a, b) = value.into();
        (a, b, 0, 0).into()
    }
}

impl const From<(u128, u128, u128, u128)> for U512 {
    fn from(x: (u128, u128, u128, u128)) -> Self {
        Self([
            x.0 as u64,
            (x.0 >> 64) as u64,
            x.1 as u64,
            (x.1 >> 64) as u64,
            x.2 as u64,
            (x.2 >> 64) as u64,
            x.3 as u64,
            (x.3 >> 64) as u64,
        ])
    }
}

impl const From<(U256, U256)> for U512 {
    fn from(x: (U256, U256)) -> Self {
        Self([
            x.0 .0[0], x.0 .0[1], x.0 .0[2], x.0 .0[3], x.1 .0[0], x.1 .0[1], x.1 .0[2], x.1 .0[3],
        ])
    }
}

impl const From<U512> for (u128, u128, u128, u128) {
    fn from(value: U512) -> Self {
        (&value).into()
    }
}

impl const From<U512> for (U256, U256) {
    fn from(value: U512) -> Self {
        (&value).into()
    }
}

impl const From<&U512> for (u128, u128, u128, u128) {
    fn from(value: &U512) -> Self {
        (
            value.0[0] as u128 | ((value.0[1] as u128) << 64),
            value.0[2] as u128 | ((value.0[3] as u128) << 64),
            value.0[4] as u128 | ((value.0[5] as u128) << 64),
            value.0[6] as u128 | ((value.0[7] as u128) << 64),
        )
    }
}

impl const From<&U512> for (U256, U256) {
    fn from(value: &U512) -> Self {
        (
            U256::new([value.0[0], value.0[1], value.0[2], value.0[3]]),
            U256::new([value.0[4], value.0[5], value.0[6], value.0[7]]),
        )
    }
}

impl const PartialEq<U256> for U512 {
    fn eq(&self, other: &U256) -> bool {
        self.0[4..] == [0; 4] && (self.0[0..3] == other.0)
    }
}

impl const PartialOrd<U256> for U512 {
    fn partial_cmp(&self, other: &U256) -> Option<Ordering> {
        let mut i = 8;
        while i > 4 {
            i -= 1;

            if self.0[i] > 0 {
                return Some(Ordering::Greater);
            }
        }

        <(_, _)>::from(self).0.partial_cmp(other)
    }
}

impl const Add<&U256> for &U512 {
    type Output = U512;
    fn add(self, other: &U256) -> Self::Output {
        let mut result = U512::MIN;
        let (result, carry) = additive_op!(U256, carrying_add, self, other, result);
        assert!(!carry, "addition must not overflow");
        result
    }
}

impl const AddAssign<&U256> for U512 {
    fn add_assign(&mut self, other: &U256) {
        let carry = additive_op!(U256, carrying_add, self, *other).1;
        assert!(!carry, "addition must not overflow");
    }
}

impl_bigint_op!(U512, U256, Add, add, AddAssign, add_assign);

impl const Sub<&U256> for &U512 {
    type Output = U512;
    fn sub(self, other: &U256) -> Self::Output {
        let mut result = U512::MIN;
        let (result, borrow) = additive_op!(U256, borrowing_sub, self, *other, result);
        assert!(!borrow, "subtraction must not overflow");
        result
    }
}

impl const SubAssign<&U256> for U512 {
    fn sub_assign(&mut self, other: &U256) {
        let borrow = additive_op!(U256, borrowing_sub, self, *other).1;
        assert!(!borrow, "subtraction must not overflow");
    }
}

impl_bigint_op!(U512, U256, Sub, sub, SubAssign, sub_assign);

impl const Mul<&U256> for &U512 {
    type Output = U512;
    fn mul(self, other: &U256) -> Self::Output {
        // TODO: Implement this efficiently
        self.checked_mul(&other.into())
            .expect("multiplication must not overflow")
    }
}

impl const Mul<&U512> for &U512 {
    type Output = U512;
    fn mul(self, other: &U512) -> Self::Output {
        self.checked_mul(other).expect("multiplication must not overflow")
    }
}

impl const MulAssign<&U256> for U512 {
    fn mul_assign(&mut self, other: &U256) {
        // TODO: Implement this efficiently without allocating a new U512
        *self = &*self * other;
    }
}

impl const MulAssign<&Self> for U512 {
    fn mul_assign(&mut self, other: &Self) {
        // TODO: Implement this efficiently without allocating a new U512
        *self = self.checked_mul(other).expect("multiplication must not overflow");
    }
}

impl_bigint_op!(U512, U256, Mul, mul, MulAssign, mul_assign);
impl_bigint_op!(U512, U512, Mul, mul, MulAssign, mul_assign);

pub struct U512DivisorU256 {
    divisor: U256,
    mu: U512,
}

impl const From<U256> for U512DivisorU256 {
    fn from(divisor: U256) -> Self {
        let mu = div_2pow512_u256(&divisor);
        Self { divisor, mu }
    }
}

// mu = floor(2^512 / m)
const fn div_2pow512_u256(m: &U256) -> U512 {
    assert!(m > &1);

    // mu_hi = 2^256 / m
    let (mut mu_hi, r) = U256::MAX.divrem(m);
    if r + 1u64 == *m {
        mu_hi += 1u64;
    }

    let mut mu = U512::from((U256::MIN, mu_hi));

    // Use the Newton-Raphson method to find mu_lo.
    loop {
        // error = 2^512 - m * mu_approx
        let error = (&mu * m).wrapping_neg();

        // correction = (error * mu_approx) >> 512
        let (correction, _) = error.widening_mul(&mu).1.into();

        if correction.is_zero() {
            break;
        }

        // mu_approx += correction
        mu += correction;
    }

    mu
}

#[derive(Clone, Eq, PartialEq)]
pub struct NonZeroU512(U512);

impl NonZeroU512 {
    pub const fn new(n: U512) -> Option<Self> {
        if n.is_zero() {
            None
        } else {
            Some(Self(n))
        }
    }

    pub const fn get(self) -> U512 {
        self.0
    }
}

pub enum NonZeroU512WithInfinity {
    Finite(NonZeroU512),
    Infinity,
}
