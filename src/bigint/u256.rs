use super::i256::I256;
use std::cmp::Ordering;
use std::ops::{Add, AddAssign, BitAnd, BitAndAssign, Mul, MulAssign, Not, Sub, SubAssign};

#[derive(Clone, Debug)]
#[derive_const(Eq, PartialEq)]
pub struct U256([u64; 4]);

macro_rules! divrem_128_q128r128 {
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

macro_rules! additive_op {
    ($size:ident, $fn:ident, $lhs:expr, $rhs:expr, $result:expr) => {
        additive_op!(@impl $size, $fn, $lhs, $rhs, $result, false)
    };

    ($size:ident, $fn:ident, $lhs:expr, $rhs:expr) => {
        additive_op!(@impl $size, $fn, $lhs, $rhs, $lhs, true)
    };

    (@impl u64, $fn:ident, $lhs:expr, $rhs:expr, $result:expr, $assign:tt) => {{
        let mut carry;
        ($result.0[0], carry) = $lhs.0[0].$fn($rhs, false);
        let mut i = 1;
        while (!$assign || carry) && i < 4 {
            ($result.0[i], carry) = $lhs.0[i].$fn(0, carry);
            i += 1;
        }

        ($result, carry)
    }};

    (@impl u128, $fn:ident, $lhs:expr, $rhs:expr, $result:expr, $assign:tt) => {{
        let mut carry;
        ($result.0[0], carry) = $lhs.0[0].$fn($rhs as u64, false);
        ($result.0[1], carry) = $lhs.0[1].$fn(($rhs >> 64) as u64, carry);
        let mut i = 2;
        while (!$assign || carry) && (i < 4) {
            ($result.0[i], carry) = $lhs.0[i].$fn(0, carry);
            i += 1;
        }

        ($result, carry)
    }};

    (@impl U256, $fn:ident, $lhs:expr, $rhs:expr, $result:expr, $assign:tt) => {{
        let mut carry = false;
        let mut i = 0;
        while i < 4 {
            ($result.0[i], carry) = $lhs.0[i].$fn($rhs.0[i], carry);
            i += 1;
        }

        ($result, carry)
    }};
}

impl U256 {
    pub const MIN: Self = Self([0; 4]);
    pub const ONE: Self = 1u64.into();
    pub const MAX: Self = Self([u64::MAX; 4]);
    pub const BITS: u32 = 256;

    pub const fn new(words: [u64; 4]) -> Self {
        Self(words)
    }

    pub const fn is_zero(&self) -> bool {
        self.0 == [0; 4]
    }

    pub const fn cast_signed(self) -> I256 {
        I256::new(self.0)
    }

    pub const fn overflowing_add(&self, other: &Self) -> (Self, bool) {
        let mut result = Self::MIN;
        additive_op!(U256, carrying_add, self, other, result)
    }

    pub const fn wrapping_add(&self, other: &Self) -> Self {
        self.overflowing_add(other).0
    }

    pub const fn checked_add(&self, other: &Self) -> Option<Self> {
        match self.overflowing_add(other) {
            (result, false) => Some(result),
            (_, true) => None,
        }
    }

    pub const fn checked_add_signed(&self, other: &I256) -> Option<Self> {
        if other.is_negative() {
            self.checked_sub(&Self(other.0).wrapping_neg())
        } else {
            self.checked_add(&Self(other.0))
        }
    }

    pub const fn overflowing_sub(&self, other: &Self) -> (Self, bool) {
        let mut result = Self::MIN;
        additive_op!(U256, borrowing_sub, self, other, result)
    }

    pub const fn wrapping_sub(&self, other: &Self) -> Self {
        self.overflowing_sub(other).0
    }

    pub const fn checked_sub(&self, other: &Self) -> Option<Self> {
        match self.overflowing_sub(other) {
            (result, false) => Some(result),
            (_, true) => None,
        }
    }

    pub const fn checked_sub_signed(&self, other: &I256) -> Option<Self> {
        if other.is_negative() {
            self.checked_add(&Self(other.0).wrapping_neg())
        } else {
            self.checked_sub(&Self(other.0))
        }
    }

    pub const fn overflowing_neg(&self) -> (Self, bool) {
        let (result, overflow) = (!self).overflowing_add(&Self::ONE);
        (result, !overflow)
    }

    pub const fn wrapping_neg(&self) -> Self {
        self.overflowing_neg().0
    }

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
    pub const fn divrem_128_q128r128_const<const DIVISOR: u128>(&self) -> (u128, u128) {
        let mu = const { U256DivisorU128::from(DIVISOR).mu };
        divrem_128_q128r128!(self, DIVISOR, mu)
    }

    pub const fn divrem_128_q128r128(&self, divisor: &U256DivisorU128) -> (u128, u128) {
        let mu = &divisor.mu;
        let divisor = divisor.divisor;
        divrem_128_q128r128!(self, divisor, mu)
    }
}

impl const From<u64> for U256 {
    fn from(value: u64) -> Self {
        Self([value, 0, 0, 0])
    }
}

impl const From<u128> for U256 {
    fn from(value: u128) -> Self {
        Self([value as u64, (value >> 64) as u64, 0, 0])
    }
}

impl const From<(u128, u128)> for U256 {
    fn from(x: (u128, u128)) -> Self {
        Self([
            x.0 as u64,
            (x.0 >> 64) as u64,
            x.1 as u64,
            (x.1 >> 64) as u64,
        ])
    }
}

impl const TryFrom<usize> for U256 {
    type Error = std::num::TryFromIntError;
    fn try_from(value: usize) -> Result<Self, Self::Error> {
        Ok(Self::from((value.try_into()?, 0)))
    }
}

impl const TryFrom<U256> for u64 {
    type Error = ();
    fn try_from(value: U256) -> Result<Self, Self::Error> {
        (&value).try_into()
    }
}

impl const TryFrom<U256> for u128 {
    type Error = ();
    fn try_from(value: U256) -> Result<Self, Self::Error> {
        (&value).try_into()
    }
}

impl const From<U256> for (u128, u128) {
    fn from(value: U256) -> Self {
        (&value).into()
    }
}

impl const TryFrom<&U256> for u64 {
    type Error = ();
    fn try_from(value: &U256) -> Result<Self, Self::Error> {
        if value.0[1..] == [0; 3] {
            Ok(value.0[0])
        } else {
            Err(())
        }
    }
}

impl const TryFrom<&U256> for u128 {
    type Error = ();
    fn try_from(value: &U256) -> Result<Self, Self::Error> {
        if value.0[2..] == [0; 2] {
            Ok(value.0[0] as u128 | ((value.0[1] as u128) << 64))
        } else {
            Err(())
        }
    }
}

impl const From<&U256> for (u128, u128) {
    fn from(value: &U256) -> Self {
        (
            value.0[0] as u128 | ((value.0[1] as u128) << 64),
            value.0[2] as u128 | ((value.0[3] as u128) << 64),
        )
    }
}

impl const PartialEq<u64> for U256 {
    fn eq(&self, other: &u64) -> bool {
        self.0[1..] == [0; 3] && (&self.0[0] == other)
    }
}

impl const PartialOrd<u64> for U256 {
    fn partial_cmp(&self, other: &u64) -> Option<Ordering> {
        let mut i = 4;
        while i > 1 {
            i -= 1;

            if self.0[i] > 0 {
                return Some(Ordering::Greater);
            }
        }

        self.0[0].partial_cmp(other)
    }
}

impl const PartialEq<u128> for U256 {
    fn eq(&self, other: &u128) -> bool {
        self.0[2..] == [0; 2] && &(self.0[0] as u128 | ((self.0[1] as u128) << 64)) == other
    }
}

impl const PartialOrd<u128> for U256 {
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

impl const PartialOrd for U256 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        let mut i = 4;
        while i > 0 {
            i -= 1;

            if self.0[i] < other.0[i] {
                return Some(Ordering::Less);
            }

            if self.0[i] > other.0[i] {
                return Some(Ordering::Greater);
            }
        }

        Some(Ordering::Equal)
    }
}

// This macro assumes that the following is already implemented:
// - <&$size> for &U256
// - Assign<&$size> for U256
macro_rules! impl_bigint_op {
    ($size:ident, $trait:ident, $fn:ident, $assign_trait:ident, $assign_fn:ident) => {
        impl const $trait<$size> for U256 {
            type Output = U256;
            fn $fn(mut self, other: $size) -> Self::Output {
                self.$assign_fn(&other); // Forwards to Assign<&$size> for U256
                self
            }
        }

        impl const $trait<&$size> for U256 {
            type Output = U256;
            fn $fn(mut self, other: &$size) -> Self::Output {
                self.$assign_fn(other); // Forwards to Assign<&$size> for U256
                self
            }
        }

        impl const $assign_trait<$size> for U256 {
            fn $assign_fn(&mut self, other: $size) {
                self.$assign_fn(&other); // Forwards to Assign<&$size> for U256
            }
        }

        impl const $trait<$size> for &U256 {
            type Output = U256;
            fn $fn(self, other: $size) -> Self::Output {
                self.$fn(&other) // Forwards to <&$size> for &U256
            }
        }
    };
}

impl const Add<&u64> for &U256 {
    type Output = U256;
    fn add(self, other: &u64) -> Self::Output {
        let mut result = U256::MIN;
        let (result, carry) = additive_op!(u64, carrying_add, self, *other, result);
        assert!(!carry, "addition must not overflow");
        result
    }
}

impl const Add<&u128> for &U256 {
    type Output = U256;
    fn add(self, other: &u128) -> Self::Output {
        let mut result = U256::MIN;
        let (result, carry) = additive_op!(u128, carrying_add, self, *other, result);
        assert!(!carry, "addition must not overflow");
        result
    }
}

impl const Add<&U256> for &U256 {
    type Output = U256;
    fn add(self, other: &U256) -> Self::Output {
        self.checked_add(other).expect("addition must not overflow")
    }
}

impl const Add<&I256> for &U256 {
    type Output = U256;
    fn add(self, other: &I256) -> Self::Output {
        self.checked_add_signed(other).expect("addition must not overflow")
    }
}

impl const AddAssign<&u64> for U256 {
    fn add_assign(&mut self, other: &u64) {
        let carry = additive_op!(u64, carrying_add, self, *other).1;
        assert!(!carry, "addition must not overflow");
    }
}

impl const AddAssign<&u128> for U256 {
    fn add_assign(&mut self, other: &u128) {
        let carry = additive_op!(u128, carrying_add, self, *other).1;
        assert!(!carry, "addition must not overflow");
    }
}

impl const AddAssign<&Self> for U256 {
    fn add_assign(&mut self, other: &Self) {
        let carry = additive_op!(U256, carrying_add, self, other, self).1;
        assert!(!carry, "addition must not overflow");
    }
}

impl const AddAssign<&I256> for U256 {
    fn add_assign(&mut self, other: &I256) {
        // TODO: Implement this efficiently without allocating a new U256
        *self = self.checked_add_signed(other).expect("addition must not overflow");
    }
}

impl_bigint_op!(u64, Add, add, AddAssign, add_assign);
impl_bigint_op!(u128, Add, add, AddAssign, add_assign);
impl_bigint_op!(U256, Add, add, AddAssign, add_assign);
impl_bigint_op!(I256, Add, add, AddAssign, add_assign);

impl const Sub<&u64> for &U256 {
    type Output = U256;
    fn sub(self, other: &u64) -> Self::Output {
        let mut result = U256::MIN;
        let (result, borrow) = additive_op!(u64, borrowing_sub, self, *other, result);
        assert!(!borrow, "subtraction must not overflow");
        result
    }
}

impl const Sub<&u128> for &U256 {
    type Output = U256;
    fn sub(self, other: &u128) -> Self::Output {
        let mut result = U256::MIN;
        let (result, borrow) = additive_op!(u128, borrowing_sub, self, *other, result);
        assert!(!borrow, "subtraction must not overflow");
        result
    }
}

impl const Sub<&U256> for &U256 {
    type Output = U256;
    fn sub(self, other: &U256) -> Self::Output {
        self.checked_sub(other).expect("subtraction must not overflow")
    }
}

impl const Sub<&I256> for &U256 {
    type Output = U256;
    fn sub(self, other: &I256) -> Self::Output {
        self.checked_sub_signed(other).expect("subtraction must not overflow")
    }
}

impl const SubAssign<&u64> for U256 {
    fn sub_assign(&mut self, other: &u64) {
        let borrow = additive_op!(u64, borrowing_sub, self, *other).1;
        assert!(!borrow, "subtraction must not overflow");
    }
}

impl const SubAssign<&u128> for U256 {
    fn sub_assign(&mut self, other: &u128) {
        let borrow = additive_op!(u128, borrowing_sub, self, *other).1;
        assert!(!borrow, "subtraction must not overflow");
    }
}

impl const SubAssign<&Self> for U256 {
    fn sub_assign(&mut self, other: &Self) {
        let borrow = additive_op!(U256, borrowing_sub, self, other, self).1;
        assert!(!borrow, "subtraction must not overflow");
    }
}

impl const SubAssign<&I256> for U256 {
    fn sub_assign(&mut self, other: &I256) {
        if other.is_negative() {
            *self += U256::new(other.0).wrapping_neg();
        } else {
            *self -= U256(other.0);
        }
    }
}

impl_bigint_op!(u64, Sub, sub, SubAssign, sub_assign);
impl_bigint_op!(u128, Sub, sub, SubAssign, sub_assign);
impl_bigint_op!(U256, Sub, sub, SubAssign, sub_assign);
impl_bigint_op!(I256, Sub, sub, SubAssign, sub_assign);

impl const Mul<&u64> for &U256 {
    type Output = U256;
    fn mul(self, other: &u64) -> Self::Output {
        let mut result = U256::MIN;
        let mut carry = 0u64;
        let mut i = 0;
        while i < 4 {
            let (lo, hi) = self.0[i].widening_mul(*other);
            let (t, overflow) = lo.overflowing_add(carry);
            result.0[i] = t;
            carry = hi + overflow as u64;
            i += 1;
        }

        assert!(carry == 0, "multiplication must not overflow");
        result
    }
}

impl const Mul<&u128> for &U256 {
    type Output = U256;
    fn mul(self, other: &u128) -> Self::Output {
        let mut result = [0; 6];
        let mut i = 0;
        while i < 4 {
            let (lo, carry) = self.0[i].widening_mul(*other as u64);
            result[i] = lo;

            let (lo, hi) = self.0[i].widening_mul((other >> 64) as u64);
            let (t1, overflow1) = result[i + 1].overflowing_add(lo);
            let (t2, overflow2) = t1.overflowing_add(carry);
            result[i + 1] = t2;
            result[i + 2] += hi + overflow1 as u64 + overflow2 as u64;
            i += 1;
        }

        let [a, b, c, d, e, f] = result;
        assert!(e == 0 && f == 0);
        U256([a, b, c, d])
    }
}

impl const Mul<&U256> for &U256 {
    type Output = U256;
    fn mul(self, other: &U256) -> Self::Output {
        self.checked_mul(other).expect("multiplication must not overflow")
    }
}

impl const MulAssign<&u64> for U256 {
    fn mul_assign(&mut self, other: &u64) {
        let mut carry = 0u64;
        let mut i = 0;
        while i < 4 {
            let (lo, hi) = self.0[i].widening_mul(*other);
            let (t, overflow) = lo.overflowing_add(carry);
            self.0[i] = t;
            carry = hi + overflow as u64;
            i += 1;
        }

        assert!(carry == 0, "multiplication must not overflow");
    }
}

impl const MulAssign<&u128> for U256 {
    fn mul_assign(&mut self, other: &u128) {
        // TODO: Implement this efficiently without allocating a new U256
        *self = &*self * other;
    }
}

impl const MulAssign<&Self> for U256 {
    fn mul_assign(&mut self, other: &Self) {
        // TODO: Implement this efficiently without allocating a new U256
        *self = self.checked_mul(other).expect("multiplication must not overflow");
    }
}

impl_bigint_op!(u64, Mul, mul, MulAssign, mul_assign);
impl_bigint_op!(u128, Mul, mul, MulAssign, mul_assign);
impl_bigint_op!(U256, Mul, mul, MulAssign, mul_assign);

// TODO: This could be moved to a macro
impl const BitAnd<u64> for U256 {
    type Output = u64;
    fn bitand(self, other: u64) -> Self::Output {
        &self & other
    }
}

// TODO: This could be moved to a macro
impl const BitAnd<u128> for U256 {
    type Output = u128;
    fn bitand(self, other: u128) -> Self::Output {
        &self & other
    }
}

impl const BitAnd<u64> for &U256 {
    type Output = u64;
    fn bitand(self, other: u64) -> Self::Output {
        self.0[0] & other
    }
}

impl const BitAnd<u128> for &U256 {
    type Output = u128;
    fn bitand(self, other: u128) -> Self::Output {
        (self.0[0] as u128 | ((self.0[1] as u128) << 64)) & other
    }
}

impl const BitAnd<&U256> for &U256 {
    type Output = U256;
    fn bitand(self, other: &U256) -> Self::Output {
        let mut result = U256::MIN;
        let mut i = 0;
        while i < 4 {
            result.0[i] = self.0[i] & other.0[i];
            i += 1;
        }
        result
    }
}

impl const BitAndAssign<u64> for U256 {
    fn bitand_assign(&mut self, other: u64) {
        self.0[0] &= other;
        self.0[1] = 0;
        self.0[2] = 0;
        self.0[3] = 0;
    }
}

impl const BitAndAssign<u128> for U256 {
    fn bitand_assign(&mut self, other: u128) {
        self.0[0] &= other as u64;
        self.0[1] &= (other >> 64) as u64;
        self.0[2] = 0;
        self.0[3] = 0;
    }
}

impl const BitAndAssign<&Self> for U256 {
    fn bitand_assign(&mut self, other: &Self) {
        let mut i = 0;
        while i < 4 {
            self.0[i] &= other.0[i];
            i += 1;
        }
    }
}

impl_bigint_op!(U256, BitAnd, bitand, BitAndAssign, bitand_assign);

impl const Not for U256 {
    type Output = U256;
    fn not(mut self) -> Self::Output {
        self.0[0] = !self.0[0];
        self.0[1] = !self.0[1];
        self.0[2] = !self.0[2];
        self.0[3] = !self.0[3];
        self
    }
}

impl const Not for &U256 {
    type Output = U256;
    fn not(self) -> Self::Output {
        U256([!self.0[0], !self.0[1], !self.0[2], !self.0[3]])
    }
}

pub struct U256DivisorU128 {
    divisor: u128,
    mu: U256,
}

impl const From<u128> for U256DivisorU128 {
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
