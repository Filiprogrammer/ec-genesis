use super::int::Int;
use crate::impl_operator;
use std::cmp::Ordering;
use std::fmt::{Display, LowerHex, Write};
use std::marker::ConstParamTy;
use std::ops::{
    Add, AddAssign, BitAnd, BitAndAssign, Div, DivAssign, Mul, MulAssign, Not, Rem, RemAssign, Shl,
    ShlAssign, Shr, ShrAssign, Sub, SubAssign,
};

#[derive(Clone, ConstParamTy, Debug, Hash)]
#[derive_const(Eq, PartialEq)]
// N is expected to be at least 4
pub struct UInt<const N: usize>(pub(super) [u64; N]);

impl<const N: usize> Display for UInt<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        let (quotient, remainder) = self.divrem_64(10000000000000000000);

        if !quotient.is_zero() {
            Display::fmt(&quotient, f)?;
            write!(f, "{:019}", remainder)
        } else {
            write!(f, "{}", remainder)
        }
    }
}

impl<const N: usize> LowerHex for UInt<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        if let Some(i) = self.checked_ilog2pow64() {
            let mut hex_string = format!("{:x}", self.0[i as usize]);

            for x in self.0[..i as usize].iter().rev() {
                write!(hex_string, "{:016x}", x)?;
            }

            f.pad_integral(true, "0x", &hex_string)
        } else {
            f.pad_integral(true, "0x", "0")
        }
    }
}

macro_rules! additive_op {
    (u64, $fn:ident, $lhs:expr, $rhs:expr, $result:expr) => {
        additive_op!(@impl u64, $fn, $lhs, $rhs, $result, false)
    };

    (u64, $fn:ident, $lhs:expr, $rhs:expr) => {
        additive_op!(@impl u64, $fn, $lhs, $rhs, $lhs, true)
    };

    (u128, $fn:ident, $lhs:expr, $rhs:expr, $result:expr) => {
        additive_op!(@impl u128, $fn, $lhs, $rhs, $result, false)
    };

    (u128, $fn:ident, $lhs:expr, $rhs:expr) => {
        additive_op!(@impl u128, $fn, $lhs, $rhs, $lhs, true)
    };

    ($size:ty, $fn:ident, $lhs:expr, $rhs:expr, $result:expr) => {
        additive_op!(@impl $size, $fn, $lhs, $rhs, $result, false)
    };

    ($size:ty, $fn:ident, $lhs:expr, $rhs:expr) => {
        additive_op!(@impl $size, $fn, $lhs, $rhs, $lhs, true)
    };

    (@impl u64, $fn:ident, $lhs:expr, $rhs:expr, $result:expr, $assign:literal) => {{
        let mut carry;
        ($result.0[0], carry) = $lhs.0[0].$fn($rhs, false);
        let mut i = 1;
        while (!$assign || carry) && i < $lhs.0.len() {
            ($result.0[i], carry) = $lhs.0[i].$fn(0, carry);
            i += 1;
        }

        ($result, carry)
    }};

    (@impl u128, $fn:ident, $lhs:expr, $rhs:expr, $result:expr, $assign:literal) => {{
        let mut carry;
        ($result.0[0], carry) = $lhs.0[0].$fn($rhs as u64, false);
        ($result.0[1], carry) = $lhs.0[1].$fn(($rhs >> 64) as u64, carry);
        let mut i = 2;
        while (!$assign || carry) && i < $lhs.0.len() {
            ($result.0[i], carry) = $lhs.0[i].$fn(0, carry);
            i += 1;
        }

        ($result, carry)
    }};

    (@impl $size:ty, $fn:ident, $lhs:expr, $rhs:expr, $result:expr, $assign:literal) => {{
        let mut carry = false;
        let mut i = 0usize;
        while i < (<$size>::BITS / 64) as usize {
            ($result.0[i], carry) = $lhs.0[i].$fn($rhs.0[i], carry);
            i += 1;
        }
        while (!$assign || carry) && i < $lhs.0.len() {
            ($result.0[i], carry) = $lhs.0[i].$fn(0, carry);
            i += 1;
        }

        ($result, carry)
    }};
}

pub(super) use additive_op;

impl<const N: usize> UInt<N> {
    pub const MIN: Self = Self([0; N]);
    pub const ONE: Self = 1.into();
    pub const MAX: Self = Self([u64::MAX; N]);
    pub const BITS: u32 = (N * 64) as u32;

    pub const fn new(words: [u64; N]) -> Self {
        Self(words)
    }

    pub const fn is_zero(&self) -> bool {
        self.0 == [0; N]
    }

    pub const fn cast_signed(self) -> Int<N> {
        Int::<N>::new(self.0)
    }

    pub const fn overflowing_add(&self, other: &Self) -> (Self, bool) {
        let mut result = Self::MIN;
        additive_op!(UInt<N>, carrying_add, self, other, result)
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

    pub const fn checked_add_signed(&self, other: &Int<N>) -> Option<Self> {
        if other.is_negative() {
            self.checked_sub(&Self(other.0).wrapping_neg())
        } else {
            self.checked_add(&Self(other.0))
        }
    }

    pub const fn overflowing_sub(&self, other: &Self) -> (Self, bool) {
        let mut result = Self::MIN;
        additive_op!(UInt<N>, borrowing_sub, self, other, result)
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

    pub const fn checked_sub_signed(&self, other: &Int<N>) -> Option<Self> {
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

    const fn divrem_64(&self, divisor: u64) -> (Self, u64) {
        let mut qoutient = Self::MIN;
        let mut remainder = 0;
        let mut i = N;
        while i > 0 {
            i -= 1;
            let x = (self.0[i] as u128) | ((remainder as u128) << 64);
            let y = divisor as u128;
            qoutient.0[i] = (x / y) as u64;
            remainder = (x % y) as u64;
        }
        (qoutient, remainder)
    }

    const fn divrem_knuth(&self, divisor: &Self, n: usize, m: usize) -> (Self, Self) {
        // D0: Define
        // Let U be the dividend (numerator) of m+n words
        // Let V be the divisor (denominator) of n words, with a non-zero most significant word
        // n > 1
        // Let B = 2^64 be the base (radix) of the words
        assert!(n > 1);
        let u0 = self;
        // TODO: Simplify to `let mut v0 = divisor.clone();` once array has [const] Clone
        let mut v0 = Self([0; N]);
        let mut i = 0;
        while i < N {
            v0.0[i] = divisor.0[i];
            i += 1;
        }

        // D1: Normalize
        // Count the number of leading zero bits of V[n - 1]
        // Left-shift U and V by that number
        // The most significant bit of V[n - 1] will be set.
        // U might overflow by one word. Do not discard that word.
        let shift = v0.0[n - 1].leading_zeros();
        v0 <<= shift;
        let v = v0.0;

        // u = u0 << shift
        // TODO: Simplify to `let mut u = [0u64; N + 1]` once feature(min_generic_const_args, generic_const_args, inherent_associated_types) is ready
        let mut u = [0u64; 9];
        let mut carry = 0;
        let mut i = 0;
        while i < (m + n) {
            u[i] = (u0.0[i] << shift) | carry;
            carry = u0.0[i].unbounded_shr(64 - shift);
            i += 1;
        }
        u[m + n] = carry;

        let mut q = [0u64; N];

        // D2: Initialize j
        let mut j = m;
        loop {
            // D3: Calculate q_hat
            // q_hat = ((u[n + j] << 64) | u[n - 1 + j]) / v[n - 1];
            let temp = (u[n - 1 + j] as u128) | ((u[n + j] as u128) << 64);
            let mut q_hat = temp / v[n - 1] as u128;
            let mut r_hat = (temp % v[n - 1] as u128) as u64;

            // Test if (q_hat == B) or (q_hat * v[n - 2]) > (r_hat * b + u[n - 2 + j])
            while (q_hat == (1 << 64))
                || ((q_hat * v[n - 2] as u128) > (((r_hat as u128) << 64) | u[n - 2 + j] as u128))
            {
                q_hat -= 1;
                if let Some(r_hat_added) = r_hat.checked_add(v[n - 1]) {
                    r_hat = r_hat_added;
                } else {
                    break;
                }
            }
            let q_hat = q_hat as u64;

            // D4: Multiply and subtract
            let mut borrow = 0;
            let mut i = 0;
            while i < n {
                let (prod_lo, prod_hi) = q_hat.widening_mul(v[i]);
                let (t1, overflow1) = u[i + j].overflowing_sub(prod_lo);
                let (t2, overflow2) = t1.overflowing_sub(borrow);
                u[i + j] = t2;
                borrow = prod_hi + overflow1 as u64 + overflow2 as u64;
                i += 1;
            }

            let (sub, overflow) = u[n + j].overflowing_sub(borrow);
            u[n + j] = sub;

            // D5: Test remainder
            q[j] = q_hat;

            if overflow {
                // D6: Add back
                q[j] -= 1;
                let mut carry = false;
                let mut i = 0;
                while i < n {
                    (u[i + j], carry) = u[i + j].carrying_add(v[i], carry);
                    i += 1;
                }

                u[n + j] += carry as u64;
            }

            // D7: Loop on j
            if let Some(j_dec) = j.checked_sub(1) {
                j = j_dec;
            } else {
                break;
            }
        }

        // D8: Unnormalize
        let mut remainder = [0u64; N];
        let mut remainder_carry = 0;
        let mut i = n;
        while i > 0 {
            i -= 1;
            let u_i_shifted = (u[i] >> shift) | remainder_carry;
            remainder_carry = u[i].unbounded_shl(64 - shift);
            remainder[i] = u_i_shifted;
        }

        (Self(q), Self(remainder))
    }

    pub const fn divrem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "must not divide by zero");

        if self < divisor {
            // TODO: Simplify to `return (Self::MIN, self.clone());` once array has [const] Clone
            let mut r = Self([0; N]);
            let mut i = 0;
            while i < N {
                r.0[i] = self.0[i];
                i += 1;
            }
            return (Self::MIN, r);
        }

        let dividend_ilog2pow64 = self.ilog2pow64();
        let divisor_ilog2pow64 = divisor.ilog2pow64();
        if divisor_ilog2pow64 == 0 {
            let (q, r) = self.divrem_64(divisor.0[0]);
            (q, (r as u128).into())
        } else {
            let n = divisor_ilog2pow64 as usize + 1;
            let m = dividend_ilog2pow64 as usize + 1 - n;
            self.divrem_knuth(divisor, n, m)
        }
    }

    const fn checked_ilog2pow64(&self) -> Option<u32> {
        let mut i = N;
        while i > 0 {
            i -= 1;

            if self.0[i] != 0 {
                return Some(i as u32);
            }
        }

        None
    }

    const fn ilog2pow64(&self) -> u32 {
        self.checked_ilog2pow64()
            .expect("argument of integer logarithm must be positive")
    }

    pub const fn checked_ilog2(&self) -> Option<u32> {
        if let Some(i) = self.checked_ilog2pow64() {
            Some(64 * i + self.0[i as usize].ilog2())
        } else {
            None
        }
    }

    pub const fn ilog2(&self) -> u32 {
        self.checked_ilog2()
            .expect("argument of integer logarithm must be positive")
    }

    pub const fn bit(&self, index: u32) -> bool {
        self.0[(index / 64) as usize] & (1 << (index % 64)) != 0
    }
}

const impl<const N: usize> From<bool> for UInt<N> {
    fn from(value: bool) -> Self {
        let mut result = Self([0; N]);
        result.0[0] = value.into();
        result
    }
}

const impl<const N: usize> From<u128> for UInt<N> {
    fn from(value: u128) -> Self {
        let mut result = Self([0; N]);
        result.0[0] = value as u64;
        result.0[1] = (value >> 64) as u64;
        result
    }
}

const impl<const N: usize> From<(u128, u128)> for UInt<N> {
    fn from(x: (u128, u128)) -> Self {
        let mut result = Self([0; N]);
        result.0[0] = x.0 as u64;
        result.0[1] = (x.0 >> 64) as u64;
        result.0[2] = x.1 as u64;
        result.0[3] = (x.1 >> 64) as u64;
        result
    }
}

const impl<const N: usize> TryFrom<usize> for UInt<N> {
    type Error = std::num::TryFromIntError;
    fn try_from(value: usize) -> Result<Self, Self::Error> {
        Ok(Self::from((value.try_into()?, 0)))
    }
}

const impl<const N: usize> TryFrom<UInt<N>> for u32 {
    type Error = ();
    fn try_from(value: UInt<N>) -> Result<Self, Self::Error> {
        (&value).try_into()
    }
}

const impl<const N: usize> TryFrom<UInt<N>> for u64 {
    type Error = ();
    fn try_from(value: UInt<N>) -> Result<Self, Self::Error> {
        (&value).try_into()
    }
}

const impl<const N: usize> TryFrom<UInt<N>> for u128 {
    type Error = ();
    fn try_from(value: UInt<N>) -> Result<Self, Self::Error> {
        (&value).try_into()
    }
}

const impl<const N: usize> TryFrom<UInt<N>> for usize {
    type Error = ();
    fn try_from(value: UInt<N>) -> Result<Self, Self::Error> {
        (&value).try_into()
    }
}

const impl<const N: usize> TryFrom<&UInt<N>> for u32 {
    type Error = ();
    fn try_from(value: &UInt<N>) -> Result<Self, Self::Error> {
        if value.0[0] >> 32 == 0 && value.0[1..] == [0; N][1..] {
            Ok(value.0[0] as u32)
        } else {
            Err(())
        }
    }
}

const impl<const N: usize> TryFrom<&UInt<N>> for u64 {
    type Error = ();
    fn try_from(value: &UInt<N>) -> Result<Self, Self::Error> {
        if value.0[1..] == [0; N][1..] {
            Ok(value.0[0])
        } else {
            Err(())
        }
    }
}

const impl<const N: usize> TryFrom<&UInt<N>> for u128 {
    type Error = ();
    fn try_from(value: &UInt<N>) -> Result<Self, Self::Error> {
        if value.0[2..] == [0; 2] {
            Ok(value.0[0] as u128 | ((value.0[1] as u128) << 64))
        } else {
            Err(())
        }
    }
}

const impl<const N: usize> TryFrom<&UInt<N>> for usize {
    type Error = ();
    fn try_from(value: &UInt<N>) -> Result<Self, Self::Error> {
        match u128::try_from(value)?.try_into() {
            Ok(v) => Ok(v),
            Err(_) => Err(()),
        }
    }
}

const impl<const N: usize> PartialEq<u128> for UInt<N> {
    fn eq(&self, other: &u128) -> bool {
        self.0[2..] == [0; N][2..] && (&(self.0[0] as u128 | ((self.0[1] as u128) << 64)) == other)
    }
}

const impl<const N: usize> PartialOrd<u128> for UInt<N> {
    fn partial_cmp(&self, other: &u128) -> Option<Ordering> {
        let mut i = N;
        while i > 2 {
            i -= 1;

            if self.0[i] > 0 {
                return Some(Ordering::Greater);
            }
        }

        (self.0[0] as u128 | ((self.0[1] as u128) << 64)).partial_cmp(other)
    }
}

const impl<const N: usize> PartialOrd for UInt<N> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        let mut i = N;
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
// - <&$size> for &UInt<N>
// - Assign<&$size> for UInt<N>
macro_rules! impl_bigint_op {
    ($for:ty, $size:ty, $trait:ident, $fn:ident, $assign_trait:ident, $assign_fn:ident $(, $($generic:tt)+)?) => {
        const impl$(<$($generic)*>)? $trait<$size> for $for {
            type Output = $for;
            fn $fn(mut self, other: $size) -> Self::Output {
                self.$assign_fn(&other); // Forwards to Assign<&$size> for UInt<N>
                self
            }
        }

        const impl$(<$($generic)*>)? $trait<&$size> for $for {
            type Output = $for;
            fn $fn(mut self, other: &$size) -> Self::Output {
                self.$assign_fn(other); // Forwards to Assign<&$size> for UInt<N>
                self
            }
        }

        const impl$(<$($generic)*>)? $assign_trait<$size> for $for {
            fn $assign_fn(&mut self, other: $size) {
                self.$assign_fn(&other); // Forwards to Assign<&$size> for UInt<N>
            }
        }

        const impl$(<$($generic)*>)? $trait<$size> for &$for {
            type Output = $for;
            fn $fn(self, other: $size) -> Self::Output {
                self.$fn(&other) // Forwards to <&$size> for &UInt<N>
            }
        }
    };
}

pub(super) use impl_bigint_op;

const impl<const N: usize> Add<&u32> for &UInt<N> {
    type Output = UInt<N>;
    fn add(self, other: &u32) -> Self::Output {
        self + *other as u64
    }
}

const impl<const N: usize> Add<&u64> for &UInt<N> {
    type Output = UInt<N>;
    fn add(self, other: &u64) -> Self::Output {
        let mut result = UInt::<N>::MIN;
        let (result, carry) = additive_op!(u64, carrying_add, self, *other, result);
        assert!(!carry, "addition must not overflow");
        result
    }
}

const impl<const N: usize> Add<&u128> for &UInt<N> {
    type Output = UInt<N>;
    fn add(self, other: &u128) -> Self::Output {
        let mut result = UInt::<N>::MIN;
        let (result, carry) = additive_op!(u128, carrying_add, self, *other, result);
        assert!(!carry, "addition must not overflow");
        result
    }
}

const impl<const N: usize> Add<&UInt<N>> for &UInt<N> {
    type Output = UInt<N>;
    fn add(self, other: &UInt<N>) -> Self::Output {
        self.checked_add(other).expect("addition must not overflow")
    }
}

const impl<const N: usize> Add<&Int<N>> for &UInt<N> {
    type Output = UInt<N>;
    fn add(self, other: &Int<N>) -> Self::Output {
        self.checked_add_signed(other).expect("addition must not overflow")
    }
}

const impl<const N: usize> AddAssign<&u32> for UInt<N> {
    fn add_assign(&mut self, other: &u32) {
        *self += *other as u64;
    }
}

const impl<const N: usize> AddAssign<&u64> for UInt<N> {
    fn add_assign(&mut self, other: &u64) {
        let carry = additive_op!(u64, carrying_add, self, *other).1;
        assert!(!carry, "addition must not overflow");
    }
}

const impl<const N: usize> AddAssign<&u128> for UInt<N> {
    fn add_assign(&mut self, other: &u128) {
        let carry = additive_op!(u128, carrying_add, self, *other).1;
        assert!(!carry, "addition must not overflow");
    }
}

const impl<const N: usize> AddAssign<&Self> for UInt<N> {
    fn add_assign(&mut self, other: &Self) {
        let carry = additive_op!(UInt<N>, carrying_add, self, other, self).1;
        assert!(!carry, "addition must not overflow");
    }
}

const impl<const N: usize> AddAssign<&Int<N>> for UInt<N> {
    fn add_assign(&mut self, other: &Int<N>) {
        // TODO: Implement this efficiently without allocating a new UInt<N>
        *self = self.checked_add_signed(other).expect("addition must not overflow");
    }
}

impl_bigint_op!(UInt<N>, u32, Add, add, AddAssign, add_assign, const N: usize);
impl_bigint_op!(UInt<N>, u64, Add, add, AddAssign, add_assign, const N: usize);
impl_bigint_op!(UInt<N>, u128, Add, add, AddAssign, add_assign, const N: usize);
impl_bigint_op!(UInt<N>, UInt<N>, Add, add, AddAssign, add_assign, const N: usize);
impl_bigint_op!(UInt<N>, Int<N>, Add, add, AddAssign, add_assign, const N: usize);

const impl<const N: usize> Sub<&u32> for &UInt<N> {
    type Output = UInt<N>;
    fn sub(self, other: &u32) -> Self::Output {
        self - *other as u64
    }
}

const impl<const N: usize> Sub<&u64> for &UInt<N> {
    type Output = UInt<N>;
    fn sub(self, other: &u64) -> Self::Output {
        let mut result = UInt::<N>::MIN;
        let (result, borrow) = additive_op!(u64, borrowing_sub, self, *other, result);
        assert!(!borrow, "subtraction must not overflow");
        result
    }
}

const impl<const N: usize> Sub<&u128> for &UInt<N> {
    type Output = UInt<N>;
    fn sub(self, other: &u128) -> Self::Output {
        let mut result = UInt::<N>::MIN;
        let (result, borrow) = additive_op!(u128, borrowing_sub, self, *other, result);
        assert!(!borrow, "subtraction must not overflow");
        result
    }
}

const impl<const N: usize> Sub<&UInt<N>> for &UInt<N> {
    type Output = UInt<N>;
    fn sub(self, other: &UInt<N>) -> Self::Output {
        self.checked_sub(other).expect("subtraction must not overflow")
    }
}

const impl<const N: usize> Sub<&Int<N>> for &UInt<N> {
    type Output = UInt<N>;
    fn sub(self, other: &Int<N>) -> Self::Output {
        self.checked_sub_signed(other).expect("subtraction must not overflow")
    }
}

const impl<const N: usize> SubAssign<&u32> for UInt<N> {
    fn sub_assign(&mut self, other: &u32) {
        *self -= *other as u64;
    }
}

const impl<const N: usize> SubAssign<&u64> for UInt<N> {
    fn sub_assign(&mut self, other: &u64) {
        let borrow = additive_op!(u64, borrowing_sub, self, *other).1;
        assert!(!borrow, "subtraction must not overflow");
    }
}

const impl<const N: usize> SubAssign<&u128> for UInt<N> {
    fn sub_assign(&mut self, other: &u128) {
        let borrow = additive_op!(u128, borrowing_sub, self, *other).1;
        assert!(!borrow, "subtraction must not overflow");
    }
}

const impl<const N: usize> SubAssign<&Self> for UInt<N> {
    fn sub_assign(&mut self, other: &Self) {
        let borrow = additive_op!(UInt<N>, borrowing_sub, self, other, self).1;
        assert!(!borrow, "subtraction must not overflow");
    }
}

const impl<const N: usize> SubAssign<&Int<N>> for UInt<N> {
    fn sub_assign(&mut self, other: &Int<N>) {
        if other.is_negative() {
            *self += UInt::<N>::new(other.0).wrapping_neg();
        } else {
            *self -= UInt::<N>(other.0);
        }
    }
}

impl_bigint_op!(UInt<N>, u32, Sub, sub, SubAssign, sub_assign, const N: usize);
impl_bigint_op!(UInt<N>, u64, Sub, sub, SubAssign, sub_assign, const N: usize);
impl_bigint_op!(UInt<N>, u128, Sub, sub, SubAssign, sub_assign, const N: usize);
impl_bigint_op!(UInt<N>, UInt<N>, Sub, sub, SubAssign, sub_assign, const N: usize);
impl_bigint_op!(UInt<N>, Int<N>, Sub, sub, SubAssign, sub_assign, const N: usize);

const impl<const N: usize> Mul<&u32> for &UInt<N> {
    type Output = UInt<N>;
    fn mul(self, other: &u32) -> Self::Output {
        self * *other as u64
    }
}

const impl<const N: usize> Mul<&u64> for &UInt<N> {
    type Output = UInt<N>;
    fn mul(self, other: &u64) -> Self::Output {
        let mut result = UInt::<N>::MIN;
        let mut carry = 0u64;
        let mut i = 0;
        while i < N {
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

const impl<const N: usize> Mul<&u128> for &UInt<N> {
    type Output = UInt<N>;
    fn mul(self, other: &u128) -> Self::Output {
        // TODO: Simplify to `let mut result = [0; N + 2]` once feature(min_generic_const_args, generic_const_args, inherent_associated_types) is ready
        let mut result = [0; 10];
        let mut i = 0;
        while i < N {
            let (lo, carry) = self.0[i].widening_mul(*other as u64);
            result[i] += lo;

            let (lo, hi) = self.0[i].widening_mul((other >> 64) as u64);
            let (t1, overflow1) = result[i + 1].overflowing_add(lo);
            let (t2, overflow2) = t1.overflowing_add(carry);
            result[i + 1] = t2;
            result[i + 2] += hi + overflow1 as u64 + overflow2 as u64;
            i += 1;
        }

        UInt::<N>(result[..N].try_into().ok().unwrap())
    }
}

const impl<const N: usize> MulAssign<&u32> for UInt<N> {
    fn mul_assign(&mut self, other: &u32) {
        *self *= *other as u64;
    }
}

const impl<const N: usize> MulAssign<&u64> for UInt<N> {
    fn mul_assign(&mut self, other: &u64) {
        let mut carry = 0u64;
        let mut i = 0;
        while i < N {
            let (lo, hi) = self.0[i].widening_mul(*other);
            let (t, overflow) = lo.overflowing_add(carry);
            self.0[i] = t;
            carry = hi + overflow as u64;
            i += 1;
        }

        assert!(carry == 0, "multiplication must not overflow");
    }
}

const impl<const N: usize> MulAssign<&u128> for UInt<N> {
    fn mul_assign(&mut self, other: &u128) {
        // TODO: Implement this efficiently without allocating a new UInt<N>
        *self = &*self * other;
    }
}

impl_bigint_op!(UInt<N>, u32, Mul, mul, MulAssign, mul_assign, const N: usize);
impl_bigint_op!(UInt<N>, u64, Mul, mul, MulAssign, mul_assign, const N: usize);
impl_bigint_op!(UInt<N>, u128, Mul, mul, MulAssign, mul_assign, const N: usize);

const impl<const N: usize> Div<&u32> for &UInt<N> {
    type Output = UInt<N>;
    fn div(self, divisor: &u32) -> Self::Output {
        self / *divisor as u64
    }
}

const impl<const N: usize> Div<&u64> for &UInt<N> {
    type Output = UInt<N>;
    fn div(self, divisor: &u64) -> Self::Output {
        self.divrem_64(*divisor).0
    }
}

const impl<const N: usize> Div<&u128> for &UInt<N> {
    type Output = UInt<N>;
    fn div(self, divisor: &u128) -> Self::Output {
        self.divrem(&(*divisor).into()).0
    }
}

const impl<const N: usize> Div<&UInt<N>> for &UInt<N> {
    type Output = UInt<N>;
    fn div(self, divisor: &UInt<N>) -> Self::Output {
        self.divrem(divisor).0
    }
}

const impl<const N: usize> DivAssign<&u32> for UInt<N> {
    fn div_assign(&mut self, divisor: &u32) {
        *self /= *divisor as u64;
    }
}

const impl<const N: usize> DivAssign<&u64> for UInt<N> {
    fn div_assign(&mut self, divisor: &u64) {
        // TODO: Implement this efficiently without allocating a new UInt<N>
        *self = self.divrem_64(*divisor).0
    }
}

const impl<const N: usize> DivAssign<&u128> for UInt<N> {
    fn div_assign(&mut self, divisor: &u128) {
        // TODO: Implement this efficiently without allocating a new UInt<N>
        *self = self.divrem(&(*divisor).into()).0;
    }
}

const impl<const N: usize> DivAssign<&Self> for UInt<N> {
    fn div_assign(&mut self, divisor: &Self) {
        // TODO: Implement this efficiently without allocating a new UInt<N>
        *self = self.divrem(divisor).0;
    }
}

impl_bigint_op!(UInt<N>, u32, Div, div, DivAssign, div_assign, const N: usize);
impl_bigint_op!(UInt<N>, u64, Div, div, DivAssign, div_assign, const N: usize);
impl_bigint_op!(UInt<N>, u128, Div, div, DivAssign, div_assign, const N: usize);
impl_bigint_op!(UInt<N>, UInt<N>, Div, div, DivAssign, div_assign, const N: usize);

const fn rem_u32<const N: usize>(dividend: &UInt<N>, divisor: &u32) -> u32 {
    dividend.divrem_64(*divisor as u64).1 as u32
}

impl_operator!(const Rem, rem, rem_u32, UInt<N>, u32, u32, const N: usize);

const fn rem_u64<const N: usize>(dividend: &UInt<N>, divisor: &u64) -> u64 {
    dividend.divrem_64(*divisor).1
}

impl_operator!(const Rem, rem, rem_u64, UInt<N>, u64, u64, const N: usize);

const impl<const N: usize> Rem<&UInt<N>> for &UInt<N> {
    type Output = UInt<N>;
    fn rem(self, divisor: &UInt<N>) -> Self::Output {
        self.divrem(divisor).1
    }
}

const impl<const N: usize> RemAssign<&Self> for UInt<N> {
    fn rem_assign(&mut self, divisor: &Self) {
        // TODO: Implement this efficiently without allocating a new UInt<N>
        *self = self.divrem(divisor).1;
    }
}

impl_bigint_op!(UInt<N>, UInt<N>, Rem, rem, RemAssign, rem_assign, const N: usize);

// TODO: This could be moved to a macro
const impl<const N: usize> BitAnd<u128> for UInt<N> {
    type Output = u128;
    fn bitand(self, other: u128) -> Self::Output {
        &self & other
    }
}

const impl<const N: usize> BitAnd<u128> for &UInt<N> {
    type Output = u128;
    fn bitand(self, other: u128) -> Self::Output {
        (self.0[0] as u128 | ((self.0[1] as u128) << 64)) & other
    }
}

const impl<const N: usize> BitAnd<&UInt<N>> for &UInt<N> {
    type Output = UInt<N>;
    fn bitand(self, other: &UInt<N>) -> Self::Output {
        let mut result = UInt::<N>::MIN;
        let mut i = 0;
        while i < N {
            result.0[i] = self.0[i] & other.0[i];
            i += 1;
        }
        result
    }
}

const impl<const N: usize> BitAndAssign<u128> for UInt<N> {
    fn bitand_assign(&mut self, other: u128) {
        self.0[0] &= other as u64;
        self.0[1] &= (other >> 64) as u64;

        let mut i = 2;
        while i < N {
            self.0[i] = 0;
            i += 1;
        }
    }
}

const impl<const N: usize> BitAndAssign<&Self> for UInt<N> {
    fn bitand_assign(&mut self, other: &Self) {
        let mut i = 0;
        while i < N {
            self.0[i] &= other.0[i];
            i += 1;
        }
    }
}

impl_bigint_op!(UInt<N>, UInt<N>, BitAnd, bitand, BitAndAssign, bitand_assign, const N: usize);

const impl<const N: usize> Not for UInt<N> {
    type Output = UInt<N>;
    fn not(mut self) -> Self::Output {
        let mut i = 0;
        while i < N {
            self.0[i] = !self.0[i];
            i += 1;
        }
        self
    }
}

const impl<const N: usize> Not for &UInt<N> {
    type Output = UInt<N>;
    fn not(self) -> Self::Output {
        const fn f(v: u64) -> u64 {
            !v
        }
        UInt::<N>(self.0.map(f))
    }
}

const impl<const N: usize> Shl<u32> for UInt<N> {
    type Output = Self;
    fn shl(mut self, shift: u32) -> Self::Output {
        self <<= shift;
        self
    }
}

const impl<const N: usize> Shl<u32> for &UInt<N> {
    type Output = UInt<N>;
    fn shl(self, shift: u32) -> Self::Output {
        let word_shift = (shift / 64) as usize;
        let bit_shift = shift % 64;
        let mut result = UInt::<N>::MIN;

        if word_shift >= N {
            return result;
        }

        if bit_shift == 0 {
            let mut i = N;
            while i > word_shift {
                i -= 1;
                result.0[i] = self.0[i - word_shift];
            }
        } else {
            let mut i = N;
            while i > (word_shift + 1) {
                i -= 1;
                result.0[i] =
                    self.0[i - word_shift].funnel_shl(self.0[i - word_shift - 1], bit_shift);
            }
            result.0[word_shift] = self.0[0] << bit_shift;
        }

        result
    }
}

const impl<const N: usize> ShlAssign<u32> for UInt<N> {
    fn shl_assign(&mut self, shift: u32) {
        let word_shift = (shift / 64) as usize;
        let bit_shift = shift % 64;

        if word_shift >= N {
            *self = Self::MIN;
            return;
        }

        if bit_shift == 0 {
            let mut i = N;
            while i > word_shift {
                i -= 1;
                self.0[i] = self.0[i - word_shift];
            }
        } else {
            let mut i = N;
            while i > (word_shift + 1) {
                i -= 1;
                self.0[i] = (self.0[i - word_shift] << bit_shift)
                    | (self.0[i - word_shift - 1] >> (64 - bit_shift));
            }
            self.0[word_shift] = self.0[0] << bit_shift;
        }

        let mut i = 0;
        while i < word_shift {
            self.0[i] = 0;
            i += 1;
        }
    }
}

const impl<const N: usize> Shr<u32> for UInt<N> {
    type Output = Self;
    fn shr(mut self, shift: u32) -> Self::Output {
        self >>= shift;
        self
    }
}

const impl<const N: usize> Shr<u32> for &UInt<N> {
    type Output = UInt<N>;
    fn shr(self, shift: u32) -> Self::Output {
        let word_shift = (shift / 64) as usize;
        let bit_shift = shift % 64;
        let mut result = UInt::<N>::MIN;

        if word_shift >= N {
            return result;
        }

        if bit_shift == 0 {
            let mut i = 0;
            while i < (N - word_shift) {
                result.0[i] = self.0[i + word_shift];
                i += 1;
            }
        } else {
            let mut i = 0;
            while i < (N - word_shift - 1) {
                result.0[i] =
                    self.0[i + word_shift + 1].funnel_shr(self.0[i + word_shift], bit_shift);
                i += 1;
            }
            result.0[N - word_shift - 1] = self.0[N - 1] >> bit_shift;
        }

        result
    }
}

const impl<const N: usize> ShrAssign<u32> for UInt<N> {
    fn shr_assign(&mut self, shift: u32) {
        let word_shift = (shift / 64) as usize;
        let bit_shift = shift % 64;

        if word_shift >= N {
            *self = Self::MIN;
            return;
        }

        if bit_shift == 0 {
            let mut i = 0;
            while i < (N - word_shift) {
                self.0[i] = self.0[i + word_shift];
                i += 1;
            }
        } else {
            let mut i = 0;
            while i < (N - word_shift - 1) {
                self.0[i] = (self.0[i + word_shift] >> bit_shift)
                    | (self.0[i + word_shift + 1] << (64 - bit_shift));
                i += 1;
            }
            self.0[N - word_shift - 1] = self.0[N - 1] >> bit_shift;
        }

        let mut i = N - word_shift;
        while i < N {
            self.0[i] = 0;
            i += 1;
        }
    }
}

#[derive(Clone, Debug, Hash)]
#[derive_const(Eq, PartialEq)]
pub struct NonZeroUInt<const N: usize>(UInt<N>);

impl<const N: usize> Display for NonZeroUInt<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        Display::fmt(&self.0, f)
    }
}

impl<const N: usize> LowerHex for NonZeroUInt<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        LowerHex::fmt(&self.0, f)
    }
}

impl<const N: usize> NonZeroUInt<N> {
    pub const fn new(n: UInt<N>) -> Option<Self> {
        if n.is_zero() { None } else { Some(Self(n)) }
    }

    pub const fn get(self) -> UInt<N> {
        self.0
    }
}

#[derive(Clone, Debug, Hash)]
pub enum NonZeroUIntWithInfinity<const N: usize> {
    Finite(NonZeroUInt<N>),
    Infinity,
}

impl<const N: usize> Display for NonZeroUIntWithInfinity<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Self::Finite(n) => Display::fmt(n, f),
            Self::Infinity => write!(f, "Infinity"),
        }
    }
}

impl<const N: usize> LowerHex for NonZeroUIntWithInfinity<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Self::Finite(n) => LowerHex::fmt(n, f),
            Self::Infinity => write!(f, "Infinity"),
        }
    }
}
