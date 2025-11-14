use super::int::Int;
use std::cmp::Ordering;
use std::ops::{
    Add, AddAssign, BitAnd, BitAndAssign, Mul, MulAssign, Not, Shl, ShlAssign, Shr, ShrAssign, Sub,
    SubAssign,
};

#[derive(Clone, Debug)]
#[derive_const(Eq, PartialEq)]
// N is expected to be at least 4
pub struct UInt<const N: usize>(pub(super) [u64; N]);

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
        while (!$assign || carry) && i < N {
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
        while (!$assign || carry) && i < N {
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
        while (!$assign || carry) && i < (<$size>::BITS / 64) as usize {
            ($result.0[i], carry) = $lhs.0[i].$fn(0, carry);
            i += 1;
        }

        ($result, carry)
    }};
}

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

impl_bigint_op!(UInt<N>, u64, Add, add, AddAssign, add_assign, const N: usize);
impl_bigint_op!(UInt<N>, u128, Add, add, AddAssign, add_assign, const N: usize);
impl_bigint_op!(UInt<N>, UInt<N>, Add, add, AddAssign, add_assign, const N: usize);
impl_bigint_op!(UInt<N>, Int<N>, Add, add, AddAssign, add_assign, const N: usize);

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

impl_bigint_op!(UInt<N>, u64, Sub, sub, SubAssign, sub_assign, const N: usize);
impl_bigint_op!(UInt<N>, u128, Sub, sub, SubAssign, sub_assign, const N: usize);
impl_bigint_op!(UInt<N>, UInt<N>, Sub, sub, SubAssign, sub_assign, const N: usize);
impl_bigint_op!(UInt<N>, Int<N>, Sub, sub, SubAssign, sub_assign, const N: usize);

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
        // TODO: Simplify to `let mut result = [0; N + 2]` once feature(generic_const_exprs) is ready
        let mut result = [0; 10];
        let mut i = 0;
        while i < N {
            let (lo, carry) = self.0[i].widening_mul(*other as u64);
            result[i] = lo;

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

impl_bigint_op!(UInt<N>, u64, Mul, mul, MulAssign, mul_assign, const N: usize);
impl_bigint_op!(UInt<N>, u128, Mul, mul, MulAssign, mul_assign, const N: usize);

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
        self.0[2] = 0;
        self.0[3] = 0;
    }
}

const impl<const N: usize> BitAndAssign<&Self> for UInt<N> {
    fn bitand_assign(&mut self, other: &Self) {
        let mut i = 0;
        while i < 4 {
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
                result.0[i] = (self.0[i - word_shift] << bit_shift)
                    | (self.0[i - word_shift - 1] >> (64 - bit_shift));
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
                result.0[i] = (self.0[i + word_shift] >> bit_shift)
                    | (self.0[i + word_shift + 1] << (64 - bit_shift));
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
