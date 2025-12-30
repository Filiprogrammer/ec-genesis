use super::uint::UInt;
use std::ops::Neg;

#[derive(Clone, Debug, Hash)]
#[derive_const(Eq, PartialEq)]
pub struct Int<const N: usize>(pub(super) [u64; N]);

impl<const N: usize> Int<N> {
    pub const fn new(words: [u64; N]) -> Self {
        Self(words)
    }

    pub const fn is_zero(&self) -> bool {
        self.0 == [0; N]
    }

    pub const fn is_positive(&self) -> bool {
        !self.is_negative() && !self.is_zero()
    }

    pub const fn is_negative(&self) -> bool {
        (self.0[N - 1] >> 63) == 1
    }

    pub const fn cast_unsigned(self) -> UInt<N> {
        UInt::<N>::new(self.0)
    }
}

// TODO: Constify this once #![feature(const_array, const_closures)] are ready
impl<const N: usize> From<i128> for Int<N> {
    fn from(value: i128) -> Self {
        let extension = if value.is_negative() { u64::MAX } else { 0 };
        Self(std::array::from_fn(|i| match i {
            0 => value as u64,
            1 => (value >> 64) as u64,
            _ => extension,
        }))
    }
}

impl<const N: usize> const PartialEq<i128> for Int<N> {
    fn eq(&self, other: &i128) -> bool {
        let extension = if self.is_negative() { u64::MAX } else { 0 };
        &(self.0[0] as i128 | ((self.0[1] as i128) << 64)) == other
            && self.0[2..] == [extension; N][2..]
    }
}

impl<const N: usize> const Neg for Int<N> {
    type Output = Self;

    fn neg(self) -> Self::Output {
        (!self.cast_unsigned() + 1u64).cast_signed()
    }
}
