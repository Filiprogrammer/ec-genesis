use super::u256::U256;

#[derive(Clone, Debug)]
#[derive_const(Eq, PartialEq)]
pub struct I256(pub(super) [u64; 4]);

impl I256 {
    pub const fn new(words: [u64; 4]) -> Self {
        Self(words)
    }

    pub const fn is_zero(&self) -> bool {
        self.0 == [0; 4]
    }

    pub const fn is_positive(&self) -> bool {
        !self.is_negative() && !self.is_zero()
    }

    pub const fn is_negative(&self) -> bool {
        (self.0[3] >> 63) == 1
    }

    pub const fn cast_unsigned(self) -> U256 {
        U256::new(self.0)
    }
}

impl const From<i64> for I256 {
    fn from(value: i64) -> Self {
        let extension = if value.is_negative() { u64::MAX } else { 0 };
        Self([value as u64, extension, extension, extension])
    }
}

impl const From<i128> for I256 {
    fn from(value: i128) -> Self {
        let extension = if value.is_negative() { u64::MAX } else { 0 };
        Self([value as u64, (value >> 64) as u64, extension, extension])
    }
}
