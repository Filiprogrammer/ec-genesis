use super::i256::I256;
use super::int::Int;

pub type I512 = Int<8>;

impl From<I256> for I512 {
    fn from(value: I256) -> Self {
        (&value).into()
    }
}

// TODO: Constify this once #![feature(const_array, const_closures)] are ready
impl From<&I256> for I512 {
    fn from(value: &I256) -> Self {
        let extension = if value.is_negative() { u64::MAX } else { 0 };
        Self(std::array::from_fn(|i| match i {
            0..3 => value.0[i],
            _ => extension,
        }))
    }
}
