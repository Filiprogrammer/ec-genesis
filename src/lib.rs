#![feature(
    bigint_helper_methods,
    const_array,
    const_cmp,
    const_convert,
    const_index,
    const_result_trait_fn,
    const_trait_impl,
    const_try,
    const_ops,
    derive_const,
    get_set_bit
)]

pub mod bigint;
pub mod elliptic_curve;
pub mod field;
mod modular_arithmetic;
pub mod polynomial;
mod primes;
mod random;

macro_rules! impl_operator {
    ($trait:ident, $trait_fn:ident, $fn:expr, $in:ty, $out:ty $(, $($generic:tt)+)?) => {
        impl_operator!{@impl $trait, $trait_fn, $fn, $in, $in, $out $(, $($generic)+)?}
        impl_operator!{@impl $trait, $trait_fn, $fn, $in, &$in, $out $(, $($generic)+)?}
        impl_operator!{@impl $trait, $trait_fn, $fn, &$in, $in, $out $(, $($generic)+)?}
        impl_operator!{@impl $trait, $trait_fn, $fn, &$in, &$in, $out $(, $($generic)+)?}
    };

    (@impl $trait:ident, $trait_fn:ident, $fn:expr, $lhs:ty, $rhs:ty, $out:ty $(, $($generic:tt)+)?) => {
        impl$(<$($generic)*>)? $trait<$rhs> for $lhs {
            type Output = $out;
            fn $trait_fn(self, other: $rhs) -> Self::Output {
                $fn(&self, &other)
            }
        }
    };
}

pub(crate) use impl_operator;
