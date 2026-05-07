#![doc = include_str!(concat!(env!("CARGO_MANIFEST_DIR"), "/", env!("CARGO_PKG_README")))]
#![feature(
    adt_const_params,
    const_array,
    const_closures,
    const_cmp,
    const_convert,
    const_index,
    const_iter,
    const_result_trait_fn,
    const_result_unwrap_unchecked,
    const_trait_impl,
    const_try,
    const_ops,
    const_unsigned_bigint_helpers,
    derive_const,
    funnel_shifts,
    get_set_bit,
    widening_mul
)]

pub mod bigint;
pub mod elliptic_curve;
pub mod field;
mod modular_arithmetic;
pub mod polynomial;
mod primes;
mod random;

macro_rules! impl_operator {
    ($trait:ident, $trait_fn:ident, $fn:expr, $lhs:ty, $rhs:ty, $out:ty $(, $($generic:tt)+)?) => {
        impl_operator!{@dispatch [] $trait, $trait_fn, $fn, $lhs, $rhs, $out $(, $($generic)+)?}
    };

    (const $trait:ident, $trait_fn:ident, $fn:expr, $lhs:ty, $rhs:ty, $out:ty $(, $($generic:tt)+)?) => {
        impl_operator!{@dispatch [const] $trait, $trait_fn, $fn, $lhs, $rhs, $out $(, $($generic)+)?}
    };

    ($trait:ident, $trait_fn:ident, $fn:expr, $in:ty, $out:ty $(, $($generic:tt)+)?) => {
        impl_operator!($trait, $trait_fn, $fn, $in, $in, $out $(, $($generic)+)?);
    };

    (const $trait:ident, $trait_fn:ident, $fn:expr, $in:ty, $out:ty $(, $($generic:tt)+)?) => {
        impl_operator!(const $trait, $trait_fn, $fn, $in, $in, $out $(, $($generic)+)?);
    };

    (@dispatch [$($const:tt)?] $trait:ident, $trait_fn:ident, $fn:expr, $lhs:ty, $rhs:ty, $out:ty $(, $($generic:tt)+)?) => {
        impl_operator!{@impl [$($const)?] $trait, $trait_fn, $fn, $lhs, $rhs, $out $(, $($generic)+)?}
        impl_operator!{@impl [$($const)?] $trait, $trait_fn, $fn, $lhs, &$rhs, $out $(, $($generic)+)?}
        impl_operator!{@impl [$($const)?] $trait, $trait_fn, $fn, &$lhs, $rhs, $out $(, $($generic)+)?}
        impl_operator!{@impl [$($const)?] $trait, $trait_fn, $fn, &$lhs, &$rhs, $out $(, $($generic)+)?}
    };

    (@impl [$($const:tt)?] $trait:ident, $trait_fn:ident, $fn:expr, $lhs:ty, $rhs:ty, $out:ty $(, $($generic:tt)+)?) => {
        $($const)? impl$(<$($generic)*>)? $trait<$rhs> for $lhs {
            type Output = $out;
            fn $trait_fn(self, other: $rhs) -> Self::Output {
                $fn(&self, &other)
            }
        }
    };
}

pub(crate) use impl_operator;
