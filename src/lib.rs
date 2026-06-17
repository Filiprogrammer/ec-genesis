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
    get_set_bit
)]

pub mod bigint;
pub mod elliptic_curve;
pub mod field;
mod modular_arithmetic;
pub mod polynomial;
mod primes;
mod random;

// This macro assumes that the following is already implemented:
// - <&$rhs> for &$lhs
// - Assign<&$rhs> for $lhs (if $assign_trait and $assign_fn is supplied)
macro_rules! impl_ops_forward {
    (@impl [$($const:tt)?] [] commutative $($args:tt)+) => {
        impl_ops_forward!(@impl [$($const)?] [commutative] $($args)+);
    };

    (@impl [] [$($comm:tt)?] const $($args:tt)+) => {
        impl_ops_forward!(@impl [const] [$($comm)?] $($args)+);
    };

    (@impl [$($const:tt)?] [$($comm:tt)?] $lhs:ty, _, $($args:tt)+) => {
        impl_ops_forward!{@impl [$($const)?] [$($comm)?] $lhs, $lhs, $($args)+}
    };

    (@impl [$($const:tt)?] [$($comm:tt)?] $lhs:ty, $rhs:ty, _, $($args:tt)+) => {
        impl_ops_forward!{@impl [$($const)?] [$($comm)?] $lhs, $rhs, $lhs, $($args)+}
    };

    (@impl [$($const:tt)?] [$($comm:tt)?] $lhs:ty, $rhs:ty, $out:ty, $trait:ident, $fn:ident, $assign_trait:ident, $assign_fn:ident $(, $($generic:tt)+)?) => {
        $($const)? impl$(<$($generic)*>)? $trait<$rhs> for $lhs {
            type Output = $lhs;
            fn $fn(self, other: $rhs) -> Self::Output {
                let mut ret = self; // TODO: Remove ret and make self mutable once the compiler optimizes it properly
                ret.$assign_fn(&other); // Forwards to Assign<&$rhs> for $lhs
                ret
            }
        }

        $($const)? impl$(<$($generic)*>)? $trait<&$rhs> for $lhs {
            type Output = $lhs;
            fn $fn(self, other: &$rhs) -> Self::Output {
                let mut ret = self; // TODO: Remove ret and make self mutable once the compiler optimizes it properly
                ret.$assign_fn(other); // Forwards to Assign<&$rhs> for $lhs
                ret
            }
        }

        $($const)? impl$(<$($generic)*>)? $assign_trait<$rhs> for $lhs {
            fn $assign_fn(&mut self, other: $rhs) {
                self.$assign_fn(&other); // Forwards to Assign<&$rhs> for $lhs
            }
        }

        impl_ops_forward!{@impl_ref_own [$($const)?] [$($comm)?] $lhs, $rhs, $lhs, $trait, $fn, $assign_fn $(, $($generic)+)?}
    };

    (@impl [$($const:tt)?] [$($comm:tt)?] $lhs:ty, $rhs:ty, $out:ty, $trait:ident, $fn:ident $(, $($generic:tt)+)?) => {
        $($const)? impl$(<$($generic)*>)? $trait<$rhs> for $lhs {
            type Output = $out;
            fn $fn(self, other: $rhs) -> Self::Output {
                (&self).$fn(&other)
            }
        }

        $($const)? impl$(<$($generic)*>)? $trait<&$rhs> for $lhs {
            type Output = $out;
            fn $fn(self, other: &$rhs) -> Self::Output {
                (&self).$fn(other)
            }
        }

        impl_ops_forward!{@impl_ref_own [$($const)?] [] $lhs, $rhs, $out, $trait, $fn, __ $(, $($generic)+)?}
    };

    (@impl_ref_own [$($const:tt)?] [commutative] $lhs:ty, $rhs:ty, $out:ty, $trait:ident, $fn:ident, $assign_fn:ident $(, $($generic:tt)+)?) => {
        $($const)? impl$(<$($generic)*>)? $trait<$rhs> for &$lhs {
            type Output = $lhs;
            fn $fn(self, other: $rhs) -> Self::Output {
                let mut ret = other; // TODO: Remove ret and make self mutable once the compiler optimizes it properly
                ret.$assign_fn(self);
                ret
            }
        }
    };

    (@impl_ref_own [$($const:tt)?] [] $lhs:ty, $rhs:ty, $out:ty, $trait:ident, $fn:ident, $assign_fn:ident $(, $($generic:tt)+)?) => {
        $($const)? impl$(<$($generic)*>)? $trait<$rhs> for &$lhs {
            type Output = $out;
            fn $fn(self, other: $rhs) -> Self::Output {
                self.$fn(&other) // Forwards to <&$rhs> for &$lhs
            }
        }
    };

    ($($args:tt)+) => {
        impl_ops_forward!(@impl [] [] $($args)+);
    };
}

pub(crate) use impl_ops_forward;
