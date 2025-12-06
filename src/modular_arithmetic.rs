use crate::bigint::u256::U256;
use crate::bigint::u512::{U512DivisorU256, U512};

macro_rules! modadd {
    ($T:ty, $a:expr, $b:expr, $modulus:expr) => {{
        let (a, b) = ($a, $b);
        let modulus = unsafe { <$T>::try_from($modulus).unwrap_unchecked() };

        // Overflow-safe alternative to if (a + b) >= modulus
        if a >= &(&modulus - b) {
            // a + b % modulus would overflow
            a - (modulus - b)
        } else {
            // The numbers are small enough that this does not overflow
            a + b
        }
    }};
}

macro_rules! modsub {
    ($T:ty, $a:expr, $b:expr, $modulus:expr) => {{
        let (a, b) = ($a, $b);
        let modulus = unsafe { <$T>::try_from($modulus).unwrap_unchecked() };

        if a >= b {
            // This will not underflow since b is not larger than a
            a - b
        } else {
            // Overflow-safe alternative to a + modulus - b
            modulus - (b - a)
        }
    }};
}

// Extended Euclidean algorithm for multiplicative inverse
macro_rules! modmulinv {
    ($T:ty, $value:expr, $modulus:expr, $modsub_fn:tt, $modmul_fn:tt) => {{
        let mut a = unsafe { <$T>::try_from($modulus).unwrap_unchecked() };
        let mut b = $value;
        let mut quotient = &a / &b;
        let mut remainder = &a - &quotient * &b;
        let mut t2 = true.into();
        let mut t3 = a - &quotient;

        while remainder != <$T>::MIN {
            a = b;
            b = remainder;
            quotient = &a / &b;
            remainder = a - &quotient * &b;
            let t1 = t2;
            t2 = t3;
            t3 = $modsub_fn!(&t1, &$modmul_fn!(&quotient, &t2));
        }

        assert!(b == <$T>::from(true), "Modular inverse requires gcd=1 (inputs must be coprime)");

        t2
    }};
}

macro_rules! modexp {
    ($base:expr, $exponent:expr, $modmul_fn:tt) => {{
        let (mut base, exponent) = ($base, $exponent);
        let mut result = true.into();

        if let Some(exponent_msb) = exponent.checked_ilog2() {
            let mut i = 0;
            while i < exponent_msb {
                if exponent.bit(i) {
                    // Multiply
                    result = $modmul_fn!(&result, &base);
                }

                // Square
                base = $modmul_fn!(&base, &base);

                i += 1;
            }

            if exponent.bit(exponent_msb) {
                // Last multiply
                result = $modmul_fn!(&result, &base);
            }
        }

        result
    }};
}

macro_rules! impl_modadd {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modadd<const P: U256>(a: &$T, b: &$T) -> $T {
            modadd!($T, a, b, P)
        }
    };
}

macro_rules! impl_modsub {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modsub<const P: U256>(a: &$T, b: &$T) -> $T {
            modsub!($T, a, b, P)
        }
    };
}

macro_rules! call_modmul {
    ($a:expr, $b:expr) => {
        modmul::<P>($a, $b)
    };
}

macro_rules! impl_modmulinv {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modmulinv<const P: U256>(value: $T) -> $T {
            macro_rules! call_modsub {
                ($a:expr, $b:expr) => { modsub::<P>($a, $b) };
            }
            modmulinv!($T, value, P, call_modsub, call_modmul)
        }
    };
}

macro_rules! impl_modexp {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modexp<const P: U256>(base: $T, exponent: &$T) -> $T {
            modexp!(base, exponent, call_modmul)
        }
    };
}

mod u32_impl {
    use crate::bigint::u256::U256;

    impl_modadd!(#[inline(always)], u32);
    impl_modsub!(#[inline(always)], u32);

    #[inline(always)]
    pub(super) const fn modmul<const P: U256>(a: &u32, b: &u32) -> u32 {
        ((*a as u64 * *b as u64) % unsafe { u64::try_from(P).unwrap_unchecked() }) as u32
    }

    impl_modmulinv!(#[inline], u32);
    impl_modexp!(u32);
}

mod u64_impl {
    use crate::bigint::u256::U256;

    impl_modadd!(#[inline(always)], u64);
    impl_modsub!(#[inline(always)], u64);

    #[inline(always)]
    pub(super) const fn modmul<const P: U256>(a: &u64, b: &u64) -> u64 {
        ((*a as u128 * *b as u128) % unsafe { u128::try_from(P).unwrap_unchecked() }) as u64
    }

    impl_modmulinv!(u64);
    impl_modexp!(u64);
}

mod u128_impl {
    use crate::bigint::u256::U256;

    impl_modadd!(#[inline(always)], u128);
    impl_modsub!(#[inline(always)], u128);

    pub(super) const fn modmul<const P: U256>(a: &u128, b: &u128) -> u128 {
        let full_product = U256::from(a.widening_mul(*b));
        U256::divrem_128_q128_const::<P>(&full_product).1
    }

    impl_modmulinv!(u128);
    impl_modexp!(u128);
}

mod u256_impl {
    use crate::bigint::u256::U256;
    use crate::bigint::u512::U512;

    impl_modadd!(U256);
    impl_modsub!(U256);

    pub(super) const fn modmul<const P: U256>(a: &U256, b: &U256) -> U256 {
        let full_product = U512::from(a.widening_mul(b));
        U512::divrem_256_q256_const::<P>(&full_product).1
    }

    impl_modmulinv!(U256);
    impl_modexp!(U256);
}

macro_rules! auto_integer_size_call {
    ($func:ident, $max:expr, $([$($borrow:tt)?] $arg:expr),+) => {
        if $max <= u32::MAX as u128 {
            U256::new([u32_impl::$func::<$max>($($($borrow)? unsafe { $arg.try_into().unwrap_unchecked() }),+).into(), 0, 0, 0])
        } else if $max <= u64::MAX as u128 {
            U256::new([u64_impl::$func::<$max>($($($borrow)? unsafe { $arg.try_into().unwrap_unchecked() }),+), 0, 0, 0])
        } else if $max <= u128::MAX {
            u128_impl::$func::<$max>($($($borrow)? unsafe { $arg.try_into().unwrap_unchecked() }),+).into()
        } else {
            u256_impl::$func::<$max>($($arg),+)
        }
    };
}

/// Calculate `(a + b) % modulus` without an overflow.
/// This function assumes that `a` and `b` are less than `modulus`, and `modulus` is not zero.
#[inline(always)]
pub const fn modular_add<const P: U256>(a: &U256, b: &U256) -> U256 {
    auto_integer_size_call!(modadd, P, [&]a, [&]b)
}

/// Calculate `(a - b) % modulus` without an overflow or underflow.
/// This function assumes that `a` and `b` are less than `modulus`, and `modulus` is not zero.
#[inline(always)]
pub const fn modular_subtract<const P: U256>(a: &U256, b: &U256) -> U256 {
    auto_integer_size_call!(modsub, P, [&]a, [&]b)
}

/// Calculate `(a * b) % modulus`.
/// This function assumes that `a` and `b` are less than `modulus`, and `modulus` is not zero.
#[inline(always)]
pub const fn modular_multiply<const P: U256>(a: &U256, b: &U256) -> U256 {
    auto_integer_size_call!(modmul, P, [&]a, [&]b)
}

/// Calculate the multiplicative inverse of `value` under the modulus.
/// This function assumes that `value` and `modulus` are coprime.
#[inline(always)]
pub const fn modular_multiplicative_inverse<const P: U256>(value: U256) -> U256 {
    auto_integer_size_call!(modmulinv, P, []value)
}

/// Calculate `(base ^ exponent) % modulus`.
/// This function assumes that `modulus` is not zero.
#[inline(always)]
pub const fn modular_exponentiate<const P: U256>(base: U256, exponent: &U256) -> U256 {
    auto_integer_size_call!(modexp, P, []base, [&]exponent)
}

/// Legendre symbol
/// This function expects `modulus` to be an odd prime.
pub const fn legendre<const P: U256>(a: U256) -> i8 {
    match modular_exponentiate::<P>(a, &((P - 1u64) >> 1)) {
        U256::ONE => 1,
        U256::MIN => 0,
        _ => -1,
    }
}

/// Calculate the modular square root of `n` modulo `P`.
/// This function expects `P` to be an odd prime.
pub const fn modular_sqrt<const P: U256>(n: U256) -> Option<U256> {
    // TODO: Simplify to `n.clone()` once array has [const] Clone
    match legendre::<P>(<(u128, u128)>::from(&n).into()) {
        1 => {
            if P & 3 != 3 {
                todo!() // Tonelli-Shanks algorithm not yet implemented
            } else {
                Some(modular_exponentiate::<P>(n, &((P + 1u64) >> 2)))
            }
        }
        0 => Some(U256::MIN),
        _ => None,
    }
}

/// Calculate the modular cube root of `n` modulo `P`.
/// This function expects `P` to be a prime.
pub const fn modular_cbrt<const P: U256>(n: U256) -> U256 {
    if n.is_zero() {
        return U256::MIN;
    }

    // https://www.sciencedirect.com/science/article/pii/S1877050921001022
    match P % 3u32 {
        0 => modular_exponentiate::<P>(n, &(P / 3u32)),
        2 => modular_exponentiate::<P>(n, &(((P / 3u32) << 1) + 1u32)),
        /*1*/ _ => todo!(),
    }
}

/// Solve a system of congruences using the Chinese Remainder Theorem.
/// This assumes that all moduli are coprime and that their product fits in 256 bits.
pub struct ChineseRemainderTheorem {
    congruences: Vec<(u32, u32)>,
    mod_product: U256,
}

impl ChineseRemainderTheorem {
    pub fn new(remainder: u32, modulus: u32) -> Self {
        Self {
            congruences: vec![(remainder, modulus)],
            mod_product: U256::new([modulus.into(), 0, 0, 0]),
        }
    }

    pub fn add_congruence(&mut self, remainder: u32, modulus: u32) {
        self.congruences.push((remainder, modulus));
        self.mod_product *= modulus;
    }

    pub fn mod_product(&self) -> &U256 {
        &self.mod_product
    }

    pub fn solve(self) -> U256 {
        let mut result = U256::MIN;
        let divisor = U512DivisorU256::from(self.mod_product.clone());

        for (remainder, modulus) in self.congruences {
            let m_i = &self.mod_product / modulus;
            let inverse_m_i = modmulinv_dyn_32(&m_i % modulus, modulus);
            let m_i_times_inverse = modmul_dyn_256x32(&m_i, inverse_m_i, &divisor);
            let term = modmul_dyn_256x32(&m_i_times_inverse, remainder, &divisor);
            result = modadd_dyn(&result, &term, self.mod_product.clone());
        }

        result
    }
}

fn modadd_dyn(a: &U256, b: &U256, modulus: U256) -> U256 {
    modadd!(U256, a, b, modulus)
}

fn modmul_dyn_256x32(a: &U256, b: u32, modulus: &U512DivisorU256) -> U256 {
    let full_product = U512::from(a.widening_mul(&U256::new([b.into(), 0, 0, 0])));
    full_product.divrem_256_q256(modulus).1 // Barrett reduce
}

fn modmulinv_dyn_32(value: u32, modulus: u32) -> u32 {
    macro_rules! call_modsub_dyn {
        ($a:expr, $b:expr) => {{
            modsub!(u32, $a, $b, modulus)
        }};
    }
    macro_rules! call_modmul_dyn {
        ($a:expr, $b:expr) => {{
            ((*$a as u64 * *$b as u64) % modulus as u64) as u32
        }};
    }
    modmulinv!(u32, value, modulus, call_modsub_dyn, call_modmul_dyn)
}
