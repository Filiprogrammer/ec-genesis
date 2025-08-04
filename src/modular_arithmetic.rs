macro_rules! modadd {
    ($T:ty, $a:expr, $b:expr, $modulus:expr) => {{
        let (a, b) = ($a, $b);
        let modulus = $modulus as $T;

        // Overflow-safe alternative to if (a + b) >= modulus
        if a >= (modulus - b) {
            // a + b % modulus would overflow
            a - (modulus - b)
        } else {
            // The numbers are small enough that this does not overflow
            (a + b) % modulus
        }
    }};
}

macro_rules! modsub {
    ($T:ty, $a:expr, $b:expr, $modulus:expr) => {{
        let (a, b) = ($a, $b);
        let modulus = $modulus as $T;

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
        let modulus = $modulus as $T;
        let mut a = modulus;
        let mut b = $value;
        let mut quotient = a / b;
        let mut remainder = a - quotient * b;
        let mut s2 = 1;
        let mut s3 = modulus - quotient;

        while remainder != 0 {
            a = b;
            b = remainder;
            quotient = a / b;
            remainder = a - quotient * b;
            let s1 = s2;
            s2 = s3;
            s3 = $modsub_fn!(s1, $modmul_fn!(quotient, s2));
        }

        assert!(b == 1, "Modular inverse requires gcd = 1 (inputs must be coprime)");

        s2
    }};
}

macro_rules! modexp {
    ($T:ty, $base:expr, $exponent:expr, $modmul_fn:tt) => {{
        let (mut base, mut exponent) = ($base, $exponent);
        let mut result = 1;

        while exponent > 1 {
            if exponent & 1 == 1 {
                // Multiply
                result = $modmul_fn!(result, base);
            }

            // Square
            base = $modmul_fn!(base, base);
            exponent >>= 1;
        }

        if exponent == 1 {
            // Last multiply
            result = $modmul_fn!(result, base);
        }

        result
    }};
}

macro_rules! impl_modadd {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modadd<const P: u64>(a: $T, b: $T) -> $T {
            modadd!($T, a, b, P)
        }
    };
}

macro_rules! impl_modsub {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modsub<const P: u64>(a: $T, b: $T) -> $T {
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
        pub(super) const fn modmulinv<const P: u64>(value: $T) -> $T {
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
        pub(super) const fn modexp<const P: u64>(base: $T, exponent: $T) -> $T {
            modexp!($T, base, exponent, call_modmul)
        }
    };
}

mod u32_impl {
    impl_modadd!(#[inline(always)], u32);
    impl_modsub!(#[inline(always)], u32);

    #[inline(always)]
    pub(super) const fn modmul<const P: u64>(a: u32, b: u32) -> u32 {
        ((a as u64 * b as u64) % P as u64) as u32
    }

    impl_modmulinv!(#[inline], u32);
    impl_modexp!(u32);
}

mod u64_impl {
    impl_modadd!(#[inline(always)], u64);
    impl_modsub!(#[inline(always)], u64);

    #[inline(always)]
    pub(super) const fn modmul<const P: u64>(a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % P as u128) as u64
    }

    impl_modmulinv!(u64);
    impl_modexp!(u64);
}

macro_rules! auto_integer_size_call {
    ($func:ident, $max:expr, $($arg:expr),+) => {
        if $max <= u32::MAX as u64 {
            u32_impl::$func::<$max>($($arg as u32),+) as u64
        } else {
            u64_impl::$func::<$max>($($arg),+)
        }
    };
}

/// Calculate `(a + b) % modulus` without an overflow.
/// This function assumes that `a` and `b` are less than `modulus`, and `modulus` is not zero.
#[inline(always)]
pub const fn modular_add<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modadd, P, a, b)
}

/// Calculate `(a - b) % modulus` without an overflow or underflow.
/// This function assumes that `a` and `b` are less than `modulus`, and `modulus` is not zero.
#[inline(always)]
pub const fn modular_subtract<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modsub, P, a, b)
}

/// Calculate `(a * b) % modulus`.
/// This function assumes that `modulus` is not zero.
#[inline(always)]
pub const fn modular_multiply<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modmul, P, a, b)
}

/// Calculate the multiplicative inverse of `value` under the modulus.
/// This function assumes that `value` and `modulus` are coprime.
#[inline(always)]
pub const fn modular_multiplicative_inverse<const P: u64>(value: u64) -> u64 {
    auto_integer_size_call!(modmulinv, P, value)
}

/// Calculate `(base ^ exponent) % modulus`.
/// This function assumes that `modulus` is not zero.
#[inline(always)]
pub const fn modular_exponentiate<const P: u64>(base: u64, exponent: u64) -> u64 {
    auto_integer_size_call!(modexp, P, base, exponent)
}

/// Solve a system of congruences using the Chinese Remainder Theorem.
/// This function assumes that all moduli are coprime and that their product fits in 128 bits.
pub fn chinese_remainder_theorem(remainders: &[u64], moduli: &[u64]) -> u64 {
    let mut result = 0;
    let mod_product = moduli.iter().product();

    for (remainder, modulus) in remainders.iter().zip(moduli.iter()) {
        let m_i = mod_product / modulus;
        let inverse_m_i = modmulinv_dyn(m_i % modulus, *modulus);
        let m_i_times_inverse = modmul_dyn(m_i, inverse_m_i, mod_product);
        let term = modmul_dyn(*remainder, m_i_times_inverse, mod_product);
        result = modadd_dyn(result, term, mod_product);
    }

    result
}

fn modadd_dyn(a: u64, b: u64, modulus: u64) -> u64 {
    modadd!(u64, a, b, modulus)
}

fn modsub_dyn(a: u64, b: u64, modulus: u64) -> u64 {
    modsub!(u64, a, b, modulus)
}

fn modmul_dyn(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 * b as u128) % modulus as u128) as u64
}

fn modmulinv_dyn(value: u64, modulus: u64) -> u64 {
    macro_rules! call_modsub_dyn {
        ($a:expr, $b:expr) => {
            modsub_dyn($a, $b, modulus)
        };
    }
    macro_rules! call_modmul_dyn {
        ($a:expr, $b:expr) => {
            modmul_dyn($a, $b, modulus)
        };
    }
    modmulinv!(u64, value, modulus, call_modsub_dyn, call_modmul_dyn)
}
