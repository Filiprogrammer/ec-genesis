macro_rules! impl_modadd {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modadd<const P: u64>(a: $T, b: $T) -> $T {
            let modulus = P as $T;

            // Overflow-safe alternative to if (a + b) >= modulus
            if a >= (modulus - b) {
                // a + b % modulus would overflow
                a - (modulus - b)
            } else {
                // The numbers are small enough that this does not overflow
                (a + b) % modulus
            }
        }
    };
}

macro_rules! impl_modsub {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modsub<const P: u64>(a: $T, b: $T) -> $T {
            let modulus = P as $T;

            if a >= b {
                // This will not underflow since b is not larger than a
                a - b
            } else {
                // Overflow-safe alternative to a + modulus - b
                modulus - (b - a)
            }
        }
    };
}

macro_rules! impl_modmul {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modmul<const P: u64>(a: $T, b: $T) -> $T {
            let mut result = 0;

            // Swap a and b if b is larger.
            // This can reduce the number of loop iterations in the double and add algorithm.
            // On average this provides roughly a 300+% performance boost.
            let (mut a, mut b) = if b > a { (b, a) } else { (a, b) };

            while b > 0 {
                if (b & 1) == 1 {
                    // Add
                    result = modadd::<P>(result, a);
                }

                // Double
                a = modadd::<P>(a, a);
                b >>= 1;
            }

            result
        }
    };
}

macro_rules! impl_modmulinv {
    ($(#[$attr:meta],)* $T:ty) => {
        // Extended Euclidean algorithm for multiplicative inverse
        $(#[$attr])*
        pub(super) const fn modmulinv<const P: u64>(value: $T) -> $T {
            let modulus = P as $T;
            let mut a = modulus;
            let mut b = value;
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
                s3 = modsub::<P>(s1, modmul::<P>(quotient, s2));
            }

            assert!(b == 1, "Modular inverse requires gcd = 1 (inputs must be coprime)");

            s2
        }
    };
}

macro_rules! impl_modexp {
    ($(#[$attr:meta],)* $T:ty) => {
        $(#[$attr])*
        pub(super) const fn modexp<const P: u64>(base: $T, exponent: $T) -> $T {
            let mut result = 1;
            if let Some(exponent_msb) = exponent.checked_ilog2() {
                let mut i = exponent_msb + 1;
                while i > 0 {
                    i -= 1;

                    // Square
                    result = modmul::<P>(result, result);

                    if (exponent & (1 << i)) != 0 {
                        // Multiply
                        result = modmul::<P>(result, base);
                    }
                }
            }

            result
        }
    };
}

mod u32_impl {
    impl_modadd!(#[inline(always)], u32);
    impl_modsub!(#[inline(always)], u32);
    impl_modmul!(#[inline(always)], u32);
    impl_modmulinv!(#[inline], u32);
    impl_modexp!(u32);
}

mod u64_impl {
    impl_modadd!(#[inline(always)], u64);
    impl_modsub!(#[inline(always)], u64);
    impl_modmul!(#[inline(always)], u64);
    impl_modmulinv!(u64);
    impl_modexp!(u64);
}

macro_rules! auto_integer_size_call {
    ($func_u32:path, $func_u64:path, $max:expr, $($arg:expr),+) => {
        if $max <= u32::MAX as u64 {
            use $func_u32 as f;
            f::<$max>($($arg as u32),+) as u64
        } else {
            use $func_u64 as f;
            f::<$max>($($arg),+)
        }
    };
}

/// Calculate a + b under modulus without an overflow
/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
pub const fn modular_add<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(u32_impl::modadd, u64_impl::modadd, P, a, b)
}

/// Calculate a - b under modulus without an overflow or underflow
/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
pub const fn modular_subtract<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(u32_impl::modsub, u64_impl::modsub, P, a, b)
}

/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
pub const fn modular_multiply<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(u32_impl::modmul, u64_impl::modmul, P, a, b)
}

#[inline(always)]
pub const fn modular_multiplicative_inverse<const P: u64>(value: u64) -> u64 {
    auto_integer_size_call!(u32_impl::modmulinv, u64_impl::modmulinv, P, value)
}

#[inline(always)]
pub const fn modular_exponentiate<const P: u64>(base: u64, exponent: u64) -> u64 {
    auto_integer_size_call!(u32_impl::modexp, u64_impl::modexp, P, base, exponent)
}
