macro_rules! define_modular_arithmetic_functions {
    ($type:ty, $modadd_name:ident, $modsub_name:ident, $modmul_name:ident, $modmulinv_name:ident) => {
        #[inline(always)]
        const fn $modadd_name<const P: u64>(a: $type, b: $type) -> $type {
            let modulus = P as $type;

            // Overflow-safe alternative to if (a + b) >= modulus
            if a >= (modulus - b) {
                // a + b % modulus would overflow
                a - (modulus - b)
            } else {
                // The numbers are small enough that this does not overflow
                (a + b) % modulus
            }
        }

        #[inline(always)]
        const fn $modsub_name<const P: u64>(a: $type, b: $type) -> $type {
            let modulus = P as $type;

            if a >= b {
                // This will not underflow since b is not larger than a
                a - b
            } else {
                // Overflow-safe alternative to a + modulus - b
                modulus - (b - a)
            }
        }

        #[inline(always)]
        const fn $modmul_name<const P: u64>(a: $type, b: $type) -> $type {
            let mut result = 0;

            // Swap a and b if b is larger.
            // This can reduce the number of loop iterations in the double and add algorithm.
            // On average this provides roughly a 300+% performance boost.
            let (mut a, mut b) = if b > a { (b, a) } else { (a, b) };

            while b > 0 {
                if (b & 1) == 1 {
                    // Add
                    result = $modadd_name::<P>(result, a);
                }

                // Double
                a = $modadd_name::<P>(a, a);
                b >>= 1;
            }

            result
        }

        #[inline(always)]
        fn $modmulinv_name<const P: u64>(value: $type) -> $type {
            let modulus = P as $type;
            let mut a = modulus;
            let mut b = value;
            let mut quotient = a / b;
            let mut remainder = a - quotient * b;
            let mut s2 = <$type>::from(1u32);
            let mut s3 = modulus - quotient;

            while remainder != <$type>::from(0u32) {
                a = b;
                b = remainder;
                quotient = a / b;
                remainder = a - quotient * b;
                let s1 = s2;
                s2 = s3;
                s3 = $modsub_name::<P>(s1, $modmul_name::<P>(quotient, s2));
            }

            if b != <$type>::from(1u32) {
                panic!("gcd({}, {}) must be 1 since p has to be prime. But the gcd is not 1, thus p is not prime", value, modulus);
            }

            s2
        }
    }
}

define_modular_arithmetic_functions!(u32, modadd_u32, modsub_u32, modmul_u32, modmulinv_u32);
define_modular_arithmetic_functions!(u64, modadd_u64, modsub_u64, modmul_u64, modmulinv_u64);

macro_rules! auto_integer_size_call {
    ($func_u32:ident, $func_u64:ident, $max:expr, $($arg:expr),+) => {
        if $max <= u32::MAX as u64 {
            $func_u32::<$max>($($arg as u32),+) as u64
        } else {
            $func_u64::<$max>($($arg),+)
        }
    };
}

/// Calculate a + b under modulus without an overflow
/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
pub const fn modular_add<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modadd_u32, modadd_u64, P, a, b)
}

/// Calculate a - b under modulus without an overflow or underflow
/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
pub const fn modular_subtract<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modsub_u32, modsub_u64, P, a, b)
}

/// This function assumes that a and b are within the bounds of modulus
#[inline(always)]
pub const fn modular_multiply<const P: u64>(a: u64, b: u64) -> u64 {
    auto_integer_size_call!(modmul_u32, modmul_u64, P, a, b)
}

#[inline(always)]
pub fn modular_multiplicative_inverse<const P: u64>(value: u64) -> u64 {
    auto_integer_size_call!(modmulinv_u32, modmulinv_u64, P, value)
}

pub const fn modular_exponentiate<const P: u64>(base: u64, exponent: u64) -> u64 {
    let mut result = 1;
    if let Some(exponent_msb) = exponent.checked_ilog2() {
        let mut i = exponent_msb + 1;
        while i > 0 {
            i -= 1;

            // Square
            result = modular_multiply::<P>(result, result);

            if (exponent & (1 << i)) != 0 {
                // Multiply
                result = modular_multiply::<P>(result, base);
            }
        }
    }

    result
}
