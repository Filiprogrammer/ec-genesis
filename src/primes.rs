use crate::modular_arithmetic::modular_exponentiate;

pub const fn fermat_primality_test<const P: u128>() -> bool {
    if P < 2 {
        return false;
    }

    let mut a = 2;
    let max_a = if P > 9 { 9 } else { P };
    while a < max_a {
        if modular_exponentiate::<P>(a, P - 1) != 1 {
            return false;
        }

        a += 1;
    }

    true
}

pub fn next_prime(n: u128) -> u128 {
    if n == 1 {
        return 2;
    }

    let mut next = n + if n.is_multiple_of(2) { 1 } else { 2 };

    loop {
        let mut is_prime = true;

        for i in 2..=next.isqrt() {
            if next.is_multiple_of(i) {
                is_prime = false;
                break;
            }
        }

        if is_prime {
            return next;
        }

        next += 2;
    }
}
