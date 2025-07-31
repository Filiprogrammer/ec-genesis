use crate::modular_arithmetic::modular_exponentiate;

pub const fn fermat_primality_test<const P: u64>() -> bool {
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
