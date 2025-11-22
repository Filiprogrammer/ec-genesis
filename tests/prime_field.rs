use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::{DepressedCubicRoots, Field, FieldValue};

#[test]
fn test_prime_field_prime_p() {
    assert!(PrimeField::<7>::new().is_ok());
    assert!(PrimeField::<15606866381837752733>::new().is_ok())
}

#[test]
fn test_prime_field_non_prime_p() {
    assert!(PrimeField::<100>::new().is_err());
    assert!(PrimeField::<12001664402606704623>::new().is_err())
}

#[test]
fn test_prime_field_cbrt() {
    let field = PrimeField::<101>::new().unwrap();
    let n = field.value(50);

    let root = n.cbrt();

    assert!(root == field.value(66));
}

fn prime_field_solve_depressed_cubic<const MODULUS: u128>(a: u128, b: u128, expected: Vec<u128>) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let result = field.solve_depressed_cubic(&a, &b);

    let roots = match result {
        DepressedCubicRoots::Three(x1, x2, x3) => vec![x1, x2, x3],
        DepressedCubicRoots::Two(x1, x2) => vec![x1, x2],
        DepressedCubicRoots::One(x1) => vec![x1],
        DepressedCubicRoots::None => vec![],
    };

    assert!(roots.len() == expected.len());
    for e in expected {
        assert_eq!(roots.iter().filter(|&x| x == &e).count(), 1);
    }
}

#[test]
fn test_prime_field_solve_depressed_cubic() {
    // 0 = x^3 + x + 2 (mod 3) | x = 2
    prime_field_solve_depressed_cubic::<3>(1, 2, vec![2]);

    // 0 = x^3 + 4x + 3 (mod 5) | x = no solution
    prime_field_solve_depressed_cubic::<5>(4, 3, vec![]);

    // 0 = x^3 + 2x + 3 (mod 7) | x = 6
    prime_field_solve_depressed_cubic::<7>(2, 3, vec![6]);

    // 0 = x^3 + 9x + 1 (mod 11) | x = 1, 3, 7
    prime_field_solve_depressed_cubic::<11>(9, 1, vec![1, 3, 7]);
}
