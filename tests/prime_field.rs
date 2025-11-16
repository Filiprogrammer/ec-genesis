#![feature(adt_const_params, const_convert, const_trait_impl)]

use elliptic_curve_rs::bigint::u256::U256;
use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::{DepressedCubicRoots, Field, FieldValue};

#[test]
fn test_prime_field_prime_p() {
    assert!(PrimeField::<{ 7.into() }>::new().is_ok());
    assert!(PrimeField::<{ 15606866381837752733.into() }>::new().is_ok())
}

#[test]
fn test_prime_field_non_prime_p() {
    assert!(PrimeField::<{ 100.into() }>::new().is_err());
    assert!(PrimeField::<{ 12001664402606704623.into() }>::new().is_err())
}

#[test]
fn test_prime_field_cbrt() {
    let field = PrimeField::<{ 101.into() }>::new().unwrap();
    let n = field.value(50);

    let root = n.cbrt();

    assert!(root == field.value(66));
}

fn prime_field_solve_depressed_cubic<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    expected: Vec<impl Into<U256>>,
) {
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
    prime_field_solve_depressed_cubic::<{ 3.into() }>(1, 2, vec![2]);

    // 0 = x^3 + 4x + 3 (mod 5) | x = no solution
    prime_field_solve_depressed_cubic::<{ 5.into() }>(4, 3, Vec::<u128>::new());

    // 0 = x^3 + 2x + 3 (mod 7) | x = 6
    prime_field_solve_depressed_cubic::<{ 7.into() }>(2, 3, vec![6]);

    // 0 = x^3 + 9x + 1 (mod 11) | x = 1, 3, 7
    prime_field_solve_depressed_cubic::<{ 11.into() }>(9, 1, vec![1, 3, 7]);
}
