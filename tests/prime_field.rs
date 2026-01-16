#![feature(adt_const_params, const_convert, const_trait_impl)]

use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::{Field, FieldValue};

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

    assert_eq!(root, field.value(66));
}
