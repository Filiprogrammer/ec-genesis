use elliptic_curve_rs::field::prime_field::{PrimeField, PrimeFieldValue};
use elliptic_curve_rs::field::Field;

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
    let n = PrimeFieldValue::from(50);

    let root = field.cbrt(&n);

    assert!(root == PrimeFieldValue::from(66));
}
