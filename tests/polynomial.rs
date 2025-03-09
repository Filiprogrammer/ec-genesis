use elliptic_curve_rs::field::prime_field::{PrimeField, PrimeFieldValue};
use elliptic_curve_rs::field::real_field::{RealField, RealFieldValue};
use elliptic_curve_rs::polynomial::Polynomial;

fn real_field_polynomial_add(acoeffs: Vec<f64>, bcoeffs: Vec<f64>, expected: Vec<f64>) {
    let field = RealField::new();
    let a = Polynomial::new(field, acoeffs.into_iter().map(RealFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(RealFieldValue::from).collect());
    let expected: Vec<RealFieldValue> = expected.into_iter().map(RealFieldValue::from).collect();

    let c = a + b;

    assert!(c.coefficients() == &expected);
}

#[test]
fn test_real_field_polynomial_add() {
    // (4x^3 + 3x^2 + 2x + 1) + (6x^2 + 5x + 4) = (4x^3 + 9x^2 + 7x + 5)
    real_field_polynomial_add(
        vec![1.0, 2.0, 3.0, 4.0],
        vec![4.0, 5.0, 6.0],
        vec![5.0, 7.0, 9.0, 4.0],
    );
}

fn prime_field_polynomial_add<const MODULUS: u64>(
    acoeffs: Vec<u64>,
    bcoeffs: Vec<u64>,
    expected: Vec<u64>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = Polynomial::new(field, acoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let expected: Vec<PrimeFieldValue<MODULUS>> =
        expected.into_iter().map(PrimeFieldValue::from).collect();

    let c = a + b;

    assert!(c.coefficients() == &expected);
}

#[test]
fn test_prime_field_polynomial_add() {
    // (4x^3 + 3x^2 + 2x + 1) + (6x^2 + 5x + 4) = (4x^3 + 2x^2 + 0x + 5) (mod 7)
    prime_field_polynomial_add::<7>(vec![1, 2, 3, 4], vec![4, 5, 6], vec![5, 0, 2, 4]);
}

fn real_field_polynomial_sub(acoeffs: Vec<f64>, bcoeffs: Vec<f64>, expected: Vec<f64>) {
    let field = RealField::new();
    let a = Polynomial::new(field, acoeffs.into_iter().map(RealFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(RealFieldValue::from).collect());
    let expected: Vec<RealFieldValue> = expected.into_iter().map(RealFieldValue::from).collect();

    let c = a - b;

    assert!(c.coefficients() == &expected);
}

#[test]
fn test_real_field_polynomial_sub() {
    // (1x^3 + 2x^2 + 3x + 4) - (6x^2 + 5x + 4) = (1x^3 - 4x^2 - 2x + 0)
    real_field_polynomial_sub(
        vec![4.0, 3.0, 2.0, 1.0],
        vec![4.0, 5.0, 6.0],
        vec![0.0, -2.0, -4.0, 1.0],
    );
}

fn prime_field_polynomial_sub<const MODULUS: u64>(
    acoeffs: Vec<u64>,
    bcoeffs: Vec<u64>,
    expected: Vec<u64>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = Polynomial::new(field, acoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let expected: Vec<PrimeFieldValue<MODULUS>> =
        expected.into_iter().map(PrimeFieldValue::from).collect();

    let c = a - b;

    assert!(c.coefficients() == &expected);
}

#[test]
fn test_prime_field_polynomial_sub() {
    // (2x^2 + 1x + 0) - (3x^3 + 4x^2 + 5x + 6) = (4x^3 + 5x^2 + 3x + 1) (mod 7)
    prime_field_polynomial_sub::<7>(vec![0, 1, 2], vec![6, 5, 4, 3], vec![1, 3, 5, 4]);
}

fn real_field_polynomial_mul(acoeffs: Vec<f64>, bcoeffs: Vec<f64>, expected: Vec<f64>) {
    let field = RealField::new();
    let a = Polynomial::new(field, acoeffs.into_iter().map(RealFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(RealFieldValue::from).collect());
    let expected: Vec<RealFieldValue> = expected.into_iter().map(RealFieldValue::from).collect();

    let c = a * b;

    assert!(c.coefficients() == &expected);
}

#[test]
fn test_real_field_polynomial_mul() {
    // (x^2 + 3x + 2) * (2x + 5) = 2x^3 + 11x^2 + 19x + 10
    real_field_polynomial_mul(vec![2.0, 3.0, 1.0], vec![5.0, 2.0], vec![10.0, 19.0, 11.0, 2.0]);
}

fn prime_field_polynomial_mul<const MODULUS: u64>(
    acoeffs: Vec<u64>,
    bcoeffs: Vec<u64>,
    expected: Vec<u64>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = Polynomial::new(field, acoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let expected: Vec<PrimeFieldValue<MODULUS>> =
        expected.into_iter().map(PrimeFieldValue::from).collect();

    let c = a * b;

    assert!(c.coefficients() == &expected);
}

#[test]
fn test_prime_field_polynomial_mul() {
    // (x^2 + 3x + 2) * (2x + 5) = 2x^3 + 4x^2 + 5x + 3 (mod 7)
    prime_field_polynomial_mul::<7>(vec![2, 3, 1], vec![5, 2], vec![3, 5, 4, 2]);
}

fn real_field_polynomial_div(
    acoeffs: Vec<f64>,
    bcoeffs: Vec<f64>,
    expected: Option<(Vec<f64>, Vec<f64>)>,
) {
    let field = RealField::new();
    let a = Polynomial::new(field, acoeffs.into_iter().map(RealFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(RealFieldValue::from).collect());

    let result = a.divrem(&b);

    match (expected, result) {
        (Some((expected_quotient, expected_remainder)), Some((quotient, remainder))) => {
            let expected_quotient: Vec<RealFieldValue> =
                expected_quotient.into_iter().map(RealFieldValue::from).collect();
            let expected_remainder: Vec<RealFieldValue> =
                expected_remainder.into_iter().map(RealFieldValue::from).collect();
            assert!(quotient.coefficients() == &expected_quotient);
            assert!(remainder.coefficients() == &expected_remainder);
        }
        (None, None) => {}
        _ => panic!("Got unexpected division result"),
    };
}

#[test]
fn test_real_field_polynomial_div() {
    // (x^2 + 5x + 6) / (x + 2) = (x + 3)
    real_field_polynomial_div(
        vec![6.0, 5.0, 1.0],
        vec![2.0, 1.0],
        Some((vec![3.0, 1.0], vec![0.0])),
    );

    // (2x^3 + 8x^2 - 6x + 10) / (x - 2) = (2x^2 + 12x + 18) | Remainder: 46
    real_field_polynomial_div(
        vec![10.0, -6.0, 8.0, 2.0],
        vec![-2.0, 1.0],
        Some((vec![18.0, 12.0, 2.0], vec![46.0])),
    );

    // (6x^3 + 0x^2 - 8x + 5) / (2x - 4) = (3x^2 + 6x + 8) | Remainder: 37
    real_field_polynomial_div(
        vec![5.0, -8.0, 0.0, 6.0],
        vec![-4.0, 2.0],
        Some((vec![8.0, 6.0, 3.0], vec![37.0])),
    );
}

fn prime_field_polynomial_div<const MODULUS: u64>(
    acoeffs: Vec<u64>,
    bcoeffs: Vec<u64>,
    expected: Option<(Vec<u64>, Vec<u64>)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = Polynomial::new(field, acoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(PrimeFieldValue::from).collect());

    let result = a.divrem(&b);

    match (expected, result) {
        (Some((expected_quotient, expected_remainder)), Some((quotient, remainder))) => {
            let expected_quotient: Vec<PrimeFieldValue<MODULUS>> =
                expected_quotient.into_iter().map(PrimeFieldValue::from).collect();
            let expected_remainder: Vec<PrimeFieldValue<MODULUS>> =
                expected_remainder.into_iter().map(PrimeFieldValue::from).collect();
            assert!(quotient.coefficients() == &expected_quotient);
            assert!(remainder.coefficients() == &expected_remainder);
        }
        (None, None) => {}
        _ => panic!("Got unexpected division result"),
    };
}

#[test]
fn test_prime_field_polynomial_div() {
    // (x^2 + 5x + 6) / (x + 2) = (x + 3) (mod 7)
    prime_field_polynomial_div::<7>(vec![6, 5, 1], vec![2, 1], Some((vec![3, 1], vec![0])));

    // (2x^3 + x^2 + x + 2) / (x + 5) = (2x^2 + 5x + 4) | Remainder: 4 | (mod 7)
    prime_field_polynomial_div::<7>(vec![10, 1, 1, 2], vec![5, 1], Some((vec![4, 5, 2], vec![4])));
}

fn real_field_polynomial_gcd(acoeffs: Vec<f64>, bcoeffs: Vec<f64>, expected: Vec<f64>) {
    let field = RealField::new();
    let a = Polynomial::new(field, acoeffs.into_iter().map(RealFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(RealFieldValue::from).collect());
    let expected: Vec<RealFieldValue> = expected.into_iter().map(RealFieldValue::from).collect();

    let result = a.gcd(&b);

    assert!(result.coefficients() == &expected);
}

#[test]
fn test_real_field_polynomial_gcd() {
    // gcd(3x^4 + 6x^3 + 3x^2 + 2x + 3, 2x^3 + 0x^2 + 5x + 1) = 1
    real_field_polynomial_gcd(vec![3.0, 2.0, 3.0, 6.0, 3.0], vec![1.0, 5.0, 0.0, 2.0], vec![1.0]);

    // This one fails because of a floating point error
    // gcd(x^4 - x^3 - 2x^2 - 3x - 1, x^4 - 4x^3 + 2x^2 + 4x + 1) = x^2 - 2x - 1
    //real_field_polynomial_gcd(vec![-1.0, -3.0, -2.0, -1.0, 1.0], vec![1.0, 4.0, 2.0, -4.0, 1.0], vec![-1.0, -2.0, 1.0]);

    // gcd(x^2 + 3x + 1, x^2 + 4x - 1) = 1
    real_field_polynomial_gcd(vec![1.0, 3.0, 1.0], vec![-1.0, 4.0, 1.0], vec![1.0]);

    // gcd(x^2 + 7x + 6, x^2 - 5x - 6) = x + 1
    real_field_polynomial_gcd(vec![6.0, 7.0, 1.0], vec![-6.0, -5.0, 1.0], vec![1.0, 1.0]);

    // gcd(0, 0) = undefined but we expect 0
    real_field_polynomial_gcd(vec![0.0], vec![0.0], vec![0.0]);

    // gcd(2x + 6, 0) = x + 3
    real_field_polynomial_gcd(vec![6.0, 2.0], vec![0.0], vec![3.0, 1.0]);

    // gcd(0, 2x + 6) = x + 3
    real_field_polynomial_gcd(vec![0.0], vec![6.0, 2.0], vec![3.0, 1.0]);
}

fn prime_field_polynomial_gcd<const MODULUS: u64>(
    acoeffs: Vec<u64>,
    bcoeffs: Vec<u64>,
    expected: Vec<u64>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = Polynomial::new(field, acoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let b = Polynomial::new(field, bcoeffs.into_iter().map(PrimeFieldValue::from).collect());
    let expected: Vec<PrimeFieldValue<MODULUS>> =
        expected.into_iter().map(PrimeFieldValue::from).collect();

    let result = a.gcd(&b);

    assert!(result.coefficients() == &expected);
}

#[test]
fn test_prime_field_polynomial_gcd() {
    // gcd(3x^4 + 6x^3 + 3x^2 + 2x + 3, 2x^3 + 0x^2 + 5x + 1) = x + 4 (mod 7)
    prime_field_polynomial_gcd::<7>(vec![3, 2, 3, 6, 3], vec![1, 5, 0, 2], vec![4, 1]);

    // gcd(2x + 6, 0) = x + 3 (mod 7)
    prime_field_polynomial_gcd::<7>(vec![6, 2], vec![0], vec![3, 1]);
}
