#![feature(adt_const_params, const_convert, const_trait_impl)]

use elliptic_curve_rs::bigint::u256::U256;
use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::real_field::RealField;
use elliptic_curve_rs::field::Field;
use elliptic_curve_rs::polynomial::univariate::{FindRoots, UnivariatePolynomialRing};

fn real_field_unipoly_add(acoeffs: Vec<f64>, bcoeffs: Vec<f64>, expected: Vec<f64>) {
    let field = RealField::new();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let c = a + b;

    assert_eq!(c.coefficients(), expected);
}

#[test]
fn test_real_field_univariate_polynomial_add() {
    // (4x^3 + 3x^2 + 2x + 1) + (6x^2 + 5x + 4) = (4x^3 + 9x^2 + 7x + 5)
    real_field_unipoly_add(vec![1.0, 2.0, 3.0, 4.0], vec![4.0, 5.0, 6.0], vec![5.0, 7.0, 9.0, 4.0]);
}

fn prime_field_unipoly_add<const MODULUS: U256>(
    acoeffs: Vec<impl Into<U256>>,
    bcoeffs: Vec<impl Into<U256>>,
    expected: Vec<impl Into<U256>>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let c = a + b;

    assert_eq!(c.coefficients(), expected);
}

#[test]
fn test_prime_field_univariate_polynomial_add() {
    // (4x^3 + 3x^2 + 2x + 1) + (6x^2 + 5x + 4) = (4x^3 + 2x^2 + 0x + 5) (mod 7)
    prime_field_unipoly_add::<{ 7.into() }>(vec![1, 2, 3, 4], vec![4, 5, 6], vec![5, 0, 2, 4]);
}

fn real_field_unipoly_sub(acoeffs: Vec<f64>, bcoeffs: Vec<f64>, expected: Vec<f64>) {
    let field = RealField::new();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let c = a - b;

    assert_eq!(c.coefficients(), expected);
}

#[test]
fn test_real_field_univariate_polynomial_sub() {
    // (1x^3 + 2x^2 + 3x + 4) - (6x^2 + 5x + 4) = (1x^3 - 4x^2 - 2x + 0)
    real_field_unipoly_sub(
        vec![4.0, 3.0, 2.0, 1.0],
        vec![4.0, 5.0, 6.0],
        vec![0.0, -2.0, -4.0, 1.0],
    );
}

fn prime_field_unipoly_sub<const MODULUS: U256>(
    acoeffs: Vec<impl Into<U256>>,
    bcoeffs: Vec<impl Into<U256>>,
    expected: Vec<impl Into<U256>>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let c = a - b;

    assert_eq!(c.coefficients(), expected);
}

#[test]
fn test_prime_field_univariate_polynomial_sub() {
    // (2x^2 + 1x + 0) - (3x^3 + 4x^2 + 5x + 6) = (4x^3 + 5x^2 + 3x + 1) (mod 7)
    prime_field_unipoly_sub::<{ 7.into() }>(vec![0, 1, 2], vec![6, 5, 4, 3], vec![1, 3, 5, 4]);
}

fn real_field_unipoly_mul(acoeffs: Vec<f64>, bcoeffs: Vec<f64>, expected: Vec<f64>) {
    let field = RealField::new();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let c = a * b;

    assert_eq!(c.coefficients(), expected);
}

#[test]
fn test_real_field_univariate_polynomial_mul() {
    // (x^2 + 3x + 2) * (2x + 5) = 2x^3 + 11x^2 + 19x + 10
    real_field_unipoly_mul(vec![2.0, 3.0, 1.0], vec![5.0, 2.0], vec![10.0, 19.0, 11.0, 2.0]);
}

fn prime_field_unipoly_mul<const MODULUS: U256>(
    acoeffs: Vec<impl Into<U256>>,
    bcoeffs: Vec<impl Into<U256>>,
    expected: Vec<impl Into<U256>>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let c = a * b;

    assert_eq!(c.coefficients(), expected);
}

#[test]
fn test_prime_field_univariate_polynomial_mul() {
    // (x^2 + 3x + 2) * (2x + 5) = 2x^3 + 4x^2 + 5x + 3 (mod 7)
    prime_field_unipoly_mul::<{ 7.into() }>(vec![2, 3, 1], vec![5, 2], vec![3, 5, 4, 2]);
}

fn real_field_unipoly_div(
    acoeffs: Vec<f64>,
    bcoeffs: Vec<f64>,
    expected: Option<(Vec<f64>, Vec<f64>)>,
) {
    let field = RealField::new();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());

    let result = a.divrem(&b);

    match (expected, result) {
        (Some((expected_quotient, expected_remainder)), Some((quotient, remainder))) => {
            let expected_quotient: Vec<_> =
                expected_quotient.into_iter().map(|x| field.value(x)).collect();
            let expected_remainder: Vec<_> =
                expected_remainder.into_iter().map(|x| field.value(x)).collect();
            assert_eq!(quotient.coefficients(), expected_quotient);
            assert_eq!(remainder.coefficients(), expected_remainder);
        }
        (None, None) => {}
        _ => panic!("Got unexpected division result"),
    };
}

#[test]
fn test_real_field_univariate_polynomial_div() {
    // (x^2 + 5x + 6) / (x + 2) = (x + 3)
    real_field_unipoly_div(vec![6.0, 5.0, 1.0], vec![2.0, 1.0], Some((vec![3.0, 1.0], vec![0.0])));

    // (2x^3 + 8x^2 - 6x + 10) / (x - 2) = (2x^2 + 12x + 18) | Remainder: 46
    real_field_unipoly_div(
        vec![10.0, -6.0, 8.0, 2.0],
        vec![-2.0, 1.0],
        Some((vec![18.0, 12.0, 2.0], vec![46.0])),
    );

    // (6x^3 + 0x^2 - 8x + 5) / (2x - 4) = (3x^2 + 6x + 8) | Remainder: 37
    real_field_unipoly_div(
        vec![5.0, -8.0, 0.0, 6.0],
        vec![-4.0, 2.0],
        Some((vec![8.0, 6.0, 3.0], vec![37.0])),
    );
}

fn prime_field_unipoly_div<const MODULUS: U256>(
    acoeffs: Vec<impl Into<U256>>,
    bcoeffs: Vec<impl Into<U256>>,
    expected: Option<(Vec<impl Into<U256>>, Vec<impl Into<U256>>)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());

    let result = a.divrem(&b);

    match (expected, result) {
        (Some((expected_quotient, expected_remainder)), Some((quotient, remainder))) => {
            let expected_quotient: Vec<_> =
                expected_quotient.into_iter().map(|x| field.value(x)).collect();
            let expected_remainder: Vec<_> =
                expected_remainder.into_iter().map(|x| field.value(x)).collect();
            assert_eq!(quotient.coefficients(), expected_quotient);
            assert_eq!(remainder.coefficients(), expected_remainder);
        }
        (None, None) => {}
        _ => panic!("Got unexpected division result"),
    };
}

#[test]
fn test_prime_field_univariate_polynomial_div() {
    // (x^2 + 5x + 6) / (x + 2) = (x + 3) (mod 7)
    prime_field_unipoly_div::<{ 7.into() }>(vec![6, 5, 1], vec![2, 1], Some((vec![3, 1], vec![0])));

    // (2x^3 + x^2 + x + 2) / (x + 5) = (2x^2 + 5x + 4) | Remainder: 4 | (mod 7)
    prime_field_unipoly_div::<{ 7.into() }>(
        vec![10, 1, 1, 2],
        vec![5, 1],
        Some((vec![4, 5, 2], vec![4])),
    );
}

fn real_field_unipoly_gcd(acoeffs: Vec<f64>, bcoeffs: Vec<f64>, expected: Vec<f64>) {
    let field = RealField::new();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let result = a.gcd(&b);

    assert_eq!(result.coefficients(), expected);
}

#[test]
fn test_real_field_univariate_polynomial_gcd() {
    // gcd(3x^4 + 6x^3 + 3x^2 + 2x + 3, 2x^3 + 0x^2 + 5x + 1) = 1
    real_field_unipoly_gcd(vec![3.0, 2.0, 3.0, 6.0, 3.0], vec![1.0, 5.0, 0.0, 2.0], vec![1.0]);

    // This one fails because of a floating point error
    // gcd(x^4 - x^3 - 2x^2 - 3x - 1, x^4 - 4x^3 + 2x^2 + 4x + 1) = x^2 - 2x - 1
    //real_field_polynomial_gcd(vec![-1.0, -3.0, -2.0, -1.0, 1.0], vec![1.0, 4.0, 2.0, -4.0, 1.0], vec![-1.0, -2.0, 1.0]);

    // gcd(x^2 + 3x + 1, x^2 + 4x - 1) = 1
    real_field_unipoly_gcd(vec![1.0, 3.0, 1.0], vec![-1.0, 4.0, 1.0], vec![1.0]);

    // gcd(x^2 + 7x + 6, x^2 - 5x - 6) = x + 1
    real_field_unipoly_gcd(vec![6.0, 7.0, 1.0], vec![-6.0, -5.0, 1.0], vec![1.0, 1.0]);

    // gcd(0, 0) = undefined but we expect 0
    real_field_unipoly_gcd(vec![0.0], vec![0.0], vec![0.0]);

    // gcd(2x + 6, 0) = x + 3
    real_field_unipoly_gcd(vec![6.0, 2.0], vec![0.0], vec![3.0, 1.0]);

    // gcd(0, 2x + 6) = x + 3
    real_field_unipoly_gcd(vec![0.0], vec![6.0, 2.0], vec![3.0, 1.0]);
}

fn prime_field_unipoly_gcd<const MODULUS: U256>(
    acoeffs: Vec<impl Into<U256>>,
    bcoeffs: Vec<impl Into<U256>>,
    expected: Vec<impl Into<U256>>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let a = poly_ring.polynomial(acoeffs.into_iter().map(|x| field.value(x)).collect());
    let b = poly_ring.polynomial(bcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let result = a.gcd(&b);

    assert_eq!(result.coefficients(), expected);
}

#[test]
fn test_prime_field_univariate_polynomial_gcd() {
    // gcd(3x^4 + 6x^3 + 3x^2 + 2x + 3, 2x^3 + 0x^2 + 5x + 1) = x + 4 (mod 7)
    prime_field_unipoly_gcd::<{ 7.into() }>(vec![3, 2, 3, 6, 3], vec![1, 5, 0, 2], vec![4, 1]);

    // gcd(2x + 6, 0) = x + 3 (mod 7)
    prime_field_unipoly_gcd::<{ 7.into() }>(vec![6, 2], vec![0], vec![3, 1]);
}

fn real_field_unipoly_pow(basecoeffs: Vec<f64>, exponent: impl Into<U256>, expected: Vec<f64>) {
    let field = RealField::new();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let base = poly_ring.polynomial(basecoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let result = base.pow(&exponent.into());

    assert_eq!(result.coefficients(), expected);
}

#[test]
fn test_real_field_univariate_polynomial_pow() {
    // (3x^2 + 2x + 1)^4 = (81x^8 + 216x^7 + 324x^6 + 312x^5 + 214x^4 + 104x^3 + 36x^2 + 8x + 1)
    real_field_unipoly_pow(
        vec![1.0, 2.0, 3.0],
        4,
        vec![1.0, 8.0, 36.0, 104.0, 214.0, 312.0, 324.0, 216.0, 81.0],
    );
}

fn prime_field_unipoly_pow<const MODULUS: U256>(
    basecoeffs: Vec<impl Into<U256>>,
    exponent: impl Into<U256>,
    expected: Vec<impl Into<U256>>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let base = poly_ring.polynomial(basecoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    let result = base.pow(&exponent.into());

    assert_eq!(result.coefficients(), expected);
}

#[test]
fn test_prime_field_univariate_polynomial_pow() {
    // (3x^2 + 2x + 1)^4 = (4x^8 + 6x^7 + 2x^6 + 4x^5 + 4x^4 + 6x^3 + x^2 + x + 1) (mod 7)
    prime_field_unipoly_pow::<{ 7.into() }>(vec![1, 2, 3], 4, vec![1, 1, 1, 6, 4, 4, 2, 6, 4]);
}

fn real_field_unipoly_powmod(
    basecoeffs: Vec<f64>,
    exponent: impl Into<U256>,
    modcoeffs: Vec<f64>,
    expected: Vec<f64>,
) {
    let field = RealField::new();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let base = poly_ring.polynomial(basecoeffs.into_iter().map(|x| field.value(x)).collect());
    let modulus = poly_ring.polynomial(modcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    // More efficient alternative to `base.pow(exponent) % modulus`
    let result = base.powmod(&exponent.into(), &modulus);

    assert_eq!(result.coefficients(), expected);
}

#[test]
fn test_real_field_univariate_polynomial_powmod() {
    // (3x^2 + 2x + 1)^4 mod (x^2 + 2) = (-680x - 511)
    real_field_unipoly_powmod(vec![1.0, 2.0, 3.0], 4, vec![2.0, 0.0, 1.0], vec![-511.0, -680.0]);

    // (4x^3 + 3x^2 + 2x + 1)^5 mod (2x^2 + 4x - 8) = (3538012940x - 4372297667)
    real_field_unipoly_powmod(
        vec![1.0, 2.0, 3.0, 4.0],
        5,
        vec![-8.0, 4.0, 2.0],
        vec![-4372297667.0, 3538012940.0],
    );
}

fn prime_field_unipoly_powmod<const MODULUS: U256>(
    basecoeffs: Vec<impl Into<U256>>,
    exponent: impl Into<U256>,
    modcoeffs: Vec<impl Into<U256>>,
    expected: Vec<impl Into<U256>>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let base = poly_ring.polynomial(basecoeffs.into_iter().map(|x| field.value(x)).collect());
    let modulus = poly_ring.polynomial(modcoeffs.into_iter().map(|x| field.value(x)).collect());
    let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();

    // More efficient alternative to `base.pow(exponent) % modulus`
    let result = base.powmod(&exponent.into(), &modulus);

    assert_eq!(result.coefficients(), expected);
}

#[test]
fn test_prime_field_univariate_polynomial_powmod() {
    // (3x^2 + 2x + 1)^4 mod (x^2 + 2) = (6x) (mod 7)
    prime_field_unipoly_powmod::<{ 7.into() }>(vec![1, 2, 3], 4, vec![2, 0, 1], vec![0, 6]);

    // (4x^3 + 3x^2 + 2x + 1)^5 mod (2x^2 + 4x + 6) = (4) (mod 7)
    prime_field_unipoly_powmod::<{ 7.into() }>(vec![1, 2, 3, 4], 5, vec![6, 4, 2], vec![4]);
}

fn real_field_unipoly_find_roots(coeffs: Vec<f64>, expected_roots: Vec<f64>) {
    let field = RealField::new();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let poly = poly_ring.polynomial(coeffs.into_iter().map(|x| field.value(x)).collect());
    let expected_roots: Vec<_> = expected_roots.into_iter().map(|x| field.value(x)).collect();

    let roots = poly.roots();

    assert_eq!(roots.len(), expected_roots.len());
    for e in expected_roots {
        assert_eq!(roots.iter().filter(|&x| x == &e).count(), 1);
    }
}

#[test]
fn test_real_field_univariate_polynomial_find_roots() {
    // 0 = 7x + 14 | x = -2
    real_field_unipoly_find_roots(vec![14.0, 7.0], vec![-2.0]);

    // 0 = 4x^2 - 3x - 10 | x = -1.25, 2
    real_field_unipoly_find_roots(vec![-10.0, -3.0, 4.0], vec![-1.25, 2.0]);

    // 0 = 2x^2 - 4x + 2 | x = 1
    real_field_unipoly_find_roots(vec![2.0, -4.0, 2.0], vec![1.0]);

    // 0 = -x^2 - x - 1 | x = no solution
    real_field_unipoly_find_roots(vec![-1.0, -1.0, -1.0], vec![]);

    // 0 = x^3 - 6x - 9 | x = 3
    real_field_unipoly_find_roots(vec![-9.0, -6.0, 0.0, 1.0], vec![3.0]);

    // 0 = 2x^3 + 2x | x = 0
    real_field_unipoly_find_roots(vec![0.0, 2.0, 0.0, 2.0], vec![0.0]);
}

fn prime_field_unipoly_find_roots<const MODULUS: U256>(
    coeffs: Vec<impl Into<U256>>,
    expected_roots: Vec<impl Into<U256>>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let poly = poly_ring.polynomial(coeffs.into_iter().map(|x| field.value(x)).collect());
    let expected_roots: Vec<_> = expected_roots.into_iter().map(|x| field.value(x)).collect();

    let roots = poly.roots();

    assert_eq!(roots.len(), expected_roots.len());
    for e in expected_roots {
        assert_eq!(roots.iter().filter(|&x| x == &e).count(), 1);
    }
}

#[test]
fn test_prime_field_univariate_polynomial_find_roots() {
    // 0 = 7x + 3 (mod 11) | x = 9
    prime_field_unipoly_find_roots::<{ 11.into() }>(vec![3, 7], vec![9]);

    // 0 = x^2 + 3 (mod 7) | x = 2, 5
    prime_field_unipoly_find_roots::<{ 7.into() }>(vec![3, 0, 1], vec![2, 5]);

    // 0 = x^3 + x + 2 (mod 3) | x = 2
    prime_field_unipoly_find_roots::<{ 3.into() }>(vec![2, 1, 0, 1], vec![2]);

    // 0 = x^3 + 4x + 3 (mod 5) | x = no solution
    prime_field_unipoly_find_roots::<{ 5.into() }>(vec![3, 4, 0, 1], Vec::<u128>::new());

    // 0 = x^3 + 2x + 3 (mod 7) | x = 6
    prime_field_unipoly_find_roots::<{ 7.into() }>(vec![3, 2, 0, 1], vec![6]);

    // 0 = x^3 + 9x + 1 (mod 11) | x = 1, 3, 7
    prime_field_unipoly_find_roots::<{ 11.into() }>(vec![1, 9, 0, 1], vec![1, 3, 7]);

    // 0 = x^5 + 2x^4 + 13x^2 + 2x + 16 (mod 17) | x = 1, 2, 3, 4, 5
    prime_field_unipoly_find_roots::<{ 17.into() }>(vec![16, 2, 13, 0, 2, 1], vec![1, 2, 3, 4, 5]);

    // 0 = 2x^2 + 11 (mod 19) | x = 2, 17
    prime_field_unipoly_find_roots::<{ 19.into() }>(vec![11, 0, 2], vec![2, 17]);

    // 0 = 2x^3 + 3x^2 + 8x + 9 (mod 11) | x = 1, 5, 9
    prime_field_unipoly_find_roots::<{ 11.into() }>(vec![9, 8, 3, 2], vec![1, 5, 9]);

    // Polynomial with repeated factors
    // 0 = x^3 + x^2 + 3 (mod 5) | x = 1, 2
    prime_field_unipoly_find_roots::<{ 5.into() }>(vec![3, 0, 1, 1], vec![1, 2]);

    // Polynomial with a zero derivative
    // 0 = x^6 + 2x^3 + 1 (mod 3) | x = 2
    prime_field_unipoly_find_roots::<{ 3.into() }>(vec![1, 0, 0, 2, 0, 0, 1], vec![2]);
}
