use elliptic_curve_rs::field::prime_field::{PrimeField, PrimeFieldValue};
use elliptic_curve_rs::field::{DepressedCubicRoots, Field};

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

fn prime_field_solve_depressed_cubic<const MODULUS: u64>(
    a: u64,
    b: u64,
    expected_x1: Option<u64>,
    expected_x2: Option<u64>,
    expected_x3: Option<u64>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    // 0 = x^3 + 9x + 1
    let a = PrimeFieldValue::from(a);
    let b = PrimeFieldValue::from(b);
    let expected_x1 = expected_x1.map(PrimeFieldValue::from);
    let expected_x2 = expected_x2.map(PrimeFieldValue::from);
    let expected_x3 = expected_x3.map(PrimeFieldValue::from);

    let result = field.solve_depressed_cubic(&a, &b);

    match (result, expected_x1, expected_x2, expected_x3) {
        (
            DepressedCubicRoots::Three(x1, x2, x3),
            Some(expected_x1),
            Some(expected_x2),
            Some(expected_x3),
        ) => {
            let count_x1 = [&x1, &x2, &x3].iter().filter(|&&x| x == &expected_x1).count();
            let count_x2 = [&x1, &x2, &x3].iter().filter(|&&x| x == &expected_x2).count();
            let count_x3 = [&x1, &x2, &x3].iter().filter(|&&x| x == &expected_x3).count();
            assert_eq!(count_x1, 1);
            assert_eq!(count_x2, 1);
            assert_eq!(count_x3, 1);
        }
        (DepressedCubicRoots::Two(x1, x2), Some(expected_x1), Some(expected_x2), None) => {
            let count_x1 = [&x1, &x2].iter().filter(|&&x| x == &expected_x1).count();
            let count_x2 = [&x1, &x2].iter().filter(|&&x| x == &expected_x2).count();
            assert_eq!(count_x1, 1);
            assert_eq!(count_x2, 1);
        }
        (DepressedCubicRoots::One(x), Some(expected_x), None, None) => {
            assert!(&x == &expected_x)
        }
        (DepressedCubicRoots::None, None, None, None) => {}
        _ => panic!("Got unexpected roots"),
    }
}

#[test]
fn test_prime_field_solve_depressed_cubic() {
    // 0 = x^3 + x + 2 (mod 3) | x = 2
    prime_field_solve_depressed_cubic::<3>(1, 2, Some(2), None, None);

    // 0 = x^3 + 4x + 3 (mod 5) | x = no solution
    prime_field_solve_depressed_cubic::<5>(4, 3, None, None, None);

    // 0 = x^3 + 2x + 3 (mod 7) | x = 6
    prime_field_solve_depressed_cubic::<7>(2, 3, Some(6), None, None);

    // 0 = x^3 + 9x + 1 (mod 11) | x = 1, 3, 7
    prime_field_solve_depressed_cubic::<11>(9, 1, Some(1), Some(3), Some(7));
}
