use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::affine_elliptic_curve_point::{
    AffineEllipticCurvePoint, CoordinatesXY,
};
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::{
    EllipticCurvePoint, EllipticCurvePointOps,
};
use elliptic_curve_rs::elliptic_curve::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use elliptic_curve_rs::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use elliptic_curve_rs::elliptic_curve::{EllipticCurve, NonZeroU128WithInfinity};
use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::{Field, SqrtResult};
use std::marker::PhantomData;

fn prime_field_ec_short_weierstrass_add<const MODULUS: u64>(
    a: u64,
    b: u64,
    p: (u64, u64),
    q: (u64, u64),
    expected: Option<(u64, u64)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        CoordinatesXY::new(field.value(p.0), field.value(p.1)),
        PhantomData,
    );
    let q = AffineEllipticCurvePoint::Finite(
        CoordinatesXY::new(field.value(q.0), field.value(q.1)),
        PhantomData,
    );
    let r = p.add(&q, &ec);

    match expected {
        Some(expected) => {
            assert!(!r.is_point_at_infinity());
            if let AffineEllipticCurvePoint::Finite(coords, _) = r {
                assert!(coords.x() == &field.value(expected.0));
                assert!(coords.y() == &field.value(expected.1));
            } else {
                panic!("Unexpected point at infinity");
            }
        }
        None => assert!(r.is_point_at_infinity()),
    };
}

#[test]
fn test_prime_field_ec_short_weierstrass_add() {
    prime_field_ec_short_weierstrass_add::<11>(0, 1, (2, 3), (2, 8), None);
    prime_field_ec_short_weierstrass_add::<11>(0, 1, (2, 3), (5, 7), Some((7, 5)));
    prime_field_ec_short_weierstrass_add::<11>(0, 7, (3, 1), (7, 3), Some((4, 4)));
}

#[test]
fn test_prime_field_ec_short_weierstrass_add_bignum() {
    prime_field_ec_short_weierstrass_add::<11927>(2, 3, (6385, 18), (23, 17), Some((5581, 5955)));
    prime_field_ec_short_weierstrass_add::<65539>(
        2,
        3,
        (7334, 23266),
        (36867, 59261),
        Some((47427, 8611)),
    );
    prime_field_ec_short_weierstrass_add::<65539>(
        486662,
        1,
        (7148, 23365),
        (36866, 59303),
        Some((37671, 36711)),
    );
    prime_field_ec_short_weierstrass_add::<15606866381837752733>(
        0,
        7,
        (81, 10610543030212357959),
        (36, 10960468487018306914),
        Some((1896791686473837064, 10335480667974400190)),
    );
    prime_field_ec_short_weierstrass_add::<1000000000039>(
        0,
        7,
        (8719487, 594924942526),
        (4367582, 657388833729),
        Some((830316131434, 422574033067)),
    );
    prime_field_ec_short_weierstrass_add::<18446744073709551557>(
        486662,
        1,
        (1926228752156711251, 1121826243109195033),
        (11986886467404514233, 17328624311251125994),
        Some((10606477980131936931, 15648422892505159718)),
    );
}

fn prime_field_ec_short_weierstrass_mul<const MODULUS: u64>(
    a: u64,
    b: u64,
    factor: u64,
    p: (u64, u64),
    expected: Option<(u64, u64)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        CoordinatesXY::new(field.value(p.0), field.value(p.1)),
        PhantomData,
    );
    let r = p.mul(factor, &ec);

    match expected {
        Some(expected) => {
            assert!(!r.is_point_at_infinity());
            if let AffineEllipticCurvePoint::Finite(coords, _) = r {
                assert!(coords.x() == &field.value(expected.0));
                assert!(coords.y() == &field.value(expected.1));
            } else {
                panic!("Unexpected point at infinity");
            }
        }
        None => assert!(r.is_point_at_infinity()),
    };
}

#[test]
fn test_prime_field_ec_short_weierstrass_mul() {
    prime_field_ec_short_weierstrass_mul::<11>(0, 7, 99, (3, 1), None);
    prime_field_ec_short_weierstrass_mul::<11>(0, 7, 99, (7, 8), Some((2, 2)));
    prime_field_ec_short_weierstrass_mul::<19>(3, 1, 104, (15, 18), Some((11, 4)));

    // moduli of 21 or higher would cause an overflow in the Fermat primality test without modular exponentiation
    prime_field_ec_short_weierstrass_mul::<31>(2, 3, 7777777, (12, 22), Some((12, 22)));
    prime_field_ec_short_weierstrass_mul::<83>(2, 3, 1787461, (4, 18), Some((71, 49)));
}

#[test]
fn test_prime_field_ec_short_weierstrass_mul_bignum() {
    prime_field_ec_short_weierstrass_mul::<11927>(2, 3, 7675, (23, 17), Some((99, 3578)));
    prime_field_ec_short_weierstrass_mul::<65539>(2, 3, 15956, (37013, 161), Some((46762, 36947)));
    prime_field_ec_short_weierstrass_mul::<4294967291>(
        0,
        7,
        3935292802,
        (2778988650, 3039179689),
        Some((4111548049, 3863700411)),
    );

    // These large multiplications actually take a few milliseconds to compute in a debug build
    prime_field_ec_short_weierstrass_mul::<15606866381837752733>(
        0,
        7,
        11179818173389321856,
        (10232412865062192859, 13196661785484551053),
        Some((4132504093825990612, 6815072995315072537)),
    );
    prime_field_ec_short_weierstrass_mul::<18446744073709551557>(
        486662,
        1,
        9993764306551583099,
        (10606477980131936931, 15648422892505159718),
        Some((1096740236362619336, 18342351662482919523)),
    );
}

fn prime_field_ec_short_weierstrass_get_y<const MODULUS: u64>(
    a: u64,
    b: u64,
    x: u64,
    expected_y: Option<(u64, u64)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let y = ec.get_y(&field.value(x));

    match (expected_y, y) {
        (Some(expected_y), SqrtResult::Two(y1, y2)) => {
            assert!(y1 == field.value(expected_y.0));
            assert!(y2 == field.value(expected_y.1));
        }
        (None, SqrtResult::None) => {}
        _ => panic!("Got unexpected y value"),
    };
}

#[test]
fn test_prime_field_ec_short_weierstrass_get_y() {
    prime_field_ec_short_weierstrass_get_y::<18446744073709551427>(
        486662,
        1,
        10606477980131936931,
        Some((4713498379549080831, 13733245694160470596)),
    );
}

fn prime_field_ec_short_weierstrass_order<const MODULUS: u64>(
    a: u64,
    b: u64,
    expected_order: u128,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();

    let order = ec.order();

    match order {
        NonZeroU128WithInfinity::Infinity => {
            panic!("Order of elliptic curve cannot be infinite on a finite field")
        }
        NonZeroU128WithInfinity::Finite(order) => assert_eq!(order.get(), expected_order),
    }
}

#[test]
fn test_prime_field_ec_short_weierstrass_order() {
    prime_field_ec_short_weierstrass_order::<43>(2, 3, 46);
    prime_field_ec_short_weierstrass_order::<379>(9, 1, 348);
    prime_field_ec_short_weierstrass_order::<1223>(2, 3, 1230);
    prime_field_ec_short_weierstrass_order::<2399>(0, 7, 2400);
}

fn prime_field_ec_montgomery_from_short_weierstrass<const MODULUS: u64>(
    short_weierstrass_params: (u64, u64),
    expected_montgomery_params: Vec<(u64, u64)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(short_weierstrass_params.0);
    let b = field.value(short_weierstrass_params.1);
    let ec_short_weierstrass = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();

    let ec_montgomery = MontgomeryEllipticCurve::try_from(ec_short_weierstrass);

    match (ec_montgomery, expected_montgomery_params.is_empty()) {
        (Ok(ec_montgomery), false) => {
            for (expected_a, expected_b) in expected_montgomery_params {
                if ec_montgomery.a() != &field.value(expected_a) {
                    continue;
                }

                // This check is not strictly necessary since B can be chosen arbitrarily as long as it's not 0.
                // It's more important to test whether the point arithmetics work out correctly.
                assert!(ec_montgomery.b() == &field.value(expected_b));
                return;
            }

            panic!("Unexpected curve parameters");
        }
        (Err(_), true) => (),
        (Ok(_), true) => panic!("Unexpectedly succeeded to convert curve"),
        (Err(_), false) => panic!("Unexpectedly failed to convert curve"),
    };
}

#[test]
fn test_prime_field_ec_montgomery_from_short_weierstrass() {
    // TODO: Confirm whether this is actually correct
    prime_field_ec_montgomery_from_short_weierstrass::<59>((58, 1), vec![]);

    // TODO: Confirm whether this is actually correct. So far I have only confirmed with ChatGPT.
    prime_field_ec_montgomery_from_short_weierstrass::<19>((2, 16), vec![(13, 17)]);

    // When multiple affine 2-torsion points exist, there can be multiple correct conversions,
    // but they are isomorphic and represent the same elliptic curve,
    // just written in different coordinates.
    // This conversion might need multiple attempts internally,
    // since not all roots satisfy the 3x^2 + a being a quadratic residue condition.
    prime_field_ec_montgomery_from_short_weierstrass::<11>((1, 9), vec![(4, 5), (3, 3)]);
}
