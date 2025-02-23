use elliptic_curve_rs::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use elliptic_curve_rs::elliptic_curve::{Coordinates, EllipticCurve, EllipticCurvePoint};
use elliptic_curve_rs::field::real_field::{RealField, RealFieldValue};
use elliptic_curve_rs::field::SqrtResult;

fn real_field_ec_short_weierstrass_add(
    a: f64,
    b: f64,
    p: (f64, f64),
    q: (f64, f64),
    expected: Option<(f64, f64)>,
) {
    let field = RealField::new();
    let a = RealFieldValue::from(a);
    let b = RealFieldValue::from(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = EllipticCurvePoint::Finite(Coordinates::new(
        RealFieldValue::from(p.0),
        RealFieldValue::from(p.1),
    ));
    let q = EllipticCurvePoint::Finite(Coordinates::new(
        RealFieldValue::from(q.0),
        RealFieldValue::from(q.1),
    ));
    let r = ec.add(&p, &q);

    match expected {
        Some(expected) => {
            assert_eq!(r.is_point_at_infinity(), false);
            if let EllipticCurvePoint::Finite(coords) = r {
                assert!(coords.x() == &RealFieldValue::from(expected.0));
                assert!(coords.y() == &RealFieldValue::from(expected.1));
            } else {
                panic!("Unexpected point at infinity");
            }
        }
        None => assert_eq!(r.is_point_at_infinity(), true),
    };
}

#[test]
fn test_real_field_ec_short_weierstrass_add() {
    real_field_ec_short_weierstrass_add(
        0.0,
        7.0,
        (-1.9128525000651, 0.0293893049243),
        (0.5485734737553, -2.6767674127551),
        Some((2.5730174535644705, 4.9024945862694995)),
    );
    real_field_ec_short_weierstrass_add(-7.0, 10.0, (1.0, 2.0), (3.0, 4.0), Some((-3.0, 2.0)));
    real_field_ec_short_weierstrass_add(1.0, 7.0, (1.0, 3.0), (1.0, -3.0), None);
    real_field_ec_short_weierstrass_add(
        -1.0,
        2.0,
        (-1.0, std::f64::consts::SQRT_2),
        (-1.0, std::f64::consts::SQRT_2),
        Some((2.5, -3.8890872965260108)),
    );
}

fn real_field_ec_short_weierstrass_mul(
    a: f64,
    b: f64,
    factor: u64,
    p: (f64, f64),
    expected: Option<(f64, f64)>,
) {
    let field = RealField::new();
    let a = RealFieldValue::from(a);
    let b = RealFieldValue::from(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = EllipticCurvePoint::Finite(Coordinates::new(
        RealFieldValue::from(p.0),
        RealFieldValue::from(p.1),
    ));
    let r = ec.mul(factor, &p);

    match expected {
        Some(expected) => {
            assert_eq!(r.is_point_at_infinity(), false);
            if let EllipticCurvePoint::Finite(coords) = r {
                assert!(coords.x() == &RealFieldValue::from(expected.0));
                assert!(coords.y() == &RealFieldValue::from(expected.1));
            } else {
                panic!("Unexpected point at infinity");
            }
        }
        None => assert_eq!(r.is_point_at_infinity(), true),
    };
}

#[test]
fn test_real_field_ec_short_weierstrass_mul() {
    real_field_ec_short_weierstrass_mul(
        0.0,
        7.0,
        100,
        (0.5485734737553, -2.6767674127551),
        Some((25.313856020111334, 127.38877059767279)),
    );
    real_field_ec_short_weierstrass_mul(-7.0, 10.0, 3, (1.0, 2.0), Some((9.0, -26.0)));
}

fn real_field_ec_short_weierstrass_get_y(a: f64, b: f64, x: f64, expected_y: Option<(f64, f64)>) {
    let field = RealField::new();
    let a = RealFieldValue::from(a);
    let b = RealFieldValue::from(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let y = ec.get_y(&RealFieldValue::from(x));

    match (expected_y, y) {
        (Some(expected_y), SqrtResult::Two(y1, y2)) => {
            assert!(y1 == RealFieldValue::from(expected_y.0));
            assert!(y2 == RealFieldValue::from(expected_y.1));
        }
        (None, SqrtResult::None) => {}
        _ => panic!("Got unexpected y value"),
    };
}

#[test]
fn test_real_field_ec_short_weierstrass_get_y() {
    real_field_ec_short_weierstrass_get_y(1.0, 7.0, 1.0, Some((3.0, -3.0)));
}
