#![feature(adt_const_params)]

use elliptic_curve_rs::bigint::u256::U256;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::EllipticCurvePointOps;
use elliptic_curve_rs::elliptic_curve::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use elliptic_curve_rs::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use elliptic_curve_rs::elliptic_curve::EllipticCurve;
use elliptic_curve_rs::field::real_field::RealField;
use elliptic_curve_rs::field::SqrtResult;
use std::f64::consts::{FRAC_1_SQRT_2, SQRT_2};
mod helper;
use helper::elliptic_curve_point_real::{assert_eq_affine_point, create_affine_point};

fn real_field_ec_short_weierstrass_add(
    a: f64,
    b: f64,
    p: Option<(f64, f64)>,
    q: Option<(f64, f64)>,
    expected: Option<(f64, f64)>,
) {
    let field = RealField::new();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = create_affine_point(&field, p);
    let q = create_affine_point(&field, q);

    let r = p.add(&q, &ec);

    assert_eq_affine_point(&field, r, expected);
}

#[test]
fn test_real_field_ec_short_weierstrass_add() {
    real_field_ec_short_weierstrass_add(
        0.0,
        7.0,
        Some((-1.9128525000651, 0.0293893049243)),
        Some((0.5485734737553, -2.6767674127551)),
        Some((2.5730174535644705, 4.9024945862694995)),
    );
    real_field_ec_short_weierstrass_add(
        -7.0,
        10.0,
        Some((1.0, 2.0)),
        Some((3.0, 4.0)),
        Some((-3.0, 2.0)),
    );
    real_field_ec_short_weierstrass_add(1.0, 7.0, Some((1.0, 3.0)), Some((1.0, -3.0)), None);
    real_field_ec_short_weierstrass_add(
        -1.0,
        2.0,
        Some((-1.0, SQRT_2)),
        Some((-1.0, SQRT_2)),
        Some((2.5, -3.889087296526011)),
    );
}

fn real_field_ec_short_weierstrass_mul(
    a: f64,
    b: f64,
    factor: impl Into<U256>,
    p: Option<(f64, f64)>,
    expected: Option<(f64, f64)>,
) {
    let field = RealField::new();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = create_affine_point(&field, p);

    let r = p.mul(&factor.into(), &ec);

    assert_eq_affine_point(&field, r, expected);
}

#[test]
fn test_real_field_ec_short_weierstrass_mul() {
    real_field_ec_short_weierstrass_mul(
        0.0,
        7.0,
        100,
        Some((0.5485734737553, -2.6767674127551)),
        Some((25.313856020111334, 127.38877059767279)),
    );
    real_field_ec_short_weierstrass_mul(-7.0, 10.0, 3, Some((1.0, 2.0)), Some((9.0, -26.0)));
}

fn real_field_ec_short_weierstrass_get_y(a: f64, b: f64, x: f64, expected_y: Option<(f64, f64)>) {
    let field = RealField::new();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let y = ec.get_y(&field.value(x));

    match (expected_y, y) {
        (Some(expected_y), SqrtResult::Two(y1, y2)) => {
            let expected_y = [field.value(expected_y.0), field.value(expected_y.1)];
            assert!(expected_y.contains(&y1));
            assert!(expected_y.contains(&y2));
        }
        (None, SqrtResult::None) => {}
        _ => panic!("Got unexpected y value"),
    };
}

#[test]
fn test_real_field_ec_short_weierstrass_get_y() {
    real_field_ec_short_weierstrass_get_y(1.0, 7.0, 1.0, Some((3.0, -3.0)));
}

fn real_field_ec_montgomery_from_short_weierstrass(
    short_weierstrass_params: (f64, f64),
    expected_montgomery_params: (f64, f64),
) {
    let field = RealField::new();
    let a = field.value(short_weierstrass_params.0);
    let b = field.value(short_weierstrass_params.1);
    let ec_short_weierstrass = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();

    let ec_montgomery = MontgomeryEllipticCurve::try_from(ec_short_weierstrass).unwrap();

    assert!(ec_montgomery.a() == &field.value(expected_montgomery_params.0));

    // This check is not strictly necessary since B can be chosen arbitrarily as long as it's not 0.
    // It's more important to test whether the point arithmetics work out correctly.
    assert!(ec_montgomery.b() == &field.value(expected_montgomery_params.1));
}

#[test]
fn test_real_field_ec_montgomery_from_short_weierstrass() {
    real_field_ec_montgomery_from_short_weierstrass(
        (-1.0, 1.0),
        (-1.924437657593462, 0.48423833593380167),
    );
    real_field_ec_montgomery_from_short_weierstrass(
        (-1.0, 0.0),
        (3.0 * FRAC_1_SQRT_2, FRAC_1_SQRT_2),
    );
}
