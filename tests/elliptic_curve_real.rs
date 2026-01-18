#![feature(adt_const_params)]

use elliptic_curve_rs::bigint::u256::U256;
use elliptic_curve_rs::elliptic_curve::point::EllipticCurvePointOps;
use elliptic_curve_rs::elliptic_curve::point::{
    JacobianEllipticCurvePoint, ProjectiveEllipticCurvePoint,
};
use elliptic_curve_rs::elliptic_curve::{
    EllipticCurve, MontgomeryEllipticCurve, ShortWeierstrassEllipticCurve,
};
use elliptic_curve_rs::field::real_field::RealField;
use elliptic_curve_rs::field::{FieldValue, SqrtResult};
use std::f64::consts::FRAC_1_SQRT_2;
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
    let p_affine = create_affine_point(&field, p);
    let q_affine = create_affine_point(&field, q);

    let r_affine = p_affine.add(&q_affine, &ec);

    assert_eq_affine_point(&field, &r_affine, expected);

    let p_projective = ProjectiveEllipticCurvePoint::from(p_affine);
    let q_projective = ProjectiveEllipticCurvePoint::from(q_affine);

    let r_projective = p_projective.add(&q_projective, &ec);

    assert!(
        !(r_projective.x().is_additive_identity()
            && r_projective.y().is_additive_identity()
            && r_projective.z().is_additive_identity())
    );
    assert_eq!(r_projective, r_affine.into());

    let p_jacobian = JacobianEllipticCurvePoint::from(p_projective);
    let q_jacobian = JacobianEllipticCurvePoint::from(q_projective);

    let r_jacobian = p_jacobian.add(&q_jacobian, &ec);

    assert!(
        !(r_jacobian.x().is_additive_identity()
            && r_jacobian.y().is_additive_identity()
            && r_jacobian.z().is_additive_identity())
    );
    assert_eq!(r_jacobian, r_projective.into());
}

#[test]
fn test_real_field_ec_short_weierstrass_add() {
    real_field_ec_short_weierstrass_add(
        -3.0,
        -1.0,
        Some((-1.0, 1.0)),
        Some((2.0, 1.0)),
        Some((-1.0, -1.0)),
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
        -3.0,
        11.0,
        Some((1.0, 3.0)),
        Some((1.0, 3.0)),
        Some((-2.0, -3.0)),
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
    let factor = factor.into();
    let p_affine = create_affine_point(&field, p);

    let r_affine = p_affine.mul(&factor, &ec);

    assert_eq_affine_point(&field, &r_affine, expected);

    let p_projective = ProjectiveEllipticCurvePoint::from(p_affine);

    let r_projective = p_projective.mul(&factor, &ec);

    assert!(
        !(r_projective.x().is_additive_identity()
            && r_projective.y().is_additive_identity()
            && r_projective.z().is_additive_identity())
    );
    assert_eq!(r_projective, r_affine.into());

    let p_jacobian = JacobianEllipticCurvePoint::from(p_projective);

    let r_jacobian = p_jacobian.mul(&factor, &ec);

    assert!(
        !(r_jacobian.x().is_additive_identity()
            && r_jacobian.y().is_additive_identity()
            && r_jacobian.z().is_additive_identity())
    );
    assert_eq!(r_jacobian, r_projective.into());
}

#[test]
fn test_real_field_ec_short_weierstrass_mul() {
    real_field_ec_short_weierstrass_mul(0.0, 1.0, 6, Some((2.0, 3.0)), None);
    real_field_ec_short_weierstrass_mul(0.0, 1.0, 8, Some((2.0, 3.0)), Some((0.0, 1.0)));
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

    assert_eq!(ec_montgomery.a(), &field.value(expected_montgomery_params.0));

    // This check is not strictly necessary since B can be chosen arbitrarily as long as it's not 0.
    // It's more important to test whether the point arithmetics work out correctly.
    assert_eq!(ec_montgomery.b(), &field.value(expected_montgomery_params.1));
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
