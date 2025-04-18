use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::affine_elliptic_curve_point::{
    AffineEllipticCurvePoint, CoordinatesXY,
};
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::projective_elliptic_curve_point::ProjectiveEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::projectivexz_elliptic_curve_point::ProjectiveXZEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use elliptic_curve_rs::elliptic_curve::weierstrass_elliptic_curve::WeierstrassEllipticCurve;
use elliptic_curve_rs::elliptic_curve::EllipticCurve;
use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::Field;
use std::marker::PhantomData;

fn create_affine_point<const MODULUS: u64, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    raw: Option<(u64, u64)>,
) -> AffineEllipticCurvePoint<PrimeField<MODULUS>, C> {
    match raw {
        Some((x, y)) => AffineEllipticCurvePoint::Finite(
            CoordinatesXY::new(field.value(x), field.value(y)),
            PhantomData::<C>,
        ),
        None => AffineEllipticCurvePoint::PointAtInfinity(PhantomData),
    }
}

fn create_projective_point<const MODULUS: u64, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    raw: (u64, u64, u64),
) -> ProjectiveEllipticCurvePoint<PrimeField<MODULUS>, C> {
    ProjectiveEllipticCurvePoint::<_, C>::new(
        field.value(raw.0),
        field.value(raw.1),
        field.value(raw.2),
    )
}

fn create_projectivexz_point<const MODULUS: u64, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    raw: (u64, u64),
) -> ProjectiveXZEllipticCurvePoint<PrimeField<MODULUS>, C> {
    ProjectiveXZEllipticCurvePoint::<_, C>::new(field.value(raw.0), field.value(raw.1))
}

fn create_jacobian_point<const MODULUS: u64, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    raw: (u64, u64, u64),
) -> JacobianEllipticCurvePoint<PrimeField<MODULUS>, C> {
    JacobianEllipticCurvePoint::<_, C>::new(
        field.value(raw.0),
        field.value(raw.1),
        field.value(raw.2),
    )
}

fn assert_eq_affine_point<const MODULUS: u64, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    point: AffineEllipticCurvePoint<PrimeField<MODULUS>, C>,
    expected: Option<(u64, u64)>,
) {
    match (point, expected) {
        (AffineEllipticCurvePoint::Finite(coords, _), Some(expected)) => {
            assert!(coords.x() == &field.value(expected.0));
            assert!(coords.y() == &field.value(expected.1));
        }
        (AffineEllipticCurvePoint::PointAtInfinity(_), None) => {}
        _ => panic!("Points do not match"),
    }
}

fn assert_eq_projective_point<const MODULUS: u64, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    point: ProjectiveEllipticCurvePoint<PrimeField<MODULUS>, C>,
    expected: (u64, u64, u64),
) {
    assert!(point.x() / point.z() == field.value(expected.0) / field.value(expected.2));
    assert!(point.y() / point.z() == field.value(expected.1) / field.value(expected.2));
}

fn assert_eq_projectivexz_point<const MODULUS: u64, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    point: ProjectiveXZEllipticCurvePoint<PrimeField<MODULUS>, C>,
    expected: (u64, u64),
) {
    assert!(point.x() / point.z() == field.value(expected.0) / field.value(expected.1));
}

fn assert_eq_jacobian_point<const MODULUS: u64, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    point: JacobianEllipticCurvePoint<PrimeField<MODULUS>, C>,
    expected: (u64, u64, u64),
) {
    assert!(
        point.x() / (point.z() * point.z())
            == field.value(expected.0) / (field.value(expected.2) * field.value(expected.2))
    );
    assert!(
        point.y() / (point.z() * point.z() * point.z())
            == field.value(expected.1)
                / (field.value(expected.2) * field.value(expected.2) * field.value(expected.2))
    );
}

macro_rules! dispatch_point_creator {
    (AffineEllipticCurvePoint, $field:expr, $raw:expr) => {
        create_affine_point($field, $raw)
    };
    (ProjectiveEllipticCurvePoint, $field:expr, $raw:expr) => {
        create_projective_point($field, $raw)
    };
    (ProjectiveXZEllipticCurvePoint, $field:expr, $raw:expr) => {
        create_projectivexz_point($field, $raw)
    };
    (JacobianEllipticCurvePoint, $field:expr, $raw:expr) => {
        create_jacobian_point($field, $raw)
    };
}

macro_rules! dispatch_point_asserter {
    (AffineEllipticCurvePoint, $field:expr, $point:expr, $expected:expr) => {
        assert_eq_affine_point($field, $point, $expected)
    };
    (ProjectiveEllipticCurvePoint, $field:expr, $point:expr, $expected:expr) => {
        assert_eq_projective_point($field, $point, $expected)
    };
    (ProjectiveXZEllipticCurvePoint, $field:expr, $point:expr, $expected:expr) => {
        assert_eq_projectivexz_point($field, $point, $expected)
    };
    (JacobianEllipticCurvePoint, $field:expr, $point:expr, $expected:expr) => {
        assert_eq_jacobian_point($field, $point, $expected)
    };
}

macro_rules! define_ec_point_conversion_test {
    (
        $test_fn_name:ident,
        $InputPointType:ident, $OutputPointType:ident,
        $FromCurve:ident, $ToCurve:ident,
        [ $( ($modulus:expr, $input_raw:expr, $expected_raw:expr) ),* $(,)? ]
    ) => {
        #[test]
        fn $test_fn_name() {
            $({
                type F = PrimeField<$modulus>;
                type PointFrom = $InputPointType<F, $FromCurve<F>>;
                type PointTo = $OutputPointType<F, $ToCurve<F>>;
                let field = F::new().unwrap();
                let input_point: PointFrom = dispatch_point_creator!($InputPointType, &field, $input_raw);

                let converted_point = PointTo::from(input_point);

                dispatch_point_asserter!($OutputPointType, &field, converted_point, $expected_raw);
            })*
        }
    };
}

define_ec_point_conversion_test!(
    test_prime_field_ec_point_affine_weierstrass_to_short_weierstrass,
    AffineEllipticCurvePoint,
    AffineEllipticCurvePoint,
    WeierstrassEllipticCurve,
    ShortWeierstrassEllipticCurve,
    [
        (11, Some((0, 0)), Some((0, 0))),
        (19, Some((2, 3)), Some((2, 3))),
        (23, None, None),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_affine_short_weierstrass_to_weierstrass,
    AffineEllipticCurvePoint,
    AffineEllipticCurvePoint,
    ShortWeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (11, Some((0, 0)), Some((0, 0))),
        (19, Some((2, 3)), Some((2, 3))),
        (23, None, None),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_projective_weierstrass_to_short_weierstrass,
    ProjectiveEllipticCurvePoint,
    ProjectiveEllipticCurvePoint,
    WeierstrassEllipticCurve,
    ShortWeierstrassEllipticCurve,
    [
        (11, (0, 1, 0), (0, 1, 0)),
        (101, (25, 15, 1), (25, 15, 1)),
        (101, (75, 45, 3), (75, 45, 3)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_projective_short_weierstrass_to_weierstrass,
    ProjectiveEllipticCurvePoint,
    ProjectiveEllipticCurvePoint,
    ShortWeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (11, (0, 1, 0), (0, 1, 0)),
        (101, (25, 15, 1), (25, 15, 1)),
        (101, (75, 45, 3), (75, 45, 3)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_jacobian_weierstrass_to_short_weierstrass,
    JacobianEllipticCurvePoint,
    JacobianEllipticCurvePoint,
    WeierstrassEllipticCurve,
    ShortWeierstrassEllipticCurve,
    [
        (11, (1, 1, 0), (1, 1, 0)),
        (101, (23, 1, 3), (23, 1, 3)),
        (1009, (244, 564, 100), (244, 564, 100)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_affine_to_projective,
    AffineEllipticCurvePoint,
    ProjectiveEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (11, None, (0, 1, 0)),
        (7, Some((0, 0)), (0, 0, 1)),
        (101, Some((25, 15)), (25, 15, 1)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_projective_to_affine,
    ProjectiveEllipticCurvePoint,
    AffineEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (11, (0, 1, 0), None),
        (101, (75, 45, 3), Some((25, 15))),
        (1009, (850, 61, 100), Some((513, 717))),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_affine_weierstrass_to_projective_short_weierstrass,
    AffineEllipticCurvePoint,
    ProjectiveEllipticCurvePoint,
    WeierstrassEllipticCurve,
    ShortWeierstrassEllipticCurve,
    [
        (7, None, (0, 1, 0)),
        (7, Some((0, 0)), (0, 0, 1)),
        (101, Some((25, 15)), (25, 15, 1)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_projective_short_weierstrass_to_affine_weierstrass,
    ProjectiveEllipticCurvePoint,
    AffineEllipticCurvePoint,
    ShortWeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (7, (0, 1, 0), None),
        (101, (25, 15, 1), Some((25, 15))),
        (101, (75, 45, 3), Some((25, 15))),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_affine_to_projectivexz,
    AffineEllipticCurvePoint,
    ProjectiveXZEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (11, None, (0, 0)),
        (7, Some((0, 0)), (0, 1)),
        (101, Some((25, 15)), (25, 1)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_affine_to_jacobian,
    AffineEllipticCurvePoint,
    JacobianEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (7, None, (1, 1, 0)),
        (7, Some((0, 0)), (0, 0, 1)),
        (11, Some((1, 2)), (1, 2, 1)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_jacobian_to_affine,
    JacobianEllipticCurvePoint,
    AffineEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (11, (1, 1, 0), None),
        (101, (23, 1, 3), Some((25, 15))),
        (1009, (244, 564, 100), Some((513, 717))),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_projective_to_projectivexz,
    ProjectiveEllipticCurvePoint,
    ProjectiveXZEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (7, (0, 1, 0), (0, 0)),
        (101, (75, 45, 3), (75, 3)),
        (1009, (850, 61, 100), (850, 100)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_projective_to_jacobian,
    ProjectiveEllipticCurvePoint,
    JacobianEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (7, (0, 1, 0), (1, 1, 0)),
        (11, (1, 2, 3), (3, 7, 3)),
        (101, (25, 15, 1), (25, 15, 1)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_jacobian_to_projective,
    JacobianEllipticCurvePoint,
    ProjectiveEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (7, (1, 1, 0), (0, 1, 0)),
        (11, (3, 7, 3), (4, 8, 1)),
        (101, (25, 15, 1), (25, 15, 1)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_projective_to_short_weierstrass_jacobian,
    ProjectiveEllipticCurvePoint,
    JacobianEllipticCurvePoint,
    WeierstrassEllipticCurve,
    ShortWeierstrassEllipticCurve,
    [
        (7, (0, 1, 0), (1, 1, 0)),
        (11, (1, 2, 3), (3, 7, 3)),
        (101, (25, 15, 1), (25, 15, 1)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_short_weierstrass_projective_to_weierstrass_jacobian,
    ProjectiveEllipticCurvePoint,
    JacobianEllipticCurvePoint,
    ShortWeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (7, (0, 1, 0), (1, 1, 0)),
        (11, (1, 2, 3), (3, 7, 3)),
        (101, (25, 15, 1), (25, 15, 1)),
    ]
);

define_ec_point_conversion_test!(
    test_prime_field_ec_point_weierstrass_jacobian_to_projectivexz,
    JacobianEllipticCurvePoint,
    ProjectiveXZEllipticCurvePoint,
    WeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
    [
        (7, (1, 1, 0), (0, 0)),
        (11, (3, 7, 3), (4, 1)),
        (101, (25, 15, 1), (25, 1)),
    ]
);
