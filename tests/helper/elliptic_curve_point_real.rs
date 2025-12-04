use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::affine_elliptic_curve_point::{
    AffineCoordinates, AffineEllipticCurvePoint,
};
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::projective_elliptic_curve_point::ProjectiveEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::projectivexz_elliptic_curve_point::ProjectiveXZEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::EllipticCurve;
use elliptic_curve_rs::field::real_field::RealField;
use std::marker::PhantomData;

pub fn create_affine_point<C: EllipticCurve<RealField>>(
    field: &RealField,
    raw: Option<(f64, f64)>,
) -> AffineEllipticCurvePoint<RealField, C> {
    match raw {
        Some((x, y)) => AffineEllipticCurvePoint::Finite(
            AffineCoordinates::new(field.value(x), field.value(y)),
            PhantomData::<C>,
        ),
        None => AffineEllipticCurvePoint::PointAtInfinity(PhantomData),
    }
}

pub fn create_projective_point<C: EllipticCurve<RealField>>(
    field: &RealField,
    raw: (f64, f64, f64),
) -> ProjectiveEllipticCurvePoint<RealField, C> {
    ProjectiveEllipticCurvePoint::<_, C>::new(
        field.value(raw.0),
        field.value(raw.1),
        field.value(raw.2),
    )
}

pub fn create_projectivexz_point<C: EllipticCurve<RealField>>(
    field: &RealField,
    raw: (f64, f64),
) -> ProjectiveXZEllipticCurvePoint<RealField, C> {
    ProjectiveXZEllipticCurvePoint::<_, C>::new(field.value(raw.0), field.value(raw.1))
}

pub fn create_jacobian_point<C: EllipticCurve<RealField>>(
    field: &RealField,
    raw: (f64, f64, f64),
) -> JacobianEllipticCurvePoint<RealField, C> {
    JacobianEllipticCurvePoint::<_, C>::new(
        field.value(raw.0),
        field.value(raw.1),
        field.value(raw.2),
    )
    .unwrap()
}

pub fn assert_eq_affine_point<C: EllipticCurve<RealField>>(
    field: &RealField,
    point: AffineEllipticCurvePoint<RealField, C>,
    expected: Option<(f64, f64)>,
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

pub fn assert_eq_projective_point<C: EllipticCurve<RealField>>(
    field: &RealField,
    point: ProjectiveEllipticCurvePoint<RealField, C>,
    expected: (f64, f64, f64),
) {
    let expected_z = field.value(expected.2);
    assert!(point.x() / point.z() == field.value(expected.0) / &expected_z);
    assert!(point.y() / point.z() == field.value(expected.1) / expected_z);
}

pub fn assert_eq_projectivexz_point<C: EllipticCurve<RealField>>(
    field: &RealField,
    point: ProjectiveXZEllipticCurvePoint<RealField, C>,
    expected: (f64, f64),
) {
    assert!(point.x() / point.z() == field.value(expected.0) / field.value(expected.1));
}

pub fn assert_eq_jacobian_point<C: EllipticCurve<RealField>>(
    field: &RealField,
    point: JacobianEllipticCurvePoint<RealField, C>,
    expected: (f64, f64, f64),
) {
    let expected_z = field.value(expected.2);
    let expected_z_squared = &expected_z * &expected_z;
    assert!(point.x() / (point.z() * point.z()) == field.value(expected.0) / &expected_z_squared);
    assert!(
        point.y() / (point.z() * point.z() * point.z())
            == field.value(expected.1) / (expected_z_squared * expected_z)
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

pub(crate) use dispatch_point_creator;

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

pub(crate) use dispatch_point_asserter;
