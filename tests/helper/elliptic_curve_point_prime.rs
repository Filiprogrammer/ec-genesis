use elliptic_curve_rs::bigint::u256::U256;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::affine_elliptic_curve_point::{
    AffineCoordinates, AffineEllipticCurvePoint,
};
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::jacobian_elliptic_curve_point::JacobianEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::projective_elliptic_curve_point::ProjectiveEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::projectivexz_elliptic_curve_point::ProjectiveXZEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::EllipticCurve;
use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::Field;
use std::marker::PhantomData;

pub fn create_affine_point<const MODULUS: U256, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    raw: Option<(impl Into<U256>, impl Into<U256>)>,
) -> AffineEllipticCurvePoint<PrimeField<MODULUS>, C> {
    match raw {
        Some((x, y)) => AffineEllipticCurvePoint::Finite(
            AffineCoordinates::new(field.value(x), field.value(y)),
            PhantomData::<C>,
        ),
        None => AffineEllipticCurvePoint::PointAtInfinity(PhantomData),
    }
}

pub fn create_projective_point<const MODULUS: U256, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    raw: (impl Into<U256>, impl Into<U256>, impl Into<U256>),
) -> ProjectiveEllipticCurvePoint<PrimeField<MODULUS>, C> {
    ProjectiveEllipticCurvePoint::<_, C>::new(
        field.value(raw.0),
        field.value(raw.1),
        field.value(raw.2),
    )
}

pub fn create_projectivexz_point<const MODULUS: U256, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    raw: (impl Into<U256>, impl Into<U256>),
) -> ProjectiveXZEllipticCurvePoint<PrimeField<MODULUS>, C> {
    ProjectiveXZEllipticCurvePoint::<_, C>::new(field.value(raw.0), field.value(raw.1))
}

pub fn create_jacobian_point<const MODULUS: U256, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    raw: (impl Into<U256>, impl Into<U256>, impl Into<U256>),
) -> JacobianEllipticCurvePoint<PrimeField<MODULUS>, C> {
    JacobianEllipticCurvePoint::<_, C>::new(
        field.value(raw.0),
        field.value(raw.1),
        field.value(raw.2),
    )
    .unwrap()
}

pub fn assert_eq_affine_point<const MODULUS: U256, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    point: AffineEllipticCurvePoint<PrimeField<MODULUS>, C>,
    expected: Option<(impl Into<U256>, impl Into<U256>)>,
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

pub fn assert_eq_projective_point<const MODULUS: U256, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    point: ProjectiveEllipticCurvePoint<PrimeField<MODULUS>, C>,
    expected: (impl Into<U256>, impl Into<U256>, impl Into<U256>),
) {
    let expected_z = field.value(expected.2);
    assert!(point.x() / point.z() == field.value(expected.0) / &expected_z);
    assert!(point.y() / point.z() == field.value(expected.1) / expected_z);
}

pub fn assert_eq_projectivexz_point<const MODULUS: U256, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    point: ProjectiveXZEllipticCurvePoint<PrimeField<MODULUS>, C>,
    expected: (impl Into<U256>, impl Into<U256>),
) {
    assert!(point.x() / point.z() == field.value(expected.0) / field.value(expected.1));
}

pub fn assert_eq_jacobian_point<const MODULUS: U256, C: EllipticCurve<PrimeField<MODULUS>>>(
    field: &PrimeField<MODULUS>,
    point: JacobianEllipticCurvePoint<PrimeField<MODULUS>, C>,
    expected: (impl Into<U256>, impl Into<U256>, impl Into<U256>),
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
