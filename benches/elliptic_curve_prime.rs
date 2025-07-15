#![feature(test)]
extern crate test;

use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::affine_elliptic_curve_point::{
    AffineEllipticCurvePoint, CoordinatesXY,
};
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::projectivexz_elliptic_curve_point::ProjectiveXZEllipticCurvePoint;
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::EllipticCurvePointOps;
use elliptic_curve_rs::elliptic_curve::montgomery_elliptic_curve::MontgomeryEllipticCurve;
use elliptic_curve_rs::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::Field;
use std::hint::black_box;
use std::marker::PhantomData;
use test::Bencher;

#[bench]
fn bench_prime_field_ec_short_weierstrass_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<4294967291>::new().unwrap();
    let a = field.value(0);
    let b = field.value(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        CoordinatesXY::new(field.value(2778988650), field.value(3039179689)),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(3935292802), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<15606866381837752733>::new().unwrap();
    let a = field.value(0);
    let b = field.value(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        CoordinatesXY::new(field.value(10232412865062192859), field.value(13196661785484551053)),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(11179818173389321856), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_from_montgomery_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<4294967291>::new().unwrap();
    let a = field.value(2);
    let b = field.value(3);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        CoordinatesXY::new(field.value(3160400771), field.value(1531429664)),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(3935292802), &ec));
}

#[bench]
fn bench_prime_field_ec_montgomery_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<4294967291>::new().unwrap();
    let a = field.value(2576941053);
    let b = field.value(3435986940);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveXZEllipticCurvePoint::new(field.value(1622457438), field.value(1));

    bench.iter(|| p.mul(black_box(3935292802), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_from_montgomery_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<16666666666666666823>::new().unwrap();
    let a = field.value(0);
    let b = field.value(5);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        CoordinatesXY::new(field.value(13592698433317153376), field.value(6070397830874983479)),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(11179818173389321856), &ec));
}

#[bench]
fn bench_prime_field_ec_montgomery_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<16666666666666666823>::new().unwrap();
    let a = field.value(11187877113805030665);
    let b = field.value(837548602079183760);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveXZEllipticCurvePoint::new(field.value(9334878665331157626), field.value(1));

    bench.iter(|| p.mul(black_box(11179818173389321856), &ec));
}
