#![feature(test)]
extern crate test;

use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::affine_elliptic_curve_point::{
    AffineEllipticCurvePoint, CoordinatesXY,
};
use elliptic_curve_rs::elliptic_curve::elliptic_curve_point::EllipticCurvePointOps;
use elliptic_curve_rs::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use elliptic_curve_rs::field::prime_field::PrimeField;
use elliptic_curve_rs::field::Field;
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

    bench.iter(|| {
        p.mul(3935292802, &ec);
    });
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

    bench.iter(|| {
        p.mul(11179818173389321856, &ec);
    });
}
