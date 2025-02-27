#![feature(test)]
extern crate test;

use elliptic_curve_rs::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use elliptic_curve_rs::elliptic_curve::{Coordinates, EllipticCurve, EllipticCurvePoint};
use elliptic_curve_rs::field::prime_field::{PrimeField, PrimeFieldValue};
use test::Bencher;

#[bench]
fn bench_prime_field_ec_short_weierstrass_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<4294967291>::new().unwrap();
    let a = PrimeFieldValue::from(0);
    let b = PrimeFieldValue::from(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = EllipticCurvePoint::Finite(Coordinates::new(
        PrimeFieldValue::from(2778988650),
        PrimeFieldValue::from(3039179689),
    ));

    bench.iter(|| {
        ec.mul(3935292802, &p);
    });
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<15606866381837752733>::new().unwrap();
    let a = PrimeFieldValue::from(0);
    let b = PrimeFieldValue::from(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = EllipticCurvePoint::Finite(Coordinates::new(
        PrimeFieldValue::from(10232412865062192859),
        PrimeFieldValue::from(13196661785484551053),
    ));

    bench.iter(|| {
        ec.mul(11179818173389321856, &p);
    });
}
