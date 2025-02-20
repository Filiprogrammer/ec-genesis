#![feature(test)]
extern crate test;

use elliptic_curve_rs::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use elliptic_curve_rs::elliptic_curve::{Coordinates, EllipticCurve, EllipticCurvePoint};
use elliptic_curve_rs::field::prime_field::{PrimeField, PrimeFieldValue};
use test::Bencher;

#[bench]
fn bench_prime_field_ec_short_weierstrass_mul_bignum(bench: &mut Bencher) {
    let field = PrimeField::<15606866381837752733>::new().unwrap();
    let a = PrimeFieldValue::new(0);
    let b = PrimeFieldValue::new(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = EllipticCurvePoint::new(Some(Coordinates::new(
        PrimeFieldValue::new(10232412865062192859),
        PrimeFieldValue::new(13196661785484551053),
    )));

    bench.iter(|| {
        ec.mul(11179818173389321856, &p);
    });
}
