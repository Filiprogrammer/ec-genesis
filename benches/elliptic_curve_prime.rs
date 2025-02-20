#![feature(test)]
extern crate test;

use elliptic_curve_rs::elliptic_curve::{Coordinates, EllipticCurve, EllipticCurvePoint};
use elliptic_curve_rs::finite_integer_field::{IntegerField, IntegerFieldValue};
use std::rc::Rc;
use test::Bencher;

#[bench]
fn bench_integer_field_ec_mul_bignum(bench: &mut Bencher) {
    let field = IntegerField::<15606866381837752733>::new().unwrap();
    let a = IntegerFieldValue::new(0);
    let b = IntegerFieldValue::new(7);
    let ec = Rc::new(EllipticCurve::new(field, a, b).unwrap());
    let p = EllipticCurvePoint::new(
        Rc::clone(&ec),
        Some(Coordinates::new(
            IntegerFieldValue::new(10232412865062192859),
            IntegerFieldValue::new(13196661785484551053),
        )),
    );

    bench.iter(|| {
        ec.mul(11179818173389321856, &p);
    });
}
