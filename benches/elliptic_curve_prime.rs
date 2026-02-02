#![feature(const_convert, const_trait_impl, test)]
extern crate test;

use ec_genesis::elliptic_curve::point::EllipticCurvePointOps;
use ec_genesis::elliptic_curve::point::{
    AffineCoordinates, AffineEllipticCurvePoint, JacobianEllipticCurvePoint,
    ProjectiveEllipticCurvePoint, ProjectiveXZEllipticCurvePoint,
};
use ec_genesis::elliptic_curve::{MontgomeryEllipticCurve, ShortWeierstrassEllipticCurve};
use ec_genesis::field::Field;
use ec_genesis::field::prime_field::PrimeField;
use std::hint::black_box;
use std::marker::PhantomData;
use test::Bencher;

#[bench]
fn bench_prime_field_ec_short_weierstrass_affine_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 4294967291.into() }>::new().unwrap();
    let a = field.value(0);
    let b = field.value(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        AffineCoordinates::new(field.value(2778988650), field.value(3039179689)),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(&3935292802.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_affine_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 15606866381837752733.into() }>::new().unwrap();
    let a = field.value(0);
    let b = field.value(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        AffineCoordinates::new(
            field.value(10232412865062192859),
            field.value(13196661785484551053),
        ),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(&11179818173389321856.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_affine_mul_secp112r1(bench: &mut Bencher) {
    let field = PrimeField::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>::new().unwrap();
    let a = field.value(0xDB7C2ABF62E35E668076BEAD2088);
    let b = field.value(0x659EF8BA043916EEDE8911702B22);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        AffineCoordinates::new(
            field.value(0x09487239995A5EE76B55F9C2F098),
            field.value(0xA89CE5AF8724C0A23E0E0FF77500),
        ),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(&0x47C627276B8CFF85245F0F306456.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_affine_mul_secp160r1(bench: &mut Bencher) {
    let field =
        PrimeField::<{ (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF, 0xFFFFFFFF).into() }>::new().unwrap();
    let a = field.value((0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC, 0xFFFFFFFF));
    let b = field.value((0x54BD7A8B65ACF89F81D4D4ADC565FA45, 0x1C97BEFC));
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        AffineCoordinates::new(
            field.value((0x8EF573284664698968C38BB913CBFC82, 0x4A96B568)),
            field.value((0x3168947D59DCC912042351377AC5FB32, 0x23A62855)),
        ),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(&(0xD0EE68361B411D651C44B483FC6D86B7, 0xE8F94238).into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_projective_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 4294967291.into() }>::new().unwrap();
    let a = field.value(0);
    let b = field.value(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveEllipticCurvePoint::new(
        field.value(2778988650),
        field.value(3039179689),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&3935292802.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_projective_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 15606866381837752733.into() }>::new().unwrap();
    let a = field.value(0);
    let b = field.value(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveEllipticCurvePoint::new(
        field.value(10232412865062192859),
        field.value(13196661785484551053),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&11179818173389321856.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_projective_mul_secp112r1(bench: &mut Bencher) {
    let field = PrimeField::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>::new().unwrap();
    let a = field.value(0xDB7C2ABF62E35E668076BEAD2088);
    let b = field.value(0x659EF8BA043916EEDE8911702B22);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveEllipticCurvePoint::new(
        field.value(0x09487239995A5EE76B55F9C2F098),
        field.value(0xA89CE5AF8724C0A23E0E0FF77500),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&0x47C627276B8CFF85245F0F306456.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_projective_mul_secp160r1(bench: &mut Bencher) {
    let field =
        PrimeField::<{ (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF, 0xFFFFFFFF).into() }>::new().unwrap();
    let a = field.value((0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC, 0xFFFFFFFF));
    let b = field.value((0x54BD7A8B65ACF89F81D4D4ADC565FA45, 0x1C97BEFC));
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveEllipticCurvePoint::new(
        field.value((0x8EF573284664698968C38BB913CBFC82, 0x4A96B568)),
        field.value((0x3168947D59DCC912042351377AC5FB32, 0x23A62855)),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&(0xD0EE68361B411D651C44B483FC6D86B7, 0xE8F94238).into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_jacobian_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 4294967291.into() }>::new().unwrap();
    let a = field.value(0);
    let b = field.value(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = JacobianEllipticCurvePoint::new(
        field.value(2778988650),
        field.value(3039179689),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&3935292802.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_jacobian_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 15606866381837752733.into() }>::new().unwrap();
    let a = field.value(0);
    let b = field.value(7);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = JacobianEllipticCurvePoint::new(
        field.value(10232412865062192859),
        field.value(13196661785484551053),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&11179818173389321856.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_jacobian_mul_secp112r1(bench: &mut Bencher) {
    let field = PrimeField::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>::new().unwrap();
    let a = field.value(0xDB7C2ABF62E35E668076BEAD2088);
    let b = field.value(0x659EF8BA043916EEDE8911702B22);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = JacobianEllipticCurvePoint::new(
        field.value(0x09487239995A5EE76B55F9C2F098),
        field.value(0xA89CE5AF8724C0A23E0E0FF77500),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&0x47C627276B8CFF85245F0F306456.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_jacobian_mul_secp160r1(bench: &mut Bencher) {
    let field =
        PrimeField::<{ (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF, 0xFFFFFFFF).into() }>::new().unwrap();
    let a = field.value((0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC, 0xFFFFFFFF));
    let b = field.value((0x54BD7A8B65ACF89F81D4D4ADC565FA45, 0x1C97BEFC));
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = JacobianEllipticCurvePoint::new(
        field.value((0x8EF573284664698968C38BB913CBFC82, 0x4A96B568)),
        field.value((0x3168947D59DCC912042351377AC5FB32, 0x23A62855)),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&(0xD0EE68361B411D651C44B483FC6D86B7, 0xE8F94238).into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_from_montgomery_affine_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 4294967291.into() }>::new().unwrap();
    let a = field.value(2);
    let b = field.value(3);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        AffineCoordinates::new(field.value(3160400771), field.value(1531429664)),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(&3935292802.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_montgomery_mul_32bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 4294967291.into() }>::new().unwrap();
    let a = field.value(2576941053);
    let b = field.value(3435986940);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveXZEllipticCurvePoint::new(field.value(1622457438), field.value(1));

    bench.iter(|| p.mul(black_box(&3935292802.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_from_montgomery_affine_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 16666666666666666823.into() }>::new().unwrap();
    let a = field.value(0);
    let b = field.value(5);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        AffineCoordinates::new(field.value(13592698433317153376), field.value(6070397830874983479)),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(&11179818173389321856.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_montgomery_projectivexz_mul_64bit(bench: &mut Bencher) {
    let field = PrimeField::<{ 16666666666666666823.into() }>::new().unwrap();
    let a = field.value(11187877113805030665);
    let b = field.value(837548602079183760);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveXZEllipticCurvePoint::new(field.value(9334878665331157626), field.value(1));

    bench.iter(|| p.mul(black_box(&11179818173389321856.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_affine_mul_secp128r2(bench: &mut Bencher) {
    let field = PrimeField::<{ 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() }>::new().unwrap();
    let a = field.value(0xD6031998D1B3BBFEBF59CC9BBFF9AEE1);
    let b = field.value(0x5EEEFCA380D02919DC2C6558BB6D8A5D);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        AffineCoordinates::new(
            field.value(0x7B6AA5D85E572983E6FB32A7CDEBC140),
            field.value(0x27B6916A894D3AEE7106FE805FC34B44),
        ),
        PhantomData,
    );

    bench.iter(|| p.mul(black_box(&0x128F826422EFD3BFB26F2E6EEA85BFEC.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_projective_mul_secp128r2(bench: &mut Bencher) {
    let field = PrimeField::<{ 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() }>::new().unwrap();
    let a = field.value(0xD6031998D1B3BBFEBF59CC9BBFF9AEE1);
    let b = field.value(0x5EEEFCA380D02919DC2C6558BB6D8A5D);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveEllipticCurvePoint::new(
        field.value(0x7B6AA5D85E572983E6FB32A7CDEBC140),
        field.value(0x27B6916A894D3AEE7106FE805FC34B44),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&0x128F826422EFD3BFB26F2E6EEA85BFEC.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_jacobian_mul_secp128r2(bench: &mut Bencher) {
    let field = PrimeField::<{ 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() }>::new().unwrap();
    let a = field.value(0xD6031998D1B3BBFEBF59CC9BBFF9AEE1);
    let b = field.value(0x5EEEFCA380D02919DC2C6558BB6D8A5D);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = JacobianEllipticCurvePoint::new(
        field.value(0x7B6AA5D85E572983E6FB32A7CDEBC140),
        field.value(0x27B6916A894D3AEE7106FE805FC34B44),
        field.value(1),
    )
    .unwrap();

    bench.iter(|| p.mul(black_box(&0x128F826422EFD3BFB26F2E6EEA85BFEC.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_montgomery_projectivexz_mul_secp128r2(bench: &mut Bencher) {
    let field = PrimeField::<{ 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() }>::new().unwrap();
    let a = field.value(0xBE5BB569B67DB95875BB326ABC96194D);
    let b = field.value(1);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveXZEllipticCurvePoint::new(
        field.value(0x914C1409CC2D4111151221D98F0F0E26),
        field.value(1),
    );

    bench.iter(|| p.mul(black_box(&0x128F826422EFD3BFB26F2E6EEA85BFEC.into()), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_affine_mul_curve25519(bench: &mut Bencher) {
    let field = PrimeField::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFED, 0x7FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF).into() },
    >::new()
    .unwrap();
    let a = field.value((0xAAAAAAAAAAAAAAAAAAAAAA984914A144, 0x2AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA));
    let b = field.value((0xED097B425ED097B4260B5E9C7710C864, 0x7B425ED097B425ED097B425ED097B425));
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = AffineEllipticCurvePoint::Finite(
        AffineCoordinates::new(
            field.value((0xAAAAAAAAAAAAAAAAAAAAAAAAAAAD245A, 0x2AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA)),
            field.value((0x923D4D7E6D7C61B229E9C5A27ECED3D9, 0x20AE19A1B8A086B4E01EDD2C7748D14C)),
        ),
        PhantomData,
    );

    let factor = (0xF51EE547FB59880AB86F6590FDC731E8, 0x5091B5AC3E5646822AA7A6D8F11BDA29).into();
    bench.iter(|| p.mul(black_box(&factor), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_projective_mul_curve25519(bench: &mut Bencher) {
    let field = PrimeField::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFED, 0x7FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF).into() },
    >::new()
    .unwrap();
    let a = field.value((0xAAAAAAAAAAAAAAAAAAAAAA984914A144, 0x2AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA));
    let b = field.value((0xED097B425ED097B4260B5E9C7710C864, 0x7B425ED097B425ED097B425ED097B425));
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveEllipticCurvePoint::new(
        field.value((0xAAAAAAAAAAAAAAAAAAAAAAAAAAAD245A, 0x2AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA)),
        field.value((0x923D4D7E6D7C61B229E9C5A27ECED3D9, 0x20AE19A1B8A086B4E01EDD2C7748D14C)),
        field.value(1),
    )
    .unwrap();

    let factor = (0xF51EE547FB59880AB86F6590FDC731E8, 0x5091B5AC3E5646822AA7A6D8F11BDA29).into();
    bench.iter(|| p.mul(black_box(&factor), &ec));
}

#[bench]
fn bench_prime_field_ec_short_weierstrass_jacobian_mul_curve25519(bench: &mut Bencher) {
    let field = PrimeField::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFED, 0x7FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF).into() },
    >::new()
    .unwrap();
    let a = field.value((0xAAAAAAAAAAAAAAAAAAAAAA984914A144, 0x2AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA));
    let b = field.value((0xED097B425ED097B4260B5E9C7710C864, 0x7B425ED097B425ED097B425ED097B425));
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p = JacobianEllipticCurvePoint::new(
        field.value((0xAAAAAAAAAAAAAAAAAAAAAAAAAAAD245A, 0x2AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA)),
        field.value((0x923D4D7E6D7C61B229E9C5A27ECED3D9, 0x20AE19A1B8A086B4E01EDD2C7748D14C)),
        field.value(1),
    )
    .unwrap();

    let factor = (0xF51EE547FB59880AB86F6590FDC731E8, 0x5091B5AC3E5646822AA7A6D8F11BDA29).into();
    bench.iter(|| p.mul(black_box(&factor), &ec));
}

#[bench]
fn bench_prime_field_ec_montgomery_projectivexz_mul_curve25519(bench: &mut Bencher) {
    let field = PrimeField::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFED, 0x7FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF).into() },
    >::new()
    .unwrap();
    let a = field.value(486662);
    let b = field.value(1);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let p = ProjectiveXZEllipticCurvePoint::new(field.value(9), field.value(1));

    let factor = (0xF51EE547FB59880AB86F6590FDC731E8, 0x5091B5AC3E5646822AA7A6D8F11BDA29).into();
    bench.iter(|| p.mul(black_box(&factor), &ec));
}
